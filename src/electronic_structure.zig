//! Orchestrates electronic structure calculations, geometry optimizations, and nuclear derivative evaluations.

const std = @import("std");

const Allocator = std.mem.Allocator;

const casscf = @import("casscf.zig");
const configuration_interaction = @import("configuration_interaction.zig");
const hartree_fock = @import("hartree_fock.zig");
const moller_plesset = @import("moller_plesset.zig");
const validation = @import("validation.zig");

const DerivativeContext = @import("nuclear_derivative.zig").DerivativeContext;
const Matrix = @import("tensor.zig").Matrix;
const MolecularSystem = @import("molecular_system.zig").MolecularSystem;
const System = @import("molecular_system.zig").System;
const Thermochemistry = @import("frequency_analysis.zig").Thermochemistry;
const Vector = @import("tensor.zig").Vector;

const calculateHarmonicFrequencies = @import("frequency_analysis.zig").calculateHarmonicFrequencies;
const calculateNumericalGradient = @import("nuclear_derivative.zig").calculateNumericalGradient;
const calculateNumericalHessian = @import("nuclear_derivative.zig").calculateNumericalHessian;
const calculateSeminumericalHessian = @import("nuclear_derivative.zig").calculateSeminumericalHessian;
const calculateNumericalNacv = @import("nuclear_derivative.zig").calculateNumericalNacv;
const calculateThermochemistry = @import("frequency_analysis.zig").calculateThermochemistry;
const exportCubes = @import("cube.zig").exportCubes;
const freeMatrices = @import("tensor.zig").freeMatrices;
const generateCasDets = @import("determinant.zig").generateCasDets;
const generateDets = @import("determinant.zig").generateDets;
const keepSpinProjection = @import("determinant.zig").keepSpinProjection;
const getOptimizedEnergy = @import("molecular_optimization.zig").getOptimizedEnergy;
const getOptimizedState = @import("molecular_optimization.zig").getOptimizedState;
const optimizeGeometry = @import("molecular_optimization.zig").optimizeGeometry;
const printGeometry = @import("read_write.zig").printGeometry;
const printHarmonicFrequencies = @import("frequency_analysis.zig").printHarmonicFrequencies;
const printThermochemistry = @import("frequency_analysis.zig").printThermochemistry;
const printf = @import("read_write.zig").printf;
const resolveThreads = @import("threading.zig").resolveThreads;
const setBlasThreads = @import("threading.zig").setBlasThreads;
const suffixPath = @import("read_write.zig").suffixPath;
const writeMatrix = @import("read_write.zig").writeMatrix;
const writeXyzFile = @import("read_write.zig").writeXyzFile;

/// Categories of electronic structure calculation methods supported by the computation engine.
pub const MethodKind = enum {
    casscf,
    configuration_interaction,
    hartree_fock,
    moller_plesset,
};

/// Starting point of a calculation from a nearby geometry: SCF density, method orbitals, and CI roots, each read by its own solver.
pub fn InitialGuess(comptime T: type) type {
    return struct {
        Pg: ?Matrix(T) = null,

        C_mo: ?Matrix(T) = null,
        C_ci: ?Matrix(T) = null,

        /// Frees the owned matrices of a guess created by clone.
        pub fn deinit(self: *@This(), gpa: Allocator) void {
            inline for (.{ "Pg", "C_mo", "C_ci" }) |field| if (@field(self, field)) |*M| M.deinit(gpa);
        }

        /// Returns a deep copy, so the guess outlives the result it was taken from.
        pub fn clone(self: @This(), gpa: Allocator) !@This() {
            var copy: @This() = .{};
            errdefer copy.deinit(gpa);

            inline for (.{ "Pg", "C_mo", "C_ci" }) |field| if (@field(self, field)) |M| {
                @field(copy, field) = try M.clone(gpa);
            };

            return copy;
        }
    };
}

/// Molecular geometry file, basis set, total charge, and spin multiplicity defining the electronic Hamiltonian of a system.
pub const SystemParams = struct {
    basis: []const u8,
    charge: i32,
    multiplicity: u32,
    system: System,
};

/// Generates electronic Slater determinants for complete active space or truncated CI excitation spaces.
pub fn generateDeterminants(nel: usize, nbf: usize, opt: anytype, gpa: Allocator) !std.ArrayList([]const usize) {
    if (comptime @TypeOf(opt) == casscf.Options) {
        const ncore = (nel - opt.active_electrons) / 2;

        return generateCasDets(ncore, opt.active_orbitals, opt.active_electrons, opt.multiplicity, gpa);
    }

    if (comptime @TypeOf(opt) == configuration_interaction.Options) {
        return switch (opt.space) {
            .cas => |c| blk: {
                const ncore = (nel - c.active_electrons) / 2;

                break :blk generateCasDets(ncore, c.active_orbitals, c.active_electrons, c.multiplicity, gpa);
            },
            .excitations => |ex| blk: {
                var dets = try generateDets(nel, 2 * nbf, ex.levels, gpa);

                if (ex.spin_penalty != null) keepSpinProjection(&dets, ex.multiplicity orelse opt.hartree_fock.multiplicity, gpa);

                break :blk dets;
            },
        };
    }

    @compileError("DETERMINANT GENERATION FOR OPTIONS TYPE '" ++ @typeName(@TypeOf(opt)) ++ "' IS NOT IMPLEMENTED");
}

/// Extracts the one-particle reduced density matrix from an electronic structure result.
pub fn getDensity(comptime T: type, result: anytype) Matrix(T) {
    const ResType = Deref(@TypeOf(result));

    if (comptime @hasField(ResType, "P_ao")) {
        return result.P_ao;
    }

    return result.hartree_fock.P_ao;
}

/// Borrows the density, orbitals, and CI roots of a result as the guess of a calculation at a nearby geometry.
pub fn getGuess(comptime T: type, result: anytype) InitialGuess(T) {
    const C_ci: ?Matrix(T) = if (comptime @hasField(Deref(@TypeOf(result)), "C_ci")) result.C_ci else null;

    return .{ .Pg = getDensity(T, result), .C_mo = getOrbitals(T, result), .C_ci = C_ci };
}

/// Identifies the active electronic structure method type from configuration options.
pub fn getMethodKind(comptime OptType: type) MethodKind {
    return switch (OptType) {
        casscf.Options => .casscf,
        configuration_interaction.Options => .configuration_interaction,
        hartree_fock.Options => .hartree_fock,
        moller_plesset.Options => .moller_plesset,
        else => @compileError("OPTIONS TYPE '" ++ @typeName(OptType) ++ "' IS NOT SUPPORTED"),
    };
}

/// Extracts molecular orbital coefficient matrices from converged electronic structure results.
pub fn getOrbitals(comptime T: type, result: anytype) Matrix(T) {
    const ResType = Deref(@TypeOf(result));

    if (comptime @hasField(ResType, "C_mo")) {
        return result.C_mo;
    }

    return result.hartree_fock.C_mo;
}

/// Extracts the spin multiplicity of the electronic target state from calculation options.
pub fn getStateMultiplicity(opt: anytype) u32 {
    if (comptime @TypeOf(opt) == casscf.Options) {
        return opt.multiplicity;
    }

    if (comptime @TypeOf(opt) == configuration_interaction.Options) {
        return switch (opt.space) {
            .cas => |c| c.multiplicity,
            .excitations => |ex| ex.multiplicity orelse opt.hartree_fock.multiplicity,
        };
    }

    return getSystemParams(opt).multiplicity;
}

/// Extracts the nuclear geometry, basis set, and electronic spin parameters from method options.
pub fn getSystemParams(opt: anytype) SystemParams {
    if (comptime isPostScf(@TypeOf(opt))) {
        return .{
            .basis = opt.hartree_fock.basis,
            .charge = opt.hartree_fock.charge,
            .multiplicity = opt.hartree_fock.multiplicity,
            .system = opt.hartree_fock.system,
        };
    }

    return .{
        .basis = opt.basis,
        .charge = opt.charge,
        .multiplicity = opt.multiplicity,
        .system = opt.system,
    };
}

/// Determines whether spin-unrestricted or generalized orbital treatment is enabled.
pub fn isGeneralized(opt: anytype) bool {
    return if (comptime isPostScf(@TypeOf(opt))) opt.hartree_fock.generalized != null else opt.generalized != null;
}

/// Identifies whether the electronic structure method resolves multiple electronic states.
pub fn isMultiState(comptime Opt: type) bool {
    return switch (getMethodKind(Opt)) {
        .casscf, .configuration_interaction => true,
        .hartree_fock, .moller_plesset => false,
    };
}

/// Indicates whether the specified electronic structure method builds upon an SCF reference.
pub fn isPostScf(comptime Opt: type) bool {
    return switch (Opt) {
        casscf.Options, configuration_interaction.Options, moller_plesset.Options => true,
        hartree_fock.Options => false,
        else => @compileError("OPTIONS TYPE '" ++ @typeName(Opt) ++ "' IS NOT SUPPORTED"),
    };
}

/// Runs an electronic structure method on a molecular system specified by file paths and basis set.
pub fn run(comptime T: type, io: std.Io, opt: anytype, log: bool, gpa: Allocator) !getMethod(@TypeOf(opt)).Result(T) {
    try validation.checkInvalidInput(opt);

    const params = getSystemParams(opt);

    var sys = try MolecularSystem(T).init(io, params.system, params.basis, params.charge, params.multiplicity, gpa);
    defer sys.deinit(gpa);

    return try runFromSystem(T, io, opt, &sys, .{}, log, gpa);
}

/// Executes an electronic structure calculation and nuclear derivatives on an initialized system, starting from the guess if given.
pub fn runFromSystem(comptime T: type, io: std.Io, opt: anytype, sys: anytype, guess: InitialGuess(T), log: bool, gpa: Allocator) !getMethod(@TypeOf(opt)).Result(T) {
    const Method = getMethod(@TypeOf(opt));

    try validation.checkInvalidInput(opt);

    setBlasThreads(resolveThreads(opt.nthreads));

    if (log and comptime !isPostScf(@TypeOf(opt))) {
        try printGeometry(T, io, sys.atoms, sys.coors, "MOLECULAR GEOMETRY (Å)");
    }

    var optimized: ?InitialGuess(T) = null;
    defer if (optimized) |*g| g.deinit(gpa);

    if (opt.optimize != null) {
        optimized = try optimizeGeometry(T, io, .{ runFromSystem, opt }, sys, guess, log, gpa);

        if (log) {
            try printGeometry(T, io, sys.atoms, sys.coors, "OPTIMIZED MOLECULAR GEOMETRY (Å)");
        }
    }

    const start = optimized orelse guess;

    var result = if (comptime isPostScf(@TypeOf(opt))) blk: {
        const ref = try computeHfReference(T, io, opt, sys, start.Pg, log, gpa);

        break :blk try switch (comptime getMethodKind(@TypeOf(opt))) {
            .casscf => Method.solve(T, io, opt, ref, start.C_mo, log, gpa),
            .configuration_interaction => Method.solve(T, io, opt, ref, start.C_ci, log, gpa),
            else => Method.solve(T, io, opt, ref, log, gpa),
        };
    } else try hartree_fock.solve(T, io, opt, sys, start.Pg, log, gpa);

    errdefer result.deinit(gpa);

    try evaluateGradients(T, io, opt, sys, &result, log, gpa);

    try evaluateHessians(T, io, opt, sys, &result, log, gpa);

    if (@hasField(@TypeOf(opt), "nacv") and @hasField(@TypeOf(result), "nacv")) {
        try evaluateNacvs(T, io, opt, sys, &result, log, gpa);
    }

    try exportOutputs(T, io, opt, sys, result, log, gpa);

    return result;
}

/// Strips secondary calculation blocks and property requests, keeping the CPHF settings of a reference for its analytic gradients.
pub fn stripSecondaryOptions(opt: anytype, preserve: anytype) @TypeOf(opt) {
    if (@typeInfo(@TypeOf(opt)) == .@"union") {
        return switch (opt) {
            inline else => |m, tag| @unionInit(@TypeOf(opt), @tagName(tag), stripSecondaryOptions(m, preserve)),
        };
    }

    var clean = opt;

    inline for (.{ "frequency", "optimize" }) |field| {
        if (comptime @hasField(@TypeOf(clean), field)) @field(clean, field) = null;
    }

    inline for (.{ "gradient", "hessian", "nacv", "response" }) |field| {
        const keep = if (comptime @hasField(@TypeOf(preserve), field)) @field(preserve, field) else false;

        if (!keep and comptime @hasField(@TypeOf(clean), field)) @field(clean, field) = null;
    }

    inline for (.{ "lowdin", "mayer", "mulliken", "wiberg" }) |pop| {
        if (comptime @hasField(@TypeOf(clean), pop)) @field(clean, pop) = false;
    }

    if (comptime @hasField(@TypeOf(clean), "write")) clean.write = .{};

    if (comptime @hasField(@TypeOf(clean), "hartree_fock")) {
        clean.hartree_fock = stripSecondaryOptions(clean.hartree_fock, .{ .response = true });
    }

    return clean;
}

/// Evaluates the Hartree-Fock reference of a correlated method, solving the CPHF equations only when its analytic gradient needs them.
fn computeHfReference(comptime T: type, io: std.Io, opt: anytype, sys: *MolecularSystem(T), Pg: ?Matrix(T), log: bool, gpa: Allocator) !hartree_fock.Result(T) {
    var hf_opt = opt.hartree_fock;

    hf_opt.optimize, hf_opt.hessian, hf_opt.frequency, hf_opt.write.hessian = .{ null, null, null, null };

    const analytic = if (opt.gradient) |g| g == .analytic else false;

    if (analytic and comptime getMethodKind(@TypeOf(opt)) == .moller_plesset) hf_opt.gradient = .{ .analytic = .{} };

    const needs_cphf = analytic and switch (comptime getMethodKind(@TypeOf(opt))) {
        .casscf => false,
        .configuration_interaction => opt.space == .cas,
        else => true,
    };

    hf_opt.response = if (needs_cphf) hf_opt.response orelse .{} else null;

    const hfres = try runFromSystem(T, io, hf_opt, sys, .{ .Pg = Pg }, log, gpa);

    setBlasThreads(resolveThreads(opt.nthreads));

    return hfres;
}

/// Bundles the system, IO, and the converged density, orbitals, and CI roots of a result into a finite-difference derivative context.
fn derivativeContext(comptime T: type, io: std.Io, sys: *MolecularSystem(T), result: anytype, log: bool, gpa: Allocator) DerivativeContext(T) {
    return .{ .gpa = gpa, .io = io, .log = log, .sys = sys, .guess = getGuess(T, result) };
}

/// Strips pointer indirection from a result type to access its fields.
fn Deref(comptime R: type) type {
    return switch (@typeInfo(R)) {
        .pointer => |p| p.child,
        else => R,
    };
}

/// Stores the frequencies in sqrt(Eh/amu)/Bohr and the thermochemistry of every Hessian in the result and prints them if log is set.
fn evaluateFrequencies(comptime T: type, io: std.Io, opt: anytype, sys: MolecularSystem(T), result: anytype, hess: []const Matrix(T), log: bool, gpa: Allocator) !void {
    const thermo = try gpa.alloc(Thermochemistry(T), hess.len);
    errdefer gpa.free(thermo);

    const freqs = try gpa.alloc(Vector(T), hess.len);
    errdefer gpa.free(freqs);

    var count: usize = 0;

    errdefer for (freqs[0..count]) |*f| f.deinit(gpa);

    for (getHessianStates(opt), hess, freqs, thermo) |state, H, *f, *t| {
        f.* = try calculateHarmonicFrequencies(T, H, sys, gpa);

        count += 1;

        t.* = try calculateThermochemistry(T, opt.frequency.?, sys, f.*, getStateMultiplicity(opt), gpa);

        if (!log) continue;

        const method_str = try getMethodLabel(opt, state, gpa);
        defer gpa.free(method_str);

        try printHarmonicFrequencies(T, io, f.*, method_str);

        try printThermochemistry(T, io, opt.frequency.?, t.*, result.energy[state], method_str);
    }

    result.freqs, result.thermo = .{ freqs, thermo };
}

/// Evaluates analytic or finite-difference nuclear gradients and prints coordinate components.
fn evaluateGradients(comptime T: type, io: std.Io, opt: anytype, sys: *MolecularSystem(T), result: anytype, log: bool, gpa: Allocator) !void {
    if (opt.gradient == null) return;

    const grad_states = getGradientStates(opt);

    switch (opt.gradient.?) {
        .analytic => {
            if (log) {
                try logGradients(T, io, opt, result.grad, grad_states, true, gpa);
            }
        },
        .numeric => {
            const ctx = derivativeContext(T, io, sys, result, log, gpa);

            const num_grads = try calculateNumericalGradient(T, ctx, runFromSystem, opt, grad_states);

            errdefer freeMatrices(T, num_grads, gpa);

            if (log) {
                try logGradients(T, io, opt, num_grads, grad_states, false, gpa);
            }

            freeMatrices(T, result.grad, gpa);

            result.grad = num_grads;
        },
    }
}

/// Computes nuclear Hessians by finite differences of energies or analytic gradients, harmonic frequencies, and thermochemistry.
fn evaluateHessians(comptime T: type, io: std.Io, opt: anytype, sys: *MolecularSystem(T), result: anytype, log: bool, gpa: Allocator) !void {
    if (opt.hessian == null) return;

    const hess_states = getHessianStates(opt);

    const ctx = derivativeContext(T, io, sys, result, log, gpa);

    const hess = switch (opt.hessian.?) {
        .numeric => try calculateNumericalHessian(T, ctx, runFromSystem, opt, hess_states),
        .seminumeric => try calculateSeminumericalHessian(T, ctx, runFromSystem, opt, hess_states),
    };

    errdefer freeMatrices(T, hess, gpa);

    if (opt.frequency != null) try evaluateFrequencies(T, io, opt, sys.*, result, hess, log, gpa);

    freeMatrices(T, result.hess, gpa);

    result.hess = hess;
}

/// Evaluates nonadiabatic coupling vectors between electronic states using numerical finite differences.
fn evaluateNacvs(comptime T: type, io: std.Io, opt: anytype, sys: *MolecularSystem(T), result: anytype, log: bool, gpa: Allocator) !void {
    if (opt.nacv == null) return;

    const nacv_pairs = getNacvPairs(opt);

    const ctx = derivativeContext(T, io, sys, result, log, gpa);

    const nacv = try calculateNumericalNacv(T, ctx, runFromSystem, opt, nacv_pairs);

    errdefer freeMatrices(T, nacv, gpa);

    if (log) {
        const method_label = if (comptime getMethodKind(@TypeOf(opt)) == .casscf) "CASSCF" else "CI";

        for (nacv_pairs, 0..) |pair, idx| {
            const fmt = "\n{s} NONADIABATIC COUPLING VECTOR BETWEEN STATES {d} AND {d} (1/a0)\n";

            try printf(io, fmt, .{ method_label, pair[0], pair[1] });

            for (0..nacv[idx].nrow()) |j| for (0..nacv[idx].ncol()) |k| {
                try printf(io, "{d:20.14}{s}", .{ nacv[idx].at(j, k), if (k == 2) "\n" else " " });
            };
        }
    }

    freeMatrices(T, result.nacv, gpa);

    result.nacv = nacv;
}

/// Allocates the XYZ comment of an optimized geometry: the uppercase method and basis, the optimized state, and its energy.
fn optimizedComment(opt: anytype, optimize: anytype, energies: anytype, gpa: Allocator) ![]u8 {
    var a: std.Io.Writer.Allocating = .init(gpa);
    errdefer a.deinit();

    const w = &a.writer;

    try w.writeAll("ZINQ OPTIMIZED GEOMETRY - ");

    try writeMethodLabel(w, opt);

    for (a.written()) |*c| c.* = std.ascii.toUpper(c.*);

    switch (optimize) {
        inline else => |o| {
            if (comptime isMultiState(@TypeOf(opt))) try w.print(", STATE = {d}", .{getOptimizedState(o.gradient)});

            try w.print(", E = {d:.8} Eh", .{getOptimizedEnergy(o.gradient, energies)});
        },
    }

    return try a.toOwnedSlice();
}

/// Exports computed molecular geometries, energy gradients, Hessians, nonadiabatic couplings, and cubes to disk.
fn exportOutputs(comptime T: type, io: std.Io, opt: anytype, sys: *MolecularSystem(T), result: anytype, log: bool, gpa: Allocator) !void {
    if (opt.write.geometry) |fname| {
        const comment = if (opt.optimize) |o| try optimizedComment(opt, o, result.energy, gpa) else try gpa.dupe(u8, "");
        defer gpa.free(comment);

        try writeXyzFile(T, io, fname, comment, sys.atoms, sys.coors);
    }

    if (opt.write.gradient) |fname| try writeStateMatrices(T, io, fname, result.grad, getGradientStates(opt), gpa);

    if (opt.write.hessian) |fname| try writeStateMatrices(T, io, fname, result.hess, getHessianStates(opt), gpa);

    if (@hasField(@TypeOf(opt.write), "nacv") and @hasField(@TypeOf(result), "nacv")) {
        if (opt.write.nacv) |fname| {
            const nacv_pairs = getNacvPairs(opt);

            if (result.nacv.len == 1) {
                try writeMatrix(T, io, fname, result.nacv[0]);
            }

            if (result.nacv.len > 1) {
                for (result.nacv, 0..) |n, idx| {
                    const path = try suffixPath(gpa, fname, "{d}_{d}", .{ nacv_pairs[idx][0], nacv_pairs[idx][1] });
                    defer gpa.free(path);

                    try writeMatrix(T, io, path, n);
                }
            }
        }
    }

    if (@hasField(@TypeOf(opt.write), "orbitals") and @hasField(@TypeOf(result), "C_mo")) {
        if (opt.write.orbitals) |fname| {
            try writeMatrix(T, io, fname, result.C_mo);
        }
    }

    if (@hasField(@TypeOf(opt.write), "cube")) {
        const nthreads = resolveThreads(opt.nthreads);

        try exportCubes(T, io, opt.write.cube, sys.*, getOrbitals(T, result), getDensity(T, result), nthreads, log, gpa);
    }
}

/// Extracts the electronic state indices of a gradient or Hessian request, defaulting to the ground state.
fn getDerivativeStates(opt: anytype, comptime field: []const u8) []const u32 {
    if (!@hasField(@TypeOf(opt), field) or @field(opt, field) == null) return &.{};

    return switch (@field(opt, field).?) {
        inline else => |d| if (@hasField(@TypeOf(d), "states")) d.states orelse &.{0} else &.{0},
    };
}

/// Extracts the electronic state indices targeted for nuclear energy gradient evaluation.
fn getGradientStates(opt: anytype) []const u32 {
    return getDerivativeStates(opt, "gradient");
}

/// Generates the method label used in gradient and frequency headers, including the state index for multistate methods.
fn getMethodLabel(opt: anytype, state: u32, gpa: Allocator) ![]const u8 {
    return switch (comptime getMethodKind(@TypeOf(opt))) {
        .casscf => try std.fmt.allocPrint(gpa, "CASSCF STATE {d}", .{state}),
        .configuration_interaction => try std.fmt.allocPrint(gpa, "CI STATE {d}", .{state}),
        .hartree_fock => try gpa.dupe(u8, if (opt.dft != null) "DFT" else "HARTREE-FOCK"),
        .moller_plesset => try std.fmt.allocPrint(gpa, "MP{d}", .{opt.order}),
    };
}

/// Returns the libxc functional name without its family prefix, such as b3lyp from hyb_gga_xc_b3lyp.
fn functionalName(name: []const u8) []const u8 {
    inline for (.{ "_xc_", "_x_", "_c_" }) |marker| if (std.mem.indexOf(u8, name, marker)) |i| return name[i + marker.len ..];

    return name;
}

/// Extracts the electronic state indices targeted for nuclear Hessian evaluation.
fn getHessianStates(opt: anytype) []const u32 {
    return getDerivativeStates(opt, "hessian");
}

/// Determines the electronic structure method module corresponding to an options configuration type.
fn getMethod(comptime OptType: type) type {
    return switch (OptType) {
        casscf.Options => casscf,
        configuration_interaction.Options => configuration_interaction,
        hartree_fock.Options => hartree_fock,
        moller_plesset.Options => moller_plesset,
        else => @compileError("OPTIONS TYPE '" ++ @typeName(OptType) ++ "' IS NOT SUPPORTED"),
    };
}

/// Extracts electronic state index pairs targeted for nonadiabatic coupling evaluation.
fn getNacvPairs(opt: anytype) []const [2]u32 {
    if (!@hasField(@TypeOf(opt), "nacv") or opt.nacv == null) return &.{};

    return switch (opt.nacv.?) {
        inline else => |n| n.pairs orelse &[_][2]u32{.{ 0, 1 }},
    };
}

/// Formats and prints nuclear energy gradient matrices to standard output.
fn logGradients(comptime T: type, io: std.Io, opt: anytype, grad: []Matrix(T), grad_states: []const u32, is_analytic: bool, gpa: Allocator) !void {
    for (grad, 0..) |g, i| {
        const label = try getMethodLabel(opt, if (i < grad_states.len) grad_states[i] else @intCast(i), gpa);
        defer gpa.free(label);

        try printf(io, "\n{s} {s} NUCLEAR ENERGY GRADIENT (Eh/a0)\n", .{ label, if (is_analytic) "ANALYTIC" else "NUMERIC" });

        for (0..g.nrow()) |j| try printf(io, "{d:20.14} {d:20.14} {d:20.14}\n", .{ g.at(j, 0), g.at(j, 1), g.at(j, 2) });
    }
}

/// Writes one matrix per electronic state, adding the state index to the file name when more than one state is present.
fn writeStateMatrices(comptime T: type, io: std.Io, fname: []const u8, mats: []const Matrix(T), states: []const u32, gpa: Allocator) !void {
    if (mats.len == 1) return try writeMatrix(T, io, fname, mats[0]);

    for (mats, 0..) |m, idx| {
        const path = try suffixPath(gpa, fname, "{d}", .{states[idx]});
        defer gpa.free(path);

        try writeMatrix(T, io, path, m);
    }
}

/// Writes the method and basis of a calculation, such as CISD/sto-3g or b3lyp/def2-svp, taking the basis file stem of a custom basis.
fn writeMethodLabel(w: *std.Io.Writer, opt: anytype) !void {
    switch (comptime getMethodKind(@TypeOf(opt))) {
        .casscf => try w.print("CASSCF({d},{d})", .{ opt.active_electrons, opt.active_orbitals }),
        .configuration_interaction => switch (opt.space) {
            .cas => |c| try w.print("CASCI({d},{d})", .{ c.active_electrons, c.active_orbitals }),
            .excitations => |ex| {
                try w.writeAll("CI");

                for (ex.levels) |l| if (l >= 1 and l <= 4) try w.writeByte("SDTQ"[l - 1]) else try w.print("({d})", .{l});
            },
        },
        .hartree_fock => try writeScfLabel(w, opt),
        .moller_plesset => try w.print("MP{d}", .{opt.order}),
    }

    const basis = getSystemParams(opt).basis;

    const builtin = std.mem.startsWith(u8, basis, "builtin:");

    try w.print("/{s}", .{if (builtin) basis["builtin:".len..] else std.fs.path.stem(basis)});
}

/// Writes the SCF method: the libxc exchange-correlation functional names of DFT, otherwise HF or GHF for generalized orbitals.
fn writeScfLabel(w: *std.Io.Writer, opt: anytype) !void {
    const dft = opt.dft orelse return try w.writeAll(if (opt.generalized != null) "GHF" else "HF");

    if (dft.exchange_correlation) |xc| return try w.writeAll(functionalName(xc));

    if (dft.exchange) |x| try w.writeAll(functionalName(x));

    if (dft.exchange != null and dft.correlation != null) try w.writeByte('+');

    if (dft.correlation) |c| try w.writeAll(functionalName(c));
}
