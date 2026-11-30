//! Calculates and exports molecular integrals including overlap, kinetic energy, nuclear attraction, and Coulomb repulsion.

const std = @import("std");

const cblas = @import("cimport.zig").cblas;

const Allocator = std.mem.Allocator;

const FittingDerivativeWorkspace = @import("density_fitting.zig").FittingDerivativeWorkspace;
const Matrix = @import("tensor.zig").Matrix;
const MolecularSystem = @import("molecular_system.zig").MolecularSystem;
const Tensor = @import("tensor.zig").Tensor;
const Stopwatch = @import("read_write.zig").Stopwatch;

const checkInvalidInput = @import("validation.zig").checkInvalidInput;
const ensureFittingIntegrals = @import("density_fitting.zig").ensureFittingIntegrals;
const printMatrix = @import("read_write.zig").printMatrix;
const printTensor = @import("read_write.zig").printTensor;
const printf = @import("read_write.zig").printf;
const writeMatrix = @import("read_write.zig").writeMatrix;
const writeTensor = @import("read_write.zig").writeTensor;

/// Configuration parameters specifying molecular geometry, basis sets, spin properties, and task selectors for integral calculation.
pub const Options = struct {
    aux_basis: ?[]const u8 = null,
    basis: []const u8,
    calculate: Calculate = .{},
    charge: i32 = 0,
    generalized: bool = false,
    log: Log = .{},
    multiplicity: u32 = 1,
    nthreads: u32 = 1,
    system: []const u8,
    write: Write = .{},
};

/// Specifier of boolean flags to select which one-electron and two-electron molecular integrals and derivatives to compute.
pub const Calculate = struct {
    coulomb: bool = true,
    coulomb_2c: bool = false,
    coulomb_2c_d1: bool = false,
    coulomb_3c: bool = false,
    coulomb_3c_d1: bool = false,
    coulomb_d1: bool = false,
    coulomb_ri: bool = false,
    coulomb_ri_d1: bool = false,
    hamiltonian: bool = true,
    hamiltonian_d1: bool = false,
    kinetic: bool = true,
    kinetic_d1: bool = false,
    nuclear: bool = true,
    nuclear_d1: bool = false,
    overlap: bool = true,
    overlap_d1: bool = false,
};

/// Flags specifying which calculated molecular integrals and derivatives to print to standard output.
pub const Log = struct {
    coulomb: bool = false,
    coulomb_2c: bool = false,
    coulomb_2c_d1: bool = false,
    coulomb_3c: bool = false,
    coulomb_3c_d1: bool = false,
    coulomb_d1: bool = false,
    coulomb_ri: bool = false,
    coulomb_ri_d1: bool = false,
    hamiltonian: bool = false,
    hamiltonian_d1: bool = false,
    kinetic: bool = false,
    kinetic_d1: bool = false,
    nuclear: bool = false,
    nuclear_d1: bool = false,
    overlap: bool = false,
    overlap_d1: bool = false,
};

/// Options specifying the output file paths for writing calculated molecular integrals and their derivatives.
pub const Write = struct {
    coulomb: ?[]const u8 = null,
    coulomb_2c: ?[]const u8 = null,
    coulomb_2c_d1: ?[]const u8 = null,
    coulomb_3c: ?[]const u8 = null,
    coulomb_3c_d1: ?[]const u8 = null,
    coulomb_d1: ?[]const u8 = null,
    coulomb_ri: ?[]const u8 = null,
    coulomb_ri_d1: ?[]const u8 = null,
    hamiltonian: ?[]const u8 = null,
    hamiltonian_d1: ?[]const u8 = null,
    kinetic: ?[]const u8 = null,
    kinetic_d1: ?[]const u8 = null,
    nuclear: ?[]const u8 = null,
    nuclear_d1: ?[]const u8 = null,
    overlap: ?[]const u8 = null,
    overlap_d1: ?[]const u8 = null,
};

/// Returns a generic type representing the calculated molecular integrals and their first-order nuclear derivatives.
pub fn Result(comptime T: type) type {
    return struct {
        sys: MolecularSystem(T),

        S: ?Matrix(T) = null,
        K: ?Matrix(T) = null,
        V: ?Matrix(T) = null,
        H: ?Matrix(T) = null,
        J: ?Matrix(T) = null,

        J_inv_half: ?Matrix(T) = null,

        B: ?Tensor(T, 3) = null,
        I: ?Tensor(T, 3) = null,
        g: ?Tensor(T, 4) = null,

        dS: ?Tensor(T, 3) = null,
        dK: ?Tensor(T, 3) = null,
        dV: ?Tensor(T, 3) = null,
        dH: ?Tensor(T, 3) = null,
        dJ: ?Tensor(T, 3) = null,
        dI: ?Tensor(T, 4) = null,
        dB: ?Tensor(T, 4) = null,
        dg: ?Tensor(T, 5) = null,

        /// Deallocates the computed one-electron and two-electron molecular integral tensors stored in the Result struct.
        pub fn deinit(self: *@This(), gpa: Allocator) void {
            self.sys.deinit(gpa);

            if (self.S) |*S| S.deinit(gpa);
            if (self.K) |*K| K.deinit(gpa);
            if (self.V) |*V| V.deinit(gpa);
            if (self.H) |*H| H.deinit(gpa);
            if (self.J) |*J| J.deinit(gpa);

            if (self.J_inv_half) |*jh| jh.deinit(gpa);

            if (self.g) |*g| g.deinit(gpa);
            if (self.B) |*B| B.deinit(gpa);
            if (self.I) |*I| I.deinit(gpa);

            if (self.dS) |*dS| dS.deinit(gpa);
            if (self.dK) |*dK| dK.deinit(gpa);
            if (self.dV) |*dV| dV.deinit(gpa);
            if (self.dH) |*dH| dH.deinit(gpa);
            if (self.dJ) |*dJ| dJ.deinit(gpa);
            if (self.dI) |*dI| dI.deinit(gpa);
            if (self.dB) |*dB| dB.deinit(gpa);
            if (self.dg) |*dg| dg.deinit(gpa);
        }
    };
}

/// Maps each calculate/log/write flag name to its result field, output label, and default file name.
pub const integral_table = [_]struct { name: []const u8, field: []const u8, label: []const u8, file: []const u8 }{
    .{ .name = "overlap", .field = "S", .file = "S.mat", .label = "OVERLAP INTEGRALS" },
    .{ .name = "kinetic", .field = "K", .file = "T.mat", .label = "KINETIC INTEGRALS" },
    .{ .name = "nuclear", .field = "V", .file = "V.mat", .label = "NUCLEAR INTEGRALS" },
    .{ .name = "hamiltonian", .field = "H", .file = "H.mat", .label = "HMATRIX INTEGRALS" },
    .{ .name = "coulomb", .field = "g", .file = "g.mat", .label = "COULOMB INTEGRALS" },
    .{ .name = "coulomb_2c", .field = "J", .file = "J.mat", .label = "COULOMB 2C MATRIX" },
    .{ .name = "coulomb_3c", .field = "I", .file = "I.mat", .label = "COULOMB 3C TENSOR" },
    .{ .name = "coulomb_ri", .field = "B", .file = "B.mat", .label = "FITTING INTEGRALS" },
    .{ .name = "overlap_d1", .field = "dS", .file = "dS.mat", .label = "OVERLAP DERIVATIVE INTEGRALS" },
    .{ .name = "kinetic_d1", .field = "dK", .file = "dT.mat", .label = "KINETIC DERIVATIVE INTEGRALS" },
    .{ .name = "nuclear_d1", .field = "dV", .file = "dV.mat", .label = "NUCLEAR DERIVATIVE INTEGRALS" },
    .{ .name = "hamiltonian_d1", .field = "dH", .file = "dH.mat", .label = "HMATRIX DERIVATIVE INTEGRALS" },
    .{ .name = "coulomb_d1", .field = "dg", .file = "dg.mat", .label = "COULOMB DERIVATIVE INTEGRALS" },
    .{ .name = "coulomb_2c_d1", .field = "dJ", .file = "dJ.mat", .label = "COULOMB 2C DERIVATIVE MATRIX" },
    .{ .name = "coulomb_3c_d1", .field = "dI", .file = "dI.mat", .label = "COULOMB 3C DERIVATIVE TENSOR" },
    .{ .name = "coulomb_ri_d1", .field = "dB", .file = "dB.mat", .label = "FITTING INTEGRALS DERIVATIVE" },
};

/// Computes the overlap, core Hamiltonian, and (without density fitting) two-electron nuclear derivative integrals still missing.
pub fn ensureDerivativeIntegrals(comptime T: type, ints: *Result(T), nthreads: usize, gpa: Allocator) !void {
    const gen = ints.S.?.nrow() == 2 * ints.sys.nbf;

    if (ints.dS == null) ints.dS = try ints.sys.oneElectronD1(.overlap, gen, nthreads, gpa);

    if (ints.dH == null) {
        if (ints.dK == null) ints.dK = try ints.sys.oneElectronD1(.kinetic, gen, nthreads, gpa);
        if (ints.dV == null) ints.dV = try ints.sys.oneElectronD1(.nuclear, gen, nthreads, gpa);

        ints.dH = try sumIntegrals(Tensor(T, 3), ints.dK.?, ints.dV.?, gpa);
    }

    if (ints.B == null and ints.g != null and ints.dg == null) ints.dg = try ints.sys.coulombD1(gen, nthreads, gpa);
}

/// Computes molecular integrals and nuclear derivatives from a geometry file and basis set path.
pub fn run(comptime T: type, io: std.Io, opt: Options, log: bool, gpa: Allocator) !Result(T) {
    try checkInvalidInput(opt);

    cblas.openblas_set_num_threads(@intCast(opt.nthreads));

    var sw = Stopwatch.init(io, log);

    var ints: Result(T) = .{ .sys = try MolecularSystem(T).init(io, opt.system, opt.basis, opt.charge, opt.multiplicity, gpa) };
    errdefer ints.deinit(gpa);

    try sw.lap("\nSYSTEM INITIALIZATION: ");

    try computeIntegrals(T, io, opt, &ints, log, gpa);

    return ints;
}

/// Evaluates molecular integrals and gradients on a copy of an initialized molecular system.
pub fn runFromSystem(comptime T: type, io: std.Io, opt: Options, sys: MolecularSystem(T), log: bool, gpa: Allocator) !Result(T) {
    try checkInvalidInput(opt);

    var ints: Result(T) = .{ .sys = try sys.clone(gpa) };
    errdefer ints.deinit(gpa);

    try computeIntegrals(T, io, opt, &ints, log, gpa);

    return ints;
}

/// Computes the requested integrals and derivatives on the molecular system held by the integral result.
fn computeIntegrals(comptime T: type, io: std.Io, opt: Options, ints: *Result(T), log: bool, gpa: Allocator) !void {
    const sys = ints.sys;

    const c, const gen, const nt = .{ opt.calculate, opt.generalized, opt.nthreads };

    if (log and anyField(c, false)) try printf(io, "\n", .{});

    var sw = Stopwatch.init(io, log);

    if (c.overlap) ints.S = try sys.oneElectron(.overlap, gen, nt, gpa);

    if (c.overlap) try sw.lap("OVERLAP INTEGRALS: ");

    if (c.kinetic or c.hamiltonian) ints.K = try sys.oneElectron(.kinetic, gen, nt, gpa);

    if (c.kinetic or c.hamiltonian) try sw.lap("KINETIC INTEGRALS: ");

    if (c.nuclear or c.hamiltonian) ints.V = try sys.oneElectron(.nuclear, gen, nt, gpa);

    if (c.nuclear or c.hamiltonian) try sw.lap("NUCLEAR INTEGRALS: ");

    if (c.coulomb) ints.g = try sys.coulomb(gen, nt, gpa);

    if (c.coulomb) try sw.lap("COULOMB INTEGRALS: ");

    if (c.coulomb_2c or c.coulomb_3c or c.coulomb_ri) {
        const aux = opt.aux_basis orelse return error.AuxiliaryBasisNotSpecified;

        try ensureFittingIntegrals(T, ints, aux, .{ .metric = c.coulomb_2c or c.coulomb_ri }, nt, gpa);

        if (c.coulomb_2c) try sw.lap("COULOMB 2C MATRIX: ");

        try ensureFittingIntegrals(T, ints, aux, .{ .three_center = c.coulomb_3c or c.coulomb_ri }, nt, gpa);

        if (c.coulomb_3c) try sw.lap("COULOMB 3C TENSOR: ");

        if (c.coulomb_ri) {
            try ensureFittingIntegrals(T, ints, aux, .{ .fitted = true }, nt, gpa);

            if (!c.coulomb_3c and !c.coulomb_ri_d1) {
                ints.I.?.deinit(gpa);

                ints.I = null;
            }

            try sw.lap("FITTING INTEGRALS: ");
        }
    }

    if (c.hamiltonian) ints.H = try sumIntegrals(Matrix(T), ints.K.?, ints.V.?, gpa);

    if (log and anyField(c, true)) try printf(io, "\n", .{});

    sw.reset();

    if (c.overlap_d1) ints.dS = try sys.oneElectronD1(.overlap, gen, nt, gpa);

    if (c.overlap_d1) try sw.lap("OVERLAP INTEGRALS DERIVATIVE: ");

    if (c.kinetic_d1 or c.hamiltonian_d1) ints.dK = try sys.oneElectronD1(.kinetic, gen, nt, gpa);

    if (c.kinetic_d1 or c.hamiltonian_d1) try sw.lap("KINETIC INTEGRALS DERIVATIVE: ");

    if (c.nuclear_d1 or c.hamiltonian_d1) ints.dV = try sys.oneElectronD1(.nuclear, gen, nt, gpa);

    if (c.nuclear_d1 or c.hamiltonian_d1) try sw.lap("NUCLEAR INTEGRALS DERIVATIVE: ");

    if (c.coulomb_d1) ints.dg = try sys.coulombD1(gen, nt, gpa);

    if (c.coulomb_d1) try sw.lap("COULOMB INTEGRALS DERIVATIVE: ");

    if (c.coulomb_2c_d1 or c.coulomb_3c_d1 or c.coulomb_ri_d1) {
        const aux = opt.aux_basis orelse return error.AuxiliaryBasisNotSpecified;

        try ensureFittingIntegrals(T, ints, aux, .{ .metric_d1 = c.coulomb_2c_d1 or c.coulomb_ri_d1 }, nt, gpa);

        if (c.coulomb_2c_d1) try sw.lap("COULOMB 2C DERIVATIVE TENSOR: ");

        try ensureFittingIntegrals(T, ints, aux, .{ .three_center_d1 = c.coulomb_3c_d1 or c.coulomb_ri_d1 }, nt, gpa);

        if (c.coulomb_3c_d1) try sw.lap("COULOMB 3C DERIVATIVE TENSOR: ");

        if (c.coulomb_ri_d1) {
            try ensureFittingIntegrals(T, ints, aux, .{ .metric = true, .three_center = true }, nt, gpa);

            ints.dB = try fittingDerivative(T, ints.*, gpa);

            releaseRiParts(T, ints, c, gpa);

            try sw.lap("FITTING INTEGRALS DERIVATIVE: ");
        }
    }

    if (c.hamiltonian_d1) ints.dH = try sumIntegrals(Tensor(T, 3), ints.dK.?, ints.dV.?, gpa);

    try exportIntegrals(T, io, opt, ints.*, log);
}

/// Assembles the fitted 3-center derivative dB = dI J^{-1/2} + I d(J^{-1/2}) per nuclear coordinate via Daleckii-Krein.
fn fittingDerivative(comptime T: type, ints: Result(T), gpa: Allocator) !Tensor(T, 4) {
    const I, const dI, const dJ = .{ ints.I.?, ints.dI.?, ints.dJ.? };

    var ws = try FittingDerivativeWorkspace(T).init(ints.J.?, I.shape, gpa);
    defer ws.deinit(gpa);

    var dB = try Tensor(T, 4).init(dI.shape, gpa);
    errdefer dB.deinit(gpa);

    for (0..dI.shape[0]) |coord| {
        try ws.evaluate(dJ.slice(coord).asMatrix(), dI.slice(coord), I, gpa);

        @memcpy(dB.slice(coord).data, ws.dB_ao.data);
    }

    return dB;
}

/// Frees the raw metric and 3-center integrals used only to assemble the fitted derivative when no other output requests them.
fn releaseRiParts(comptime T: type, ints: *Result(T), c: Calculate, gpa: Allocator) void {
    if (!c.coulomb_2c_d1) if (ints.dJ) |*dJ| {
        dJ.deinit(gpa);

        ints.dJ = null;
    };

    if (!c.coulomb_3c_d1) if (ints.dI) |*dI| {
        dI.deinit(gpa);

        ints.dI = null;
    };

    if (!c.coulomb_3c) if (ints.I) |*I| {
        I.deinit(gpa);

        ints.I = null;
    };

    if (!c.coulomb_2c and !c.coulomb_ri) if (ints.J) |*J| {
        J.deinit(gpa);

        ints.J = null;
    };
}

/// Returns true if any boolean or optional field of a flag struct is set, restricted to derivative or value fields.
fn anyField(flags: anytype, comptime derivative: bool) bool {
    inline for (@typeInfo(@TypeOf(flags)).@"struct".field_names) |f| {
        const val = @field(flags, f);

        const set = if (@TypeOf(val) == bool) val else val != null;

        if (comptime std.mem.endsWith(u8, f, "_d1") == derivative) if (set) return true;
    }

    return false;
}

/// Prints and writes every requested integral according to the shared integral table.
fn exportIntegrals(comptime T: type, io: std.Io, opt: Options, ints: Result(T), log: bool) !void {
    inline for (integral_table) |entry| if (@field(opt.log, entry.name)) {
        const val = @field(ints, entry.field) orelse return notCalculated(entry.name);

        try printf(io, "\n" ++ entry.label ++ ":\n", .{});

        if (comptime @TypeOf(val) == Matrix(T)) try printMatrix(T, io, val) else try printTensor(T, val.shape.len, io, val);
    };

    inline for (.{ false, true }) |derivative| {
        if (log and anyField(opt.write, derivative)) try printf(io, "\n", .{});

        var sw = Stopwatch.init(io, log);

        inline for (integral_table) |entry| if (comptime std.mem.endsWith(u8, entry.name, "_d1") == derivative) {
            if (@field(opt.write, entry.name)) |fname| {
                const val = @field(ints, entry.field) orelse return notCalculated(entry.name);

                if (comptime @TypeOf(val) == Matrix(T)) try writeMatrix(T, io, fname, val);

                if (comptime @TypeOf(val) != Matrix(T)) {
                    try writeTensor(T, val.shape.len, io, fname, val);
                }

                try sw.lap(entry.label ++ " WRITING: ");
            }
        };
    }
}

/// Logs and returns the error raised when an integral is printed or written without having been calculated.
fn notCalculated(comptime name: []const u8) error{IntegralNotCalculated} {
    std.log.err("INTEGRAL '" ++ name ++ "' WAS REQUESTED FOR OUTPUT BUT NOT CALCULATED", .{});

    return error.IntegralNotCalculated;
}

/// Allocates the element-wise sum of two equally shaped integral containers.
fn sumIntegrals(comptime M: type, A: M, B: M, gpa: Allocator) !M {
    const C = try A.clone(gpa);

    for (C.data, B.data) |*c, b| c.* += b;

    return C;
}
