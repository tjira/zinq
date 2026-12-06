//! Solves the Complete Active Space Self-Consistent Field equations to optimize orbitals and CI states.

const std = @import("std");

const Allocator = std.mem.Allocator;

const CasSpace = @import("casscf_orbital.zig").CasSpace;
const CasState = @import("casscf_orbital.zig").CasState;
const CubeWrite = @import("cube.zig").CubeWrite;
const FrequencyOptions = @import("frequency_analysis.zig").Options;
const GradientOptions = @import("nuclear_derivative.zig").GradientOptions(true);
const HessianOptions = @import("nuclear_derivative.zig").HessianOptions(true);
const NacvOptions = @import("nuclear_derivative.zig").NacvOptions;
const HartreeFockOptions = @import("hartree_fock.zig").Options;
const HartreeFockResult = @import("hartree_fock.zig").Result;
const Matrix = @import("tensor.zig").Matrix;
const MolecularSystem = @import("molecular_system.zig").MolecularSystem;
const OptimizeOptions = @import("molecular_optimization.zig").OptimizeOptions(GradientOptions);
const PrintOptions = @import("determinant.zig").PrintOptions;
const Stopwatch = @import("read_write.zig").Stopwatch;
const TwoElectron = @import("casscf_orbital.zig").TwoElectron;
const Vector = @import("tensor.zig").Vector;

const ao2mo1e = @import("integral_transform.zig").ao2mo1e;
const applyCayleyTransform = @import("casscf_orbital.zig").applyCayleyTransform;
const buildAugmentedRotation = @import("casscf_orbital.zig").buildAugmentedRotation;
const buildCoreFock = @import("casscf_orbital.zig").buildCoreFock;
const buildDiagonalFock = @import("casscf_orbital.zig").buildDiagonalFock;
const buildFittingIntegrals = @import("density_fitting.zig").buildFittingIntegrals;
const buildGeneralizedFock = @import("casscf_orbital.zig").buildGeneralizedFock;
const buildNonRedundantPairs = @import("casscf_orbital.zig").buildNonRedundantPairs;
const buildOrbitalRotationGenerator = @import("casscf_orbital.zig").buildOrbitalRotationGenerator;
const buildStateAveragedActRdm = @import("reduced_density_matrix.zig").buildStateAveragedActRdm;
const calculateCasscfGradient = @import("casscf_gradient.zig").calculateCasscfGradient;
const canonicalizeOrbitals = @import("casscf_orbital.zig").canonicalizeOrbitals;
const diagonalizeCasHamiltonian = @import("configuration_interaction.zig").diagonalizeCasHamiltonian;
const computeOrbitalGradient = @import("casscf_orbital.zig").computeOrbitalGradient;
const copyBlock = @import("tensor.zig").copyBlock;
const ensureDerivativeIntegrals = @import("molecular_integrals.zig").ensureDerivativeIntegrals;
const flooredInvSqrt = @import("linear_algebra.zig").flooredInvSqrt;
const formatElapsed = @import("read_write.zig").formatElapsed;
const freeDeterminants = @import("determinant.zig").freeDeterminants;
const freeMatrices = @import("tensor.zig").freeMatrices;
const gemm = @import("linear_algebra.zig").gemm;
const generateDeterminants = @import("electronic_structure.zig").generateDeterminants;
const printDeterminants = @import("determinant.zig").printDeterminants;
const printf = @import("read_write.zig").printf;
const spinEigenvalue = @import("spin_analysis.zig").spinEigenvalue;
const symmetricMatrixFunction = @import("linear_algebra.zig").symmetricMatrixFunction;

/// Configurations for CASSCF active space dimensions, iterations, and derivative calculations.
pub const Options = struct {
    active_electrons: u32,
    active_orbitals: u32,
    aux_basis: ?[]const u8 = null,
    frequency: ?FrequencyOptions = null,
    gradient: ?GradientOptions = null,
    hartree_fock: HartreeFockOptions,
    hessian: ?HessianOptions = null,
    iterations: u32 = 100,
    multiplicity: u32 = 1,
    nacv: ?NacvOptions = null,
    nstate: u32 = 1,
    nthreads: u32 = 1,
    optimize: ?OptimizeOptions = null,
    orbital_threshold: f64 = 1e-6,
    spin_penalty: ?f64 = null,
    threshold: f64 = 1e-8,
    weights: ?[]const f64 = null,
    write: Write = .{},
};

/// Holds CASSCF converged results: reference SCF data, state energies, molecular orbitals, and derivatives.
pub fn Result(comptime T: type) type {
    return struct {
        hartree_fock: HartreeFockResult(T),

        C_mo: Matrix(T),
        C_ci: Matrix(T),

        energy: []T,

        grad: []Matrix(T) = &.{},
        hess: []Matrix(T) = &.{},
        nacv: []Matrix(T) = &.{},

        /// Frees all allocated memory associated with the CASSCF results.
        pub fn deinit(self: *@This(), gpa: Allocator) void {
            self.hartree_fock.deinit(gpa);

            self.C_mo.deinit(gpa);
            self.C_ci.deinit(gpa);
            gpa.free(self.energy);

            freeMatrices(T, self.grad, gpa);
            freeMatrices(T, self.hess, gpa);
            freeMatrices(T, self.nacv, gpa);
        }
    };
}

/// Output file destinations for CASSCF geometry, gradients, Hessians, NACV, and orbitals.
const Write = struct {
    cube: CubeWrite = .{},
    geometry: ?[]const u8 = null,
    gradient: ?[]const u8 = null,
    hessian: ?[]const u8 = null,
    nacv: ?[]const u8 = null,
    orbitals: ?[]const u8 = null,
};

/// Solves the Complete Active Space Self-Consistent Field equations to optimize orbitals and CI states.
pub fn solve(comptime T: type, io: std.Io, opt: Options, sys: *MolecularSystem(T), ref: HartreeFockResult(T), guess: ?Matrix(T), log: bool, gpa: Allocator) !Result(T) {
    _ = sys;

    var hfres = ref;
    errdefer hfres.deinit(gpa);

    var timer = std.Io.Timestamp.now(io, .real);

    const space = try CasSpace.init(hfres.ints.sys.nel, opt.active_electrons, opt.active_orbitals, hfres.C_mo.ncol());

    if (log) {
        const fmt = "\nHARTREE-FOCK CYCLE TIME: {f}\n\nCASSCF SPACE: CAS({d}, {d})\n\n";

        try printf(io, fmt, .{ timer.untilNow(io, .real), opt.active_electrons, space.nact });
    }

    var dets = try generateDeterminants(hfres.ints.sys.nel, hfres.ints.sys.nbf, opt, gpa);

    defer freeDeterminants(&dets, gpa);

    if (opt.nstate > dets.items.len) {
        std.log.err("NUMBER OF REQUESTED CASSCF STATES EXCEEDS DETERMINANT COUNT", .{});

        return error.InvalidInput;
    }

    if (log) {
        try printf(io, "NUMBER OF CAS DETERMINANTS: {d}\n", .{dets.items.len});

        const fmt = "\nCASSCF MACRO-ITERATION CYCLE\n{s:4} {s:20} {s:9} {s:9} {s:9}\n";

        try printf(io, fmt, .{ "ITER", "TOTAL ENERGY (Eh)", "|DE| (Eh)", "MAX(G)", "TIME" });
    }

    var C = try Matrix(T).init(hfres.C_mo.nrow(), hfres.C_mo.ncol(), gpa);
    errdefer C.deinit(gpa);

    if (guess) |g| {
        try projectOrbitals(T, &C, g, hfres.ints.S.?, gpa);
    }

    if (guess == null) {
        @memcpy(C.data, hfres.C_mo.data);
    }

    const weights = try gpa.alloc(T, opt.nstate);
    defer gpa.free(weights);

    if (opt.weights) |user_w| {
        var w_sum: f64 = 0;

        for (user_w) |w| w_sum += w;

        for (0..opt.nstate) |s| {
            weights[s] = @floatCast(user_w[s] / w_sum);
        }
    }

    if (opt.weights == null) {
        @memset(weights, 1.0 / @as(T, @floatFromInt(opt.nstate)));
    }

    if (opt.aux_basis) |aux| {
        const analytic_grad = if (opt.gradient) |g| g == .analytic else false;

        var ref_fit = try buildFittingIntegrals(T, &hfres.ints, aux, opt.hartree_fock.aux_basis, analytic_grad, opt.nthreads, gpa);

        ref_fit.deinit(gpa);
    }

    try evaluateCasscf(T, io, &C, hfres.ints, .{ .dets = dets.items, .weights = weights, .space = space }, opt, log, gpa);

    try canonicalizeOrbitals(T, &C, hfres.ints, space, gpa);

    const cas: CasState(T) = .{ .dets = dets.items, .weights = weights, .space = space };

    var final_energies, var final_C_ci = try computeCasCiInOrbitals(T, hfres.ints, C, cas, opt, gpa);

    errdefer {
        final_energies.deinit(gpa);

        final_C_ci.deinit(gpa);
    }

    if (log) {
        const n_states = @min(opt.nstate, final_energies.length());

        if (n_states == 1) {
            try printf(io, "\nFINAL CASSCF ENERGY: {d:.14} Eh\n", .{final_energies.at(0)});
        }

        if (n_states > 1) {
            try printf(io, "\n", .{});

            var final_sa_energy: T = 0;

            for (0..n_states) |s| {
                final_sa_energy += weights[s] * final_energies.at(s);

                try printf(io, "STATE {d:2} FINAL CASSCF ENERGY: {d:.14} Eh\n", .{ s, final_energies.at(s) });
            }

            try printf(io, "\nSTATE-AVERAGED FINAL CASSCF ENERGY: {d:.14} Eh\n", .{final_sa_energy});
        }

        const prt_opt: PrintOptions = .{ .nstates = n_states, .ncore = space.ncore, .norbs = space.nact };

        try printDeterminants(T, io, final_C_ci, C, hfres.ints.S.?, dets.items, prt_opt, gpa);
    }

    var grad: []Matrix(T) = &.{};

    errdefer freeMatrices(T, grad, gpa);

    if (opt.gradient) |g| switch (g) {
        .analytic => |a| {
            const states = a.states orelse &[_]u32{0};

            const cas_st: CasState(T) = .{ .dets = dets.items, .weights = weights, .space = space };

            try ensureDerivativeIntegrals(T, &hfres.ints, opt.nthreads, gpa);

            grad = try calculateCasscfGradient(T, hfres, C, .{ final_energies, final_C_ci }, cas_st, states, gpa);
        },
        .numeric => {},
    };

    return .{
        .hartree_fock = hfres,
        .energy = final_energies.data,
        .C_mo = C,
        .grad = grad,
        .hess = &.{},
        .nacv = &.{},
        .C_ci = final_C_ci,
    };
}

/// Executes the two-step CASSCF macro-iteration cycle alternating configuration and orbital optimizations.
fn evaluateCasscf(comptime T: type, io: std.Io, C: *Matrix(T), ints: anytype, cas: CasState(T), opt: Options, log: bool, gpa: Allocator) !void {
    const dets, const weights, const space = .{ cas.dets, cas.weights, cas.space };

    const pairs = if (space.nrot() <= 256) try buildNonRedundantPairs(space, gpa) else &.{};
    defer gpa.free(pairs);

    var accepted_ci: ?struct { Vector(T), Matrix(T) } = null;

    defer if (accepted_ci) |*ci| {
        ci[0].deinit(gpa);
        ci[1].deinit(gpa);
    };

    const nmo, var prev_energy: T = .{ space.nmo, 0 };

    for (0..opt.iterations) |iter| {
        var sw = Stopwatch.init(io, log);

        var h_mo = try Matrix(T).init(nmo, nmo, gpa);
        defer h_mo.deinit(gpa);

        try ao2mo1e(T, &h_mo, ints.H.?, C.*, gpa);

        var two_e = try TwoElectron(T).transform(ints, C.*, gpa);
        defer two_e.deinit(gpa);

        const s2 = spinEigenvalue(opt.multiplicity);

        var all_E, var C_ci = accepted_ci orelse switch (two_e) {
            inline else => |t| try diagonalizeCasHamiltonian(T, dets, h_mo, t, ints.sys.nrep(), opt.spin_penalty, s2, space.nocc(), gpa),
        };

        accepted_ci = null;

        defer {
            all_E.deinit(gpa);
            C_ci.deinit(gpa);
        }

        const sa_energy = stateAverageEnergy(T, all_E, weights);

        const e_diff = if (iter == 0) 0 else @abs(sa_energy - prev_energy);

        prev_energy = sa_energy;

        var D_act, var d_act = try buildStateAveragedActRdm(T, dets, C_ci, weights, space.ncore, space.nact, gpa);

        defer {
            D_act.deinit(gpa);
            d_act.deinit(gpa);
        }

        var F_gen = try Matrix(T).initZero(nmo, nmo, gpa);
        defer F_gen.deinit(gpa);

        switch (two_e) {
            inline else => |t| try buildGeneralizedFock(T, &F_gen, h_mo, t, D_act, d_act, space, gpa),
        }

        var g_orb = try Matrix(T).initZero(nmo, nmo, gpa);
        defer g_orb.deinit(gpa);

        const grad_norm = computeOrbitalGradient(T, &g_orb, F_gen, space);

        if (log) {
            var time_buf: [32]u8 = undefined;

            const time_str = formatElapsed(&time_buf, sw.start.untilNow(io, .real));

            try printf(io, "{d:4} {d:20.14} {e:9.3} {e:9.3} {s:9}\n", .{ iter + 1, sa_energy, e_diff, grad_norm, time_str });
        }

        if ((space.nrot() == 0 or (iter > 0 and e_diff < opt.threshold)) and grad_norm < opt.orbital_threshold) break;

        if (iter == opt.iterations - 1) continue;

        var kappa = try Matrix(T).initZero(nmo, nmo, gpa);
        defer kappa.deinit(gpa);

        if (pairs.len > 0 and grad_norm > 0) {
            const mo = .{ .h = h_mo, .two_e = two_e, .gradient = g_orb };

            if (try buildAugmentedRotation(T, &kappa, mo, .{ D_act, d_act }, pairs, space, gpa)) {
                accepted_ci = try backtrackStep(T, C, &kappa, ints, cas, opt, sa_energy, gpa);

                if (accepted_ci != null) continue;
            }
        }

        var F_core = try Matrix(T).init(nmo, nmo, gpa);
        defer F_core.deinit(gpa);

        var F_diag = try Vector(T).init(nmo, gpa);
        defer F_diag.deinit(gpa);

        switch (two_e) {
            inline else => |t| {
                try buildCoreFock(T, &F_core, h_mo, t, space, gpa);

                try buildDiagonalFock(T, &F_diag, F_core, t, D_act, space, gpa);
            },
        }

        buildOrbitalRotationGenerator(T, &kappa, g_orb, F_diag, D_act, space);

        try applyCayleyTransform(T, C, kappa, gpa);
    } else return error.CasscfDidNotConverge;
}

/// Averages the CAS-CI energies over the states that determine the orbital gradient.
fn stateAverageEnergy(comptime T: type, energies: Vector(T), weights: []const T) T {
    var energy: T = 0;

    for (weights, 0..) |w, i| energy += w * energies.at(i);

    return energy;
}

/// Shortens an orbital rotation until the relaxed CAS-CI energy decreases within rounding error.
fn backtrackStep(comptime T: type, C: *Matrix(T), kappa: *Matrix(T), ints: anytype, cas: CasState(T), opt: Options, energy: T, gpa: Allocator) !?struct { Vector(T), Matrix(T) } {
    var trial = try Matrix(T).init(C.nrow(), C.ncol(), gpa);
    defer trial.deinit(gpa);

    const roundoff = 8 * std.math.floatEps(T) * @max(1, @abs(energy));

    for (0..5) |_| {
        @memcpy(trial.data, C.data);

        try applyCayleyTransform(T, &trial, kappa.*, gpa);

        var ci = try computeCasCiInOrbitals(T, ints, trial, cas, opt, gpa);

        if (stateAverageEnergy(T, ci[0], cas.weights) <= energy + roundoff) {
            @memcpy(C.data, trial.data);

            return ci;
        }

        ci[0].deinit(gpa);
        ci[1].deinit(gpa);

        kappa.muls(0.5);
    }

    return null;
}

/// Solves CAS-CI in the core and active orbitals of C using integrals transformed only to that subspace.
fn computeCasCiInOrbitals(comptime T: type, ints: anytype, C: Matrix(T), cas: CasState(T), opt: Options, gpa: Allocator) !struct { Vector(T), Matrix(T) } {
    const nocc = cas.space.nocc();

    var C_occ = try Matrix(T).init(C.nrow(), nocc, gpa);
    defer C_occ.deinit(gpa);

    copyBlock(&C_occ, C, 0, 0);

    var h_mo = try Matrix(T).init(nocc, nocc, gpa);
    defer h_mo.deinit(gpa);

    try ao2mo1e(T, &h_mo, ints.H.?, C_occ, gpa);

    var two_e = try TwoElectron(T).transform(ints, C_occ, gpa);
    defer two_e.deinit(gpa);

    const VN, const s2 = .{ ints.sys.nrep(), spinEigenvalue(opt.multiplicity) };

    return switch (two_e) {
        inline else => |t| try diagonalizeCasHamiltonian(T, cas.dets, h_mo, t, VN, opt.spin_penalty, s2, nocc, gpa),
    };
}

/// Projects and Lowdin-orthogonalizes an orbital guess against the metric overlap matrix S.
fn projectOrbitals(comptime T: type, C: *Matrix(T), guess: Matrix(T), S: Matrix(T), gpa: Allocator) !void {
    const nbf, const nmo = .{ C.nrow(), C.ncol() };

    var tmp = try Matrix(T).init(nbf, nmo, gpa);
    defer tmp.deinit(gpa);

    gemm(T, &tmp, S, guess, 1, 0, false, false);

    var S_mo = try Matrix(T).init(nmo, nmo, gpa);
    defer S_mo.deinit(gpa);

    gemm(T, &S_mo, guess, tmp, 1, 0, true, false);

    var S_inv_half = try symmetricMatrixFunction(T, S_mo, flooredInvSqrt(T), 1e-12, gpa);
    defer S_inv_half.deinit(gpa);

    gemm(T, C, guess, S_inv_half, 1, 0, false, false);
}
