//! Solves the Complete Active Space Self-Consistent Field equations to optimize orbitals and CI states.

const std = @import("std");

const Allocator = std.mem.Allocator;

const AugmentedStep = @import("casscf_orbital.zig").AugmentedStep;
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
const OptimizeOptions = @import("molecular_optimization.zig").OptimizeOptions(GradientOptions);
const PrintOptions = @import("determinant.zig").PrintOptions;
const Stopwatch = @import("read_write.zig").Stopwatch;
const TwoElectron = @import("casscf_orbital.zig").TwoElectron;
const Thermochemistry = @import("frequency_analysis.zig").Thermochemistry;
const Vector = @import("tensor.zig").Vector;

const ao2mo1e = @import("integral_transform.zig").ao2mo1e;
const applyCayleyTransform = @import("casscf_orbital.zig").applyCayleyTransform;
const buildFittingIntegrals = @import("density_fitting.zig").buildFittingIntegrals;
const buildGeneralizedFock = @import("casscf_orbital.zig").buildGeneralizedFock;
const buildNonRedundantPairs = @import("casscf_orbital.zig").buildNonRedundantPairs;
const buildOrbitalStep = @import("casscf_orbital.zig").buildOrbitalStep;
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
const freeVectors = @import("tensor.zig").freeVectors;
const gemm = @import("linear_algebra.zig").gemm;
const generateDeterminants = @import("electronic_structure.zig").generateDeterminants;
const lowestOrbitalMode = @import("casscf_gradient.zig").lowestOrbitalMode;
const printDeterminants = @import("determinant.zig").printDeterminants;
const printf = @import("read_write.zig").printf;
const resolveThreads = @import("threading.zig").resolveThreads;
const spinEigenvalue = @import("spin_analysis.zig").spinEigenvalue;
const stateSpinSquared = @import("determinant.zig").stateSpinSquared;
const symmetricMatrixFunction = @import("linear_algebra.zig").symmetricMatrixFunction;

/// Restarts from a saddle point along its descent direction before the CASSCF solution is kept with a warning.
const STABILITY_ATTEMPTS = 3;

/// Curvature (Eh) of the CI-relaxed orbital Hessian below whose negative value a stationary point counts as a saddle point.
const STABILITY_THRESHOLD = 1e-5;

/// Initial trust radius, the largest norm of the orbital rotation step, which keeps the quadratic model and Cayley transform accurate.
const TRUST_RADIUS_INITIAL = 0.4;

/// Lower bound of the trust radius, which keeps noise-level energy ratios near convergence from freezing the orbitals.
const TRUST_RADIUS_MIN = 1e-3;

/// Upper bound of the trust radius reached by repeated expansions after well-predicted steps.
const TRUST_RADIUS_MAX = 1.0;

/// Factor that shortens a rejected step and reduces the trust radius after a poorly predicted step.
const TRUST_SHRINK = 0.7;

/// Factor that enlarges the trust radius after a step whose energy change matches the quadratic model.
const TRUST_GROW = 1.2;

/// Multiple of the rounding tolerance allowed as energy rise for a step whose predicted change is below rounding, covering CI solver noise.
const TRUST_NOISE = 1000;

/// Shortened trial steps tried before a CASSCF orbital step is declared unable to lower the energy.
const TRUST_ATTEMPTS = 20;

/// Configurations for CASSCF active space dimensions, iterations, and derivative calculations.
pub const Options = struct {
    active_electrons: u32,
    active_indices: ?[]const u32 = null,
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
    nthreads: ?u32 = null,
    optimize: ?OptimizeOptions = null,
    orbital_threshold: f64 = 1e-6,
    spin_penalty: ?f64 = null,
    stability: bool = true,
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

        dets: std.ArrayList([]const usize),

        energy: []T,

        grad: []Matrix(T) = &.{},
        hess: []Matrix(T) = &.{},
        nacv: []Matrix(T) = &.{},

        freqs: []Vector(T) = &.{},

        thermo: []Thermochemistry(T) = &.{},

        /// Frees all allocated memory associated with the CASSCF results.
        pub fn deinit(self: *@This(), gpa: Allocator) void {
            self.hartree_fock.deinit(gpa);

            self.C_mo.deinit(gpa);
            self.C_ci.deinit(gpa);
            gpa.free(self.energy);

            freeMatrices(T, self.grad, gpa);
            freeMatrices(T, self.hess, gpa);
            freeMatrices(T, self.nacv, gpa);

            freeVectors(T, self.freqs, gpa);

            if (self.thermo.len > 0) gpa.free(self.thermo);

            freeDeterminants(&self.dets, gpa);
        }

        /// Returns the expectation value <S^2> of the state, which is S(S+1) for a state with the total spin S.
        pub fn spinSquared(self: @This(), state: usize) f64 {
            return stateSpinSquared(T, self.C_ci, state, self.dets.items);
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
pub fn solve(comptime T: type, io: std.Io, opt: Options, ref: HartreeFockResult(T), guess: ?Matrix(T), log: bool, gpa: Allocator) !Result(T) {
    var hfres = ref;
    errdefer hfres.deinit(gpa);

    var timer = std.Io.Timestamp.now(io, .real);

    const space = try CasSpace.init(hfres.ints.sys.nel, opt.active_electrons, opt.active_orbitals, hfres.C_mo.ncol());

    if (log) {
        const fmt = "\nHARTREE-FOCK CYCLE TIME: {f}\n\nCASSCF SPACE: CAS({d}, {d})\n\n";

        try printf(io, fmt, .{ timer.untilNow(io, .real), opt.active_electrons, space.nact });
    }

    var dets = try generateDeterminants(hfres.ints.sys.nel, hfres.ints.sys.nbf, opt, gpa);

    errdefer freeDeterminants(&dets, gpa);

    if (opt.nstate > dets.items.len) {
        std.log.err("NUMBER OF REQUESTED CASSCF STATES EXCEEDS DETERMINANT COUNT", .{});

        return error.InvalidInput;
    }

    if (log) {
        try printf(io, "NUMBER OF CAS DETERMINANTS: {d}\n", .{dets.items.len});
    }

    var C = try Matrix(T).init(hfres.C_mo.nrow(), hfres.C_mo.ncol(), gpa);
    errdefer C.deinit(gpa);

    if (guess) |g| {
        try projectOrbitals(T, &C, g, hfres.ints.S.?, gpa);
    }

    if (guess == null) {
        C.copyFrom(hfres.C_mo);

        if (opt.active_indices) |indices| try selectActiveOrbitals(T, &C, indices, .{ space, hfres.ints.sys.nel / 2 }, gpa);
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
        const analytic_grad, const nthreads = .{ if (opt.gradient) |g| g == .analytic else false, resolveThreads(opt.nthreads) };

        var ref_fit = try buildFittingIntegrals(T, &hfres.ints, aux, opt.hartree_fock.aux_basis, analytic_grad, nthreads, gpa);

        ref_fit.deinit(gpa);
    }

    const cas: CasState(T) = .{ .dets = dets.items, .weights = weights, .space = space };

    try evaluateCasscf(T, io, &C, hfres.ints, cas, opt, log, gpa);

    if (opt.stability and space.nrot() > 0) try stabilizeOrbitals(T, io, &C, hfres.ints, cas, opt, log, gpa);

    try canonicalizeOrbitals(T, &C, hfres.ints, space, gpa);

    var final_energies, var final_C_ci = try computeCasCiInOrbitals(T, hfres.ints, C, cas, opt, gpa);

    errdefer {
        final_energies.deinit(gpa);

        final_C_ci.deinit(gpa);
    }

    if (log) {
        if (opt.nstate == 1) {
            try printf(io, "\nFINAL CASSCF ENERGY: {d:.14} Eh\n", .{final_energies.at(0)});
        }

        if (opt.nstate > 1) {
            try printf(io, "\n", .{});

            var final_sa_energy: T = 0;

            for (0..opt.nstate) |s| {
                final_sa_energy += weights[s] * final_energies.at(s);

                try printf(io, "STATE {d:2} FINAL CASSCF ENERGY: {d:.14} Eh\n", .{ s, final_energies.at(s) });
            }

            try printf(io, "\nSTATE-AVERAGED FINAL CASSCF ENERGY: {d:.14} Eh\n", .{final_sa_energy});
        }

        const prt_opt: PrintOptions = .{ .nstates = opt.nstate, .ncore = space.ncore, .norbs = space.nact };

        try printDeterminants(T, io, final_C_ci, C, hfres.ints.S.?, dets.items, prt_opt, gpa);
    }

    var grad: []Matrix(T) = &.{};

    errdefer freeMatrices(T, grad, gpa);

    if (opt.gradient) |g| switch (g) {
        .analytic => |a| {
            const states = a.states orelse &[_]u32{0};

            try ensureDerivativeIntegrals(T, &hfres.ints, resolveThreads(opt.nthreads), gpa);

            grad = try calculateCasscfGradient(T, hfres, C, .{ final_energies, final_C_ci }, cas, states, gpa);
        },
        .numeric => {},
    };

    return .{
        .hartree_fock = hfres,
        .dets = dets,
        .energy = final_energies.data,
        .C_mo = C,
        .grad = grad,
        .C_ci = final_C_ci,
    };
}

/// Executes the two-step CASSCF macro-iteration cycle alternating configuration and orbital optimizations.
fn evaluateCasscf(comptime T: type, io: std.Io, C: *Matrix(T), ints: anytype, cas: CasState(T), opt: Options, log: bool, gpa: Allocator) !void {
    const dets, const weights, const space = .{ cas.dets, cas.weights, cas.space };

    if (log) {
        const fmt = "\nCASSCF MACRO-ITERATION CYCLE\n{s:4} {s:20} {s:9} {s:9} {s:9}\n";

        try printf(io, fmt, .{ "ITER", "TOTAL ENERGY (Eh)", "|DE| (Eh)", "MAX(G)", "TIME" });
    }

    var accepted_ci: ?struct { Vector(T), Matrix(T) } = null;

    defer if (accepted_ci) |*ci| {
        ci[0].deinit(gpa);
        ci[1].deinit(gpa);
    };

    var radius: T = TRUST_RADIUS_INITIAL;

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

        const converged = (space.nrot() == 0 or (iter > 0 and e_diff < opt.threshold)) and grad_norm < opt.orbital_threshold;

        if (!converged and iter + 1 < opt.iterations) {
            var kappa = try Matrix(T).init(nmo, nmo, gpa);
            defer kappa.deinit(gpa);

            const mo = .{ .h = h_mo, .two_e = two_e, .gradient = g_orb, .rdm = .{ D_act, d_act } };

            for ([_]bool{ true, false }) |augmented| {
                kappa.zero();

                const model = try buildOrbitalStep(T, &kappa, mo, space, augmented, gpa);

                accepted_ci = try trustStep(T, C, &kappa, ints, cas, opt, .{ sa_energy, model, &radius }, gpa);

                if (accepted_ci != null or model == null) break;
            }

            if (accepted_ci == null) {
                std.log.err("CASSCF ORBITAL STEP DID NOT LOWER THE ENERGY AFTER {d} SHORTENED TRIALS", .{TRUST_ATTEMPTS});

                return error.CasscfDidNotConverge;
            }
        }

        if (log) {
            var time_buf: [32]u8 = undefined;

            const time_str = formatElapsed(&time_buf, sw.start.untilNow(io, .real));

            try printf(io, "{d:4} {d:20.14} {e:9.3} {e:9.3} {s:9}\n", .{ iter + 1, sa_energy, e_diff, grad_norm, time_str });
        }

        if (converged) break;
    } else {
        std.log.err("CASSCF DID NOT CONVERGE WITHIN {d} ITERATIONS", .{opt.iterations});

        return error.CasscfDidNotConverge;
    }
}

/// Follows the lowest mode of the CI-relaxed orbital Hessian downhill from saddle points until the CASSCF solution is a local minimum.
fn stabilizeOrbitals(comptime T: type, io: std.Io, C: *Matrix(T), ints: anytype, cas: CasState(T), opt: Options, log: bool, gpa: Allocator) !void {
    const pairs = try buildNonRedundantPairs(cas.space, gpa);
    defer gpa.free(pairs);

    var kappa = try Matrix(T).init(cas.space.nmo, cas.space.nmo, gpa);
    defer kappa.deinit(gpa);

    for (0..STABILITY_ATTEMPTS + 1) |attempt| {
        var ci = try computeCasCiInOrbitals(T, ints, C.*, cas, opt, gpa);

        defer {
            ci[0].deinit(gpa);
            ci[1].deinit(gpa);
        }

        var mode = try lowestOrbitalMode(T, ints, C.*, ci, cas, pairs, gpa) orelse {
            return std.log.warn("CASSCF STABILITY IS UNDEFINED BECAUSE DEGENERATE CI STATES COUPLE TO THE ORBITALS", .{});
        };

        defer mode.deinit(gpa);

        if (log) try printf(io, "\nLOWEST ORBITAL HESSIAN EIGENVALUE: {e:.3} Eh\n", .{mode.curvature});

        if (mode.curvature > -STABILITY_THRESHOLD) return;

        if (attempt == STABILITY_ATTEMPTS) break;

        var radius: T = TRUST_RADIUS_INITIAL;

        kappa.zero();

        for (pairs, mode.direction.data) |pair, v| {
            kappa.ptr(pair.p, pair.q).* = 0 + radius * v;
            kappa.ptr(pair.q, pair.p).* = 0 - radius * v;
        }

        const model: AugmentedStep(T) = .{ .slope = 0, .curvature = radius * radius * mode.curvature, .norm = radius };

        const energy = stateAverageEnergy(T, ci[0], cas.weights);

        var lowered = try trustStep(T, C, &kappa, ints, cas, opt, .{ energy, model, &radius }, gpa) orelse break;

        lowered[0].deinit(gpa);
        lowered[1].deinit(gpa);

        if (log) try printf(io, "\nCASSCF CONVERGED TO A SADDLE POINT, RESTARTING ALONG THE DESCENT DIRECTION\n", .{});

        try evaluateCasscf(T, io, C, ints, cas, opt, log, gpa);
    }

    std.log.warn("CASSCF SOLUTION IS A SADDLE POINT AND NOT A MINIMUM OF THE ENERGY", .{});
}

/// Averages the CAS-CI energies over the states that determine the orbital gradient.
fn stateAverageEnergy(comptime T: type, energies: Vector(T), weights: []const T) T {
    var energy: T = 0;

    for (weights, 0..) |w, i| energy += w * energies.at(i);

    return energy;
}

/// Scales the step into the trust radius and shortens it until the relaxed CAS-CI energy does not rise, or returns null if it never does.
fn trustStep(comptime T: type, C: *Matrix(T), kappa: *Matrix(T), ints: anytype, cas: CasState(T), opt: Options, ref: anytype, gpa: Allocator) !?struct { Vector(T), Matrix(T) } {
    const energy: T, const model: ?AugmentedStep(T), const radius: *T = ref;

    var trial = try Matrix(T).init(C.nrow(), C.ncol(), gpa);
    defer trial.deinit(gpa);

    const roundoff = 8 * std.math.floatEps(T) * @max(1, @abs(energy));

    var scale: T = if (model) |m| @min(1, radius.* / m.norm) else 1;

    kappa.muls(scale);

    for (0..TRUST_ATTEMPTS) |_| {
        trial.copyFrom(C.*);

        try applyCayleyTransform(T, &trial, kappa.*, gpa);

        var ci = try computeCasCiInOrbitals(T, ints, trial, cas, opt, gpa);

        const change = stateAverageEnergy(T, ci[0], cas.weights) - energy;

        const predicted: ?T = if (model) |m| m.predict(scale) else null;

        const resolved = if (predicted) |p| p < -roundoff else true;

        if (change <= if (resolved) roundoff else TRUST_NOISE * roundoff) {
            if (predicted) |p| if (resolved) updateTrustRadius(T, radius, change / p);

            C.copyFrom(trial);

            return ci;
        }

        ci[0].deinit(gpa);
        ci[1].deinit(gpa);

        if (model) |m| radius.* = @max(TRUST_SHRINK * scale * m.norm, TRUST_RADIUS_MIN);

        kappa.muls(TRUST_SHRINK);

        scale *= TRUST_SHRINK;
    }

    return null;
}

/// Shrinks the trust radius when the actual energy change is under a quarter of the predicted one and grows it above three quarters.
fn updateTrustRadius(comptime T: type, radius: *T, ratio: T) void {
    if (ratio < 0.25) radius.* = @max(TRUST_SHRINK * radius.*, TRUST_RADIUS_MIN);

    if (ratio > 0.75) radius.* = @min(TRUST_GROW * radius.*, TRUST_RADIUS_MAX);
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

/// Reorders the orbitals so the 1-based indices form the active space, the remaining occupied ones the core, and the rest the virtuals.
fn selectActiveOrbitals(comptime T: type, C: *Matrix(T), indices: []const u32, ref: struct { CasSpace, usize }, gpa: Allocator) !void {
    const space, const nocc, const nmo = .{ ref[0], ref[1], C.ncol() };

    for (indices) |index| if (index > nmo) {
        std.log.err("CASSCF ACTIVE ORBITAL INDEX {d} EXCEEDS THE {d} MOLECULAR ORBITALS", .{ index, nmo });

        return error.InvalidInput;
    };

    var nsel_occ: usize = 0;

    for (indices) |index| nsel_occ += @intFromBool(index <= nocc);

    if (nsel_occ != nocc - space.ncore) {
        const fmt = "CASSCF ACTIVE INDICES MUST SELECT {d} OCCUPIED AND {d} VIRTUAL HARTREE-FOCK ORBITALS, NOT {d} AND {d}";

        std.log.err(fmt, .{ nocc - space.ncore, space.nact - (nocc - space.ncore), nsel_occ, space.nact - nsel_occ });

        return error.InvalidInput;
    }

    const order = try gpa.alloc(usize, nmo);
    defer gpa.free(order);

    var next: usize = 0;

    for (0..nmo) |p| if (std.mem.indexOfScalar(u32, indices, @intCast(p + 1)) == null) {
        order[if (next < space.ncore) next else next + space.nact] = p;

        next += 1;
    };

    for (indices, space.ncore..) |index, u| order[u] = index - 1;

    var C_ref = try C.clone(gpa);
    defer C_ref.deinit(gpa);

    for (0..C.nrow()) |mu| for (order, 0..) |p, q| C.set(mu, q, C_ref.at(mu, p));
}
