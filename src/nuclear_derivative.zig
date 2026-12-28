//! Numerical nuclear gradients and Hessians via finite differences for molecular geometry optimization.

const std = @import("std");

const Allocator = std.mem.Allocator;

const electronic_structure = @import("electronic_structure.zig");

const InitialGuess = @import("electronic_structure.zig").InitialGuess;
const Matrix = @import("tensor.zig").Matrix;
const MolecularSystem = @import("molecular_system.zig").MolecularSystem;

const alignPhases = @import("determinant.zig").alignPhases;
const resolveThreads = @import("threading.zig").resolveThreads;
const stateSpinSquared = @import("determinant.zig").stateSpinSquared;
const det = @import("linear_algebra.zig").det;
const freeDeterminants = @import("determinant.zig").freeDeterminants;
const freeMatrices = @import("tensor.zig").freeMatrices;
const gemm = @import("linear_algebra.zig").gemm;
const getSymbol = @import("constants.zig").getSymbol;
const initMatrices = @import("tensor.zig").initMatrices;
const mo2msCoef = @import("integral_transform.zig").mo2msCoef;
const printf = @import("read_write.zig").printf;

/// Quoted Cartesian axis names used in derivative log messages.
const axis_labels = [_][]const u8{ "'x'", "'y'", "'z'" };

/// Target accuracy in Eh/Bohr of numerical gradients, whose error from displaced energies converged to delta is about delta / h.
const GRADIENT_ACCURACY = 1e-5;

/// Target accuracy in Eh/Bohr^2 of Hessians, whose error from displaced calculations converged to delta is 4 delta / h^2 or delta / h.
const HESSIAN_ACCURACY = 1e-4;

/// Target accuracy in 1/Bohr of numerical NACVs, whose error from displaced wavefunctions converged to delta is about delta / h.
const NACV_ACCURACY = 1e-5;

/// Smallest energy deviation (Eh) that reveals a reference calculation converged to another solution than the differentiated one.
const REFERENCE_TOLERANCE = 1e-6;

/// Smallest automatic convergence threshold, below which the round-off of double precision total energies dominates.
const THRESHOLD_MIN = 1e-12;

/// Options for computing nuclear gradients analytically or numerically, optionally for selected electronic states.
pub fn GradientOptions(comptime multistate: bool) type {
    return union(enum) {
        analytic: if (multistate) struct { states: ?[]const u32 = null } else struct {},
        numeric: NumericOptions(multistate, 1e-4),
    };
}

/// Options for computing nuclear Hessians by finite differences of energies or of analytic gradients, optionally for selected states.
pub fn HessianOptions(comptime multistate: bool) type {
    return union(enum) {
        numeric: NumericOptions(multistate, 1e-3),
        seminumeric: NumericOptions(multistate, 1e-3),
    };
}

/// Options for computing nonadiabatic coupling vectors between state pairs by finite differences.
pub const NacvOptions = union(enum) {
    numeric: struct { pairs: ?[]const [2]u32 = null, step: f64 = 1e-4, threshold: ?f64 = null },
};

/// Finite difference step, larger for second derivatives against 1/h^2 noise, and convergence threshold of the displaced calculations.
fn NumericOptions(comptime multistate: bool, comptime default_step: f64) type {
    const Single = struct { step: f64 = default_step, threshold: ?f64 = null };

    return if (multistate) struct { states: ?[]const u32 = null, step: f64 = default_step, threshold: ?f64 = null } else Single;
}

/// Finite difference context: system, IO, allocator, logging, and the guess and state energies of the differentiated calculation.
pub fn DerivativeContext(comptime T: type) type {
    return struct {
        gpa: Allocator,
        io: std.Io,
        log: bool = false,
        sys: *MolecularSystem(T),
        guess: InitialGuess(T) = .{},
        energy: []const T,
    };
}

/// Quantity evaluated at a displaced geometry: the state energies or the flattened analytic nuclear gradients of the states.
const Quantity = enum { energy, gradient };

/// Computes nuclear gradients of electronic states using central finite differences.
pub fn calculateNumericalGradient(comptime T: type, ctx: DerivativeContext(T), runFn: anytype, opt: anytype, states: []const u32) anyerror![]Matrix(T) {
    const grad = try initMatrices(T, states.len, ctx.sys.atoms.len, 3, ctx.gpa);
    errdefer freeMatrices(T, grad, ctx.gpa);

    const h, const numeric = .{ @as(T, @floatCast(opt.gradient.?.numeric.step)), opt.gradient.?.numeric };

    const delta = automaticThreshold(numeric.threshold, GRADIENT_ACCURACY * numeric.step);

    const run_opt = displacedOptions(opt, delta);

    try logThreshold(ctx, delta);

    const n = @as(usize, std.mem.max(u32, states)) + 1;

    const energies = try ctx.gpa.alloc(T, 2 * n);
    defer ctx.gpa.free(energies);

    const ep, const em = .{ energies[0..n], energies[n .. 2 * n] };

    var res_ref = try runFn(T, ctx.io, run_opt, ctx.sys, ctx.guess, false, ctx.gpa);
    defer res_ref.deinit(ctx.gpa);

    try checkReference(T, ctx, opt, res_ref.energy);

    if (res_ref.energy.len < n) return stateUnavailable();

    const guess = electronic_structure.getGuess(T, res_ref);

    for (0..ctx.sys.atoms.len) |i| for (0..3) |j| {
        try computeDisplaced(T, .energy, ctx, runFn, run_opt, .{ i * 3 + j, 0 + h }, guess, ep);
        try computeDisplaced(T, .energy, ctx, runFn, run_opt, .{ i * 3 + j, 0 - h }, guess, em);

        for (states, 0..) |s, s_idx| {
            grad[s_idx].ptr(i, j).* = (ep[s] - em[s]) / (2 * h);

            if (ctx.log) {
                try logGradient(T, ctx.io, opt, ctx.sys.atoms, s, i, j, grad[s_idx].at(i, j));
            }
        }
    };

    return grad;
}

/// Computes nuclear Hessians of electronic states using finite differences of energies.
pub fn calculateNumericalHessian(comptime T: type, ctx: DerivativeContext(T), runFn: anytype, opt: anytype, states: []const u32) anyerror![]Matrix(T) {
    const hess = try initMatrices(T, states.len, 3 * ctx.sys.atoms.len, 3 * ctx.sys.atoms.len, ctx.gpa);
    errdefer freeMatrices(T, hess, ctx.gpa);

    const h, const numeric = .{ @as(T, @floatCast(opt.hessian.?.numeric.step)), opt.hessian.?.numeric };

    const delta = automaticThreshold(numeric.threshold, 0.25 * HESSIAN_ACCURACY * numeric.step * numeric.step);

    const run_opt = displacedOptions(opt, delta);

    try logThreshold(ctx, delta);

    const n = @as(usize, std.mem.max(u32, states)) + 1;

    const energies = try ctx.gpa.alloc(T, 7 * n);
    defer ctx.gpa.free(energies);

    const er, const ep, const em = .{ energies[0..n], energies[n .. 2 * n], energies[2 * n .. 3 * n] };

    const epp, const epm = .{ energies[3 * n .. 4 * n], energies[4 * n .. 5 * n] };
    const emp, const emm = .{ energies[5 * n .. 6 * n], energies[6 * n .. 7 * n] };

    var res_ref = try runFn(T, ctx.io, run_opt, ctx.sys, ctx.guess, false, ctx.gpa);
    defer res_ref.deinit(ctx.gpa);

    try checkReference(T, ctx, opt, res_ref.energy);

    if (res_ref.energy.len < n) return stateUnavailable();

    const guess = electronic_structure.getGuess(T, res_ref);

    @memcpy(er, res_ref.energy[0..er.len]);

    for (0..3 * ctx.sys.atoms.len) |a| {
        try computeDisplaced(T, .energy, ctx, runFn, run_opt, .{ a, 0 + h }, guess, ep);
        try computeDisplaced(T, .energy, ctx, runFn, run_opt, .{ a, 0 - h }, guess, em);

        for (states, 0..) |s, s_idx| {
            hess[s_idx].ptr(a, a).* = (ep[s] - 2 * er[s] + em[s]) / (h * h);

            if (ctx.log) {
                try logHessian(T, ctx.io, opt, ctx.sys.atoms, s, a, a, hess[s_idx].at(a, a));
            }
        }

        for (a + 1..3 * ctx.sys.atoms.len) |b| {
            try computeDisplaced(T, .energy, ctx, runFn, run_opt, .{ a, h, b, h }, guess, epp);

            try computeDisplaced(T, .energy, ctx, runFn, run_opt, .{ a, h, b, -h }, guess, epm);
            try computeDisplaced(T, .energy, ctx, runFn, run_opt, .{ a, -h, b, h }, guess, emp);

            try computeDisplaced(T, .energy, ctx, runFn, run_opt, .{ a, -h, b, -h }, guess, emm);

            for (states, 0..) |s, s_idx| {
                const val = (epp[s] - epm[s] - emp[s] + emm[s]) / (4 * h * h);

                hess[s_idx].ptr(a, b).* = val;
                hess[s_idx].ptr(b, a).* = val;

                if (ctx.log) {
                    try logHessian(T, ctx.io, opt, ctx.sys.atoms, s, a, b, val);
                }
            }
        }
    }

    return hess;
}

/// Computes nuclear Hessians of electronic states from central differences of analytic gradients, H_ab = (g_b(+h_a) - g_b(-h_a)) / 2h.
pub fn calculateSeminumericalHessian(comptime T: type, ctx: DerivativeContext(T), runFn: anytype, opt: anytype, states: []const u32) anyerror![]Matrix(T) {
    const ncoor, const numeric = .{ 3 * ctx.sys.atoms.len, opt.hessian.?.seminumeric };

    const hess = try initMatrices(T, states.len, ncoor, ncoor, ctx.gpa);
    errdefer freeMatrices(T, hess, ctx.gpa);

    const h: T, const delta = .{ @floatCast(numeric.step), automaticThreshold(numeric.threshold, HESSIAN_ACCURACY * numeric.step) };

    const ref_opt = displacedOptions(opt, delta);

    try logThreshold(ctx, delta);

    const grads = try ctx.gpa.alloc(T, 2 * states.len * ncoor);
    defer ctx.gpa.free(grads);

    const gp, const gm = .{ grads[0 .. states.len * ncoor], grads[states.len * ncoor ..] };

    var res_ref = try runFn(T, ctx.io, ref_opt, ctx.sys, ctx.guess, false, ctx.gpa);
    defer res_ref.deinit(ctx.gpa);

    try checkReference(T, ctx, opt, res_ref.energy);

    const guess, const grad_opt = .{ electronic_structure.getGuess(T, res_ref), analyticGradientOptions(ref_opt, states) };

    for (0..ncoor) |a| {
        try computeDisplaced(T, .gradient, ctx, runFn, grad_opt, .{ a, 0 + h }, guess, gp);
        try computeDisplaced(T, .gradient, ctx, runFn, grad_opt, .{ a, 0 - h }, guess, gm);

        for (hess, 0..) |*H, s_idx| for (0..ncoor) |b| {
            H.ptr(a, b).* = (gp[s_idx * ncoor + b] - gm[s_idx * ncoor + b]) / (2 * h);
        };
    }

    for (hess, states) |*H, s| {
        H.symmetrize();

        if (ctx.log) for (0..ncoor) |a| for (a..ncoor) |b| try logHessian(T, ctx.io, opt, ctx.sys.atoms, s, a, b, H.at(a, b));
    }

    return hess;
}

/// Computes nonadiabatic coupling vectors between state pairs using central finite differences.
pub fn calculateNumericalNacv(comptime T: type, ctx: DerivativeContext(T), runFn: anytype, opt: anytype, pairs: []const [2]u32) anyerror![]Matrix(T) {
    const generalized = electronic_structure.isGeneralized(opt);

    const nacvs = try initMatrices(T, pairs.len, ctx.sys.atoms.len, 3, ctx.gpa);
    errdefer freeMatrices(T, nacvs, ctx.gpa);

    const h, const numeric = .{ @as(T, @floatCast(opt.nacv.?.numeric.step)), opt.nacv.?.numeric };

    var max_state: usize = 0;

    for (pairs) |pair| {
        if (pair[0] > max_state) max_state = pair[0];
        if (pair[1] > max_state) max_state = pair[1];
    }

    const delta = automaticThreshold(numeric.threshold, NACV_ACCURACY * numeric.step);

    const modified_opt = displacedOptions(opt, delta);

    try logThreshold(ctx, delta);

    if (comptime electronic_structure.isMultiState(@TypeOf(modified_opt))) {
        const required = @as(u32, @intCast(max_state + 1));

        if (modified_opt.nstate < required) {
            std.log.err("REQUESTED NACV STATE COUNT IS NOT AVAILABLE IN THE ELECTRONIC STRUCTURE CALCULATION", .{});

            return error.InvalidInput;
        }
    }

    var res_ref = try runFn(T, ctx.io, modified_opt, ctx.sys, ctx.guess, false, ctx.gpa);
    defer res_ref.deinit(ctx.gpa);

    try checkReference(T, ctx, opt, res_ref.energy);

    var dets = try electronic_structure.generateDeterminants(ctx.sys.nel, ctx.sys.nbf, opt, ctx.gpa);

    defer freeDeterminants(&dets, ctx.gpa);

    var C_ref = electronic_structure.getOrbitals(T, res_ref);

    alignPhases(T, &C_ref, &res_ref.C_ci, ctx.guess.C_mo, ctx.guess.C_ci, dets.items, generalized, null);

    const guess = electronic_structure.getGuess(T, res_ref);

    const C_ci_ref = res_ref.C_ci;

    if (C_ci_ref.ncol() <= max_state) {
        std.log.err("STATE REQUESTED FOR NUMERICAL NACV IS NOT AVAILABLE IN THE ELECTRONIC STRUCTURE CALCULATION", .{});

        return error.InvalidInput;
    }

    for (pairs) |pair| {
        const s2_0 = stateSpinSquared(T, C_ci_ref, pair[0], dets.items);
        const s2_1 = stateSpinSquared(T, C_ci_ref, pair[1], dets.items);

        if (@abs(s2_0 - s2_1) > 0.5) {
            const params = .{ s2_0, s2_1 };

            std.log.err("NONADIABATIC COUPLING REQUIRES MATCHING SPIN (<S^2> = {d:.2} VS {d:.2}) ACROSS STATE PAIRS", params);

            return error.InvalidInput;
        }
    }

    var sys_m = try ctx.sys.clone(ctx.gpa);
    defer sys_m.deinit(ctx.gpa);

    var sys_p = try ctx.sys.clone(ctx.gpa);
    defer sys_p.deinit(ctx.gpa);

    const nthreads = resolveThreads(opt.nthreads);

    const nsp = 2 * ctx.sys.nbf;

    var C_ref_ms = if (generalized) C_ref else try Matrix(T).initZero(nsp, nsp, ctx.gpa);
    defer if (!generalized) C_ref_ms.deinit(ctx.gpa);

    if (!generalized) mo2msCoef(T, &C_ref_ms, C_ref);

    var S_ms = try Matrix(T).init(nsp, nsp, ctx.gpa);
    defer S_ms.deinit(ctx.gpa);

    var tmp = try Matrix(T).init(nsp, nsp, ctx.gpa);
    defer tmp.deinit(ctx.gpa);

    var C_m_buf = if (!generalized) try Matrix(T).initZero(nsp, nsp, ctx.gpa) else undefined;
    defer if (!generalized) C_m_buf.deinit(ctx.gpa);

    var C_p_buf = if (!generalized) try Matrix(T).initZero(nsp, nsp, ctx.gpa) else undefined;
    defer if (!generalized) C_p_buf.deinit(ctx.gpa);

    const couplings = try ctx.gpa.alloc(T, pairs.len);
    defer ctx.gpa.free(couplings);

    for (0..ctx.sys.atoms.len) |i| for (0..3) |j| {
        const coord_idx = i * 3 + j;

        sys_m.coors[coord_idx] -= h;

        sys_m.updateCoords();

        defer {
            sys_m.coors[coord_idx] += h;

            sys_m.updateCoords();
        }

        sys_p.coors[coord_idx] += h;

        sys_p.updateCoords();

        defer {
            sys_p.coors[coord_idx] -= h;

            sys_p.updateCoords();
        }

        var res_m = try runFn(T, ctx.io, modified_opt, &sys_m, guess, false, ctx.gpa);
        defer res_m.deinit(ctx.gpa);

        var res_p = try runFn(T, ctx.io, modified_opt, &sys_p, guess, false, ctx.gpa);
        defer res_p.deinit(ctx.gpa);

        var S_as = try sys_m.overlapBetween(sys_p, true, nthreads, ctx.gpa);
        defer S_as.deinit(ctx.gpa);

        const C_m = electronic_structure.getOrbitals(T, res_m);
        const C_p = electronic_structure.getOrbitals(T, res_p);

        var C_m_ms = if (generalized) C_m else C_m_buf;

        if (!generalized) mo2msCoef(T, &C_m_ms, C_m);

        var C_p_ms = if (generalized) C_p else C_p_buf;

        if (!generalized) mo2msCoef(T, &C_p_ms, C_p);

        alignPhases(T, &C_m_ms, &res_m.C_ci, C_ref_ms, C_ci_ref, dets.items, true, null);
        alignPhases(T, &C_p_ms, &res_p.C_ci, C_ref_ms, C_ci_ref, dets.items, true, null);

        gemm(T, &tmp, S_as, C_p_ms, 1, 0, false, false);

        gemm(T, &S_ms, C_m_ms, tmp, 1, 0, true, false);

        try accumulateNacv(T, couplings, S_ms, .{ res_m.C_ci, res_p.C_ci }, dets.items, pairs, ctx.gpa);

        for (0..pairs.len) |p_idx| {
            nacvs[p_idx].ptr(i, j).* = couplings[p_idx] / (4 * h);
        }

        if (ctx.log) {
            const sym = try getSymbol(ctx.sys.atoms[i]);

            const fmt = "NONADIABATIC COUPLING STATES {d}/{d} FOR ATOM {d:02} ({s:2}) IN DIRECTION {s}: {d:20.14}\n";

            for (pairs, 0..) |pair, p_idx| {
                try printf(ctx.io, fmt, .{ pair[0], pair[1], i, sym, axis_labels[j], nacvs[p_idx].at(i, j) });
            }
        }
    };

    return nacvs;
}

/// Generates all unique upper-triangular state index pairs for nonadiabatic coupling evaluation.
pub fn generatePairs(n: usize, gpa: Allocator) ![][2]u32 {
    const pairs = try gpa.alloc([2]u32, if (n < 2) 0 else n * (n - 1) / 2);

    var idx: usize = 0;

    for (0..n) |i| for (i + 1..n) |j| {
        pairs[idx] = .{ @intCast(i), @intCast(j) };

        idx += 1;
    };

    return pairs;
}

/// Accumulates nonadiabatic coupling vector elements by contracting determinant overlaps with CI coefficients.
fn accumulateNacv(comptime T: type, couplings: []T, S_MS: Matrix(T), C_ci: [2]Matrix(T), dets: []const []const usize, pairs: []const [2]u32, gpa: Allocator) !void {
    const nel = dets[0].len;

    var M = try Matrix(T).init(nel, nel, gpa);
    defer M.deinit(gpa);

    @memset(couplings, 0);

    for (0..dets.len) |a| for (0..dets.len) |b| {
        var any_active = false;

        for (pairs) |pair| {
            const C_0011 = C_ci[0].at(a, pair[0]) * C_ci[1].at(b, pair[1]);
            const C_0110 = C_ci[0].at(a, pair[1]) * C_ci[1].at(b, pair[0]);

            const diff = C_0011 - C_0110;

            if (@abs(diff) >= 1e-15) {
                any_active = true;

                break;
            }
        }

        if (!any_active) continue;

        for (0..nel) |r| for (0..nel) |c| {
            M.ptr(r, c).* = S_MS.at(dets[a][r], dets[b][c]);
        };

        const d = det(T, &M);

        for (pairs, 0..) |pair, p_idx| {
            const C_0011 = C_ci[0].at(a, pair[0]) * C_ci[1].at(b, pair[1]);
            const C_0110 = C_ci[0].at(a, pair[1]) * C_ci[1].at(b, pair[0]);

            const diff = C_0011 - C_0110;

            couplings[p_idx] += diff * d;
        }
    };
}

/// Returns the displaced calculation options with analytic nuclear gradients requested for the given electronic states.
fn analyticGradientOptions(opt: anytype, states: []const u32) @TypeOf(opt) {
    var grad_opt = opt;

    const Analytic = @FieldType(@typeInfo(@TypeOf(opt.gradient)).optional.child, "analytic");

    grad_opt.gradient = .{ .analytic = if (comptime @hasField(Analytic, "states")) .{ .states = states } else .{} };

    return grad_opt;
}

/// Returns the user convergence threshold of the displaced calculations, or the target accuracy error bound floored at THRESHOLD_MIN.
fn automaticThreshold(user: ?f64, error_bound: f64) f64 {
    return user orelse @max(THRESHOLD_MIN, error_bound);
}

/// Fails if the restarted reference converged to another solution, comparing the state-averaged CASSCF energy or else every state energy.
fn checkReference(comptime T: type, ctx: DerivativeContext(T), opt: anytype, energy: []const T) !void {
    if (energy.len != ctx.energy.len) return stateUnavailable();

    var deviation: T = 0;

    if (comptime @hasField(@TypeOf(opt), "weights")) {
        var sum: T = 0;

        for (0..opt.nstate) |s| {
            const w: T = if (opt.weights) |weights| @floatCast(weights[s]) else 1;

            deviation += w * (energy[s] - ctx.energy[s]);

            sum += w;
        }

        deviation = @abs(deviation / sum);
    } else for (energy, ctx.energy) |a, b| {
        deviation = @max(deviation, @abs(a - b));
    }

    if (deviation <= referenceTolerance(opt)) return;

    std.log.err("REFERENCE OF THE FINITE DIFFERENCES CONVERGED TO A DIFFERENT SOLUTION WITH ENERGY DEVIATION {e:.3} Eh", .{deviation});

    return error.ReferenceNotReproduced;
}

/// Evaluates the state energies or flattened state gradients of the calculation at the geometry displaced by the (coordinate, step) pairs.
fn computeDisplaced(comptime T: type, comptime kind: Quantity, ctx: DerivativeContext(T), runFn: anytype, opt: anytype, perts: anytype, guess: InitialGuess(T), out: []T) !void {
    std.debug.assert(@typeInfo(@TypeOf(perts)).@"struct".field_names.len % 2 == 0);

    const sys = ctx.sys;

    var original_coors: [@typeInfo(@TypeOf(perts)).@"struct".field_names.len / 2]T = undefined;

    inline for (0..@typeInfo(@TypeOf(perts)).@"struct".field_names.len / 2) |idx| {
        original_coors[idx] = sys.coors[perts[idx * 2]];
        sys.coors[perts[idx * 2]] += perts[idx * 2 + 1];
    }

    sys.updateCoords();

    defer {
        inline for (0..@typeInfo(@TypeOf(perts)).@"struct".field_names.len / 2) |idx| {
            sys.coors[perts[idx * 2 + 0]] = original_coors[idx];
        }

        sys.updateCoords();
    }

    var res = try runFn(T, ctx.io, opt, sys, guess, false, ctx.gpa);
    defer res.deinit(ctx.gpa);

    switch (kind) {
        .energy => {
            if (res.energy.len < out.len) return stateUnavailable();

            @memcpy(out, res.energy[0..out.len]);
        },
        .gradient => {
            const ncoor = 3 * sys.atoms.len;

            if (res.grad.len * ncoor != out.len) return stateUnavailable();

            for (res.grad, 0..) |g, s_idx| @memcpy(out[s_idx * ncoor .. (s_idx + 1) * ncoor], g.data);
        },
    }
}

/// Returns the options of the reference and displaced calculations: derivatives stripped and every convergence threshold at most delta.
fn displacedOptions(opt: anytype, delta: f64) @TypeOf(opt) {
    var clean = electronic_structure.stripSecondaryOptions(opt, .{});

    if (comptime @hasField(@TypeOf(clean), "hartree_fock")) clean.hartree_fock.response = clean.hartree_fock.response orelse .{};

    if (comptime @hasField(@TypeOf(clean), "stability")) clean.stability = false;

    tightenThresholds(&clean, delta);

    return clean;
}

/// Prints numerical nuclear gradient components, labelled with the electronic state for multi-state methods.
fn logGradient(comptime T: type, io: std.Io, opt: anytype, atoms: []const i32, s: u32, i: usize, j: usize, val: T) !void {
    var buf: [32]u8 = undefined;

    const state, const sym = .{ try stateLabel(opt, s, &buf), try getSymbol(atoms[i]) };

    try printf(io, "NUCLEAR GRADIENT{s} FOR ATOM {d:02} ({s:2}) IN DIRECTION {s}: {d:20.14}\n", .{ state, i, sym, axis_labels[j], val });
}

/// Prints numerical nuclear Hessian components, labelled with the electronic state for multi-state methods.
fn logHessian(comptime T: type, io: std.Io, opt: anytype, atoms: []const i32, s: u32, a: usize, b: usize, val: T) !void {
    var buf: [32]u8 = undefined;

    const state, const sym_a, const sym_b = .{ try stateLabel(opt, s, &buf), try getSymbol(atoms[a / 3]), try getSymbol(atoms[b / 3]) };

    const fmt = "NUCLEAR HESSIAN{s} FOR ATOM {d:02} ({s:2}) DIR {s} AND ATOM {d:02} ({s:2}) DIR {s}: {d:20.14}\n";

    try printf(io, fmt, .{ state, a / 3, sym_a, axis_labels[a % 3], b / 3, sym_b, axis_labels[b % 3], val });
}

/// Prints the convergence threshold cap of the reference and displaced calculations before the derivative components.
fn logThreshold(ctx: anytype, delta: f64) !void {
    if (ctx.log) try printf(ctx.io, "\nFINITE DIFFERENCE CONVERGENCE THRESHOLD: {e:.1}\n\n", .{delta});
}

/// Returns the largest energy deviation between two runs to the same solution under the thresholds of the calculation and its reference.
fn referenceTolerance(opt: anytype) f64 {
    var tolerance: f64 = @max(REFERENCE_TOLERANCE, if (comptime @hasField(@TypeOf(opt), "threshold")) 100 * opt.threshold else 0);

    if (comptime @hasField(@TypeOf(opt), "orbital_threshold")) tolerance = @max(tolerance, opt.orbital_threshold);

    if (comptime @hasField(@TypeOf(opt), "hartree_fock")) tolerance = @max(tolerance, referenceTolerance(opt.hartree_fock));

    return tolerance;
}

/// Formats the " STATE s" label of multi-state methods into buf, returning an empty label for single-state methods.
fn stateLabel(opt: anytype, s: u32, buf: []u8) ![]const u8 {
    if (comptime !electronic_structure.isMultiState(@TypeOf(opt))) return "";

    return try std.fmt.bufPrint(buf, " STATE {d}", .{s});
}

/// Logs and returns the error raised when a requested electronic state is missing from a displaced calculation.
fn stateUnavailable() error{InvalidInput} {
    std.log.err("STATE REQUESTED FOR NUMERICAL DERIVATIVE IS NOT AVAILABLE IN THE ELECTRONIC STRUCTURE CALCULATION", .{});

    return error.InvalidInput;
}

/// Lowers the energy, density, orbital gradient, and CPHF thresholds of the method and its Hartree-Fock reference to at most delta.
fn tightenThresholds(opt: anytype, delta: f64) void {
    const O = @TypeOf(opt.*);

    if (@typeInfo(O) == .@"union") switch (opt.*) {
        inline else => |*m| return tightenThresholds(m, delta),
    };

    inline for (.{ "threshold", "orbital_threshold" }) |field| if (comptime @hasField(O, field)) {
        @field(opt, field) = @min(@field(opt, field), delta);
    };

    if (comptime @hasField(O, "davidson")) if (opt.davidson) |*d| tightenThresholds(d, delta);
    if (comptime @hasField(O, "response")) if (opt.response) |*r| tightenThresholds(r, delta);

    if (comptime @hasField(O, "hartree_fock")) tightenThresholds(&opt.hartree_fock, delta);
}
