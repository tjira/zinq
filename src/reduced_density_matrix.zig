//! Constructs active-space and spin-orbital one- and two-particle reduced density matrices from configuration coefficients.

const std = @import("std");

const Allocator = std.mem.Allocator;

const Matrix = @import("tensor.zig").Matrix;
const Tensor = @import("tensor.zig").Tensor;

const findDeterminantDifferences = @import("determinant.zig").findDeterminantDifferences;
const signOfExcitations = @import("determinant.zig").signOfExcitations;

/// Builds symmetrized active transition 1- and 2-RDMs (<I|E|J> + <J|E|I>) / 2 of CAS-CI states I and J, giving state RDMs for I = J.
pub fn buildActRdm(comptime T: type, dets: anytype, C_ci: Matrix(T), states: [2]usize, ncore: usize, nact: usize, gpa: Allocator) !struct { Matrix(T), Tensor(T, 4) } {
    return accumulateActRdm(T, dets, C_ci, states, null, ncore, nact, gpa);
}

/// Assembles state-averaged 1- and 2-particle reduced density matrices across active configurations.
pub fn buildStateAveragedActRdm(comptime T: type, dets: anytype, C_ci: Matrix(T), w: []const T, ncore: usize, nact: usize, gpa: Allocator) !struct { Matrix(T), Tensor(T, 4) } {
    return accumulateActRdm(T, dets, C_ci, .{ 0, 0 }, w, ncore, nact, gpa);
}

/// Builds symmetrized spin-orbital RDMs gamma + gamma^T and Gamma_pqrs + Gamma_qpsr + Gamma_rqps + Gamma_qrsp of CI state s.
pub fn buildSpinOrbitalRdm(comptime T: type, dets: anytype, C_ci: Matrix(T), s: usize, nsp: usize, gpa: Allocator) !struct { Matrix(T), Tensor(T, 4) } {
    var gamma = try Matrix(T).initZero(nsp, nsp, gpa);
    errdefer gamma.deinit(gpa);

    var Gamma = try Tensor(T, 4).initZero(.{ nsp, nsp, nsp, nsp }, gpa);
    errdefer Gamma.deinit(gpa);

    for (0..dets.len) |m| for (m..dets.len) |n| {
        const w = @as(T, if (m == n) 1 else 2) * C_ci.at(m, s) * C_ci.at(n, s);

        if (@abs(w) < 1e-15) continue;

        const diff = findDeterminantDifferences(dets[m], dets[n]) orelse continue;

        const sA = signOfExcitations(dets[m], diff.a[0..diff.len]);
        const sB = signOfExcitations(dets[n], diff.b[0..diff.len]);

        const wp = w * @as(T, @floatFromInt(sA * sB));

        switch (diff.len) {
            0 => accumulateSpinRdmDiagonal(T, &gamma, &Gamma, dets[m], w),
            1 => accumulateSpinRdmSingle(T, &gamma, &Gamma, dets[m], diff.a[0], diff.b[0], wp),
            2 => {
                addFoldedElement(T, &Gamma, .{ diff.a[0], diff.a[1], diff.b[0], diff.b[1] }, 0 + wp);
                addFoldedElement(T, &Gamma, .{ diff.a[0], diff.a[1], diff.b[1], diff.b[0] }, 0 - wp);
            },
            else => {},
        }
    };

    return .{ gamma, Gamma };
}

/// Accumulates active 1- and 2-RDMs over determinant pairs weighted by the symmetrized or state-averaged CI coefficient products.
fn accumulateActRdm(comptime T: type, dets: anytype, C_ci: Matrix(T), states: [2]usize, w: ?[]const T, ncore: usize, nact: usize, gpa: Allocator) !struct { Matrix(T), Tensor(T, 4) } {
    var D_act = try Matrix(T).initZero(nact, nact, gpa);
    errdefer D_act.deinit(gpa);

    var d_act = try Tensor(T, 4).initZero(.{ nact, nact, nact, nact }, gpa);
    errdefer d_act.deinit(gpa);

    for (0..dets.len) |i| for (0..dets.len) |j| {
        const c_prod = coefficientProduct(T, C_ci, i, j, states, w);

        if (@abs(c_prod) < 1e-15) continue;

        const diff = findDeterminantDifferences(dets[i], dets[j]) orelse continue;

        const sA = signOfExcitations(dets[i], diff.a[0..diff.len]);
        const sB = signOfExcitations(dets[j], diff.b[0..diff.len]);

        const phase: T = if (diff.len > 0) @as(T, @floatFromInt(sA * sB)) else 1;

        switch (diff.len) {
            0 => accumulateRdmDiagonal(T, &D_act, &d_act, dets[i], c_prod, ncore, nact),
            1 => accumulateRdmSingle(T, &D_act, &d_act, dets[i], diff.a[0], diff.b[0], phase, c_prod, ncore, nact),
            2 => accumulateRdmDouble(T, &d_act, diff.a, diff.b, phase, c_prod, ncore, nact),
            else => {},
        }
    };

    return .{ D_act, d_act };
}

/// Accumulates diagonal 1-RDM and 2-RDM contributions between identical configurations.
fn accumulateRdmDiagonal(comptime T: type, D_act: *Matrix(T), d_act: *Tensor(T, 4), det: []const usize, c_prod: T, ncore: usize, nact: usize) void {
    for (0..nact) |u| {
        const pa = 2 * (ncore + u) + 0;
        const pb = 2 * (ncore + u) + 1;

        const occ_a = std.mem.indexOfScalar(usize, det, pa) != null;
        const occ_b = std.mem.indexOfScalar(usize, det, pb) != null;

        if (occ_a) D_act.ptr(u, u).* += c_prod;
        if (occ_b) D_act.ptr(u, u).* += c_prod;

        if (occ_a and occ_b) d_act.ptr(.{ u, u, u, u }).* += 2 * c_prod;

        for (0..nact) |w| if (u != w) {
            const qa = 2 * (ncore + w) + 0;
            const qb = 2 * (ncore + w) + 1;

            const w_a = std.mem.indexOfScalar(usize, det, qa) != null;
            const w_b = std.mem.indexOfScalar(usize, det, qb) != null;

            const nu: T = (if (occ_a) @as(T, 1) else @as(T, 0)) + (if (occ_b) @as(T, 1) else @as(T, 0));

            const nw: T = (if (w_a) @as(T, 1) else @as(T, 0)) + (if (w_b) @as(T, 1) else @as(T, 0));

            d_act.ptr(.{ u, u, w, w }).* += nu * nw * c_prod;

            var exch: T = 0;

            if (occ_a and w_a) exch += 1;
            if (occ_b and w_b) exch += 1;

            d_act.ptr(.{ u, w, w, u }).* -= exch * c_prod;
        };
    }
}

/// Accumulates 2-RDM contributions between configurations differing by two spin-orbitals.
fn accumulateRdmDouble(comptime T: type, d_act: *Tensor(T, 4), diff_a: [2]usize, diff_b: [2]usize, phase: T, c_prod: T, ncore: usize, nact: usize) void {
    const p, const q = .{ diff_a[0], diff_a[1] };
    const r, const s = .{ diff_b[0], diff_b[1] };

    if (p >= 2 * ncore and q >= 2 * ncore and r >= 2 * ncore and s >= 2 * ncore) {
        const u = (p / 2) - ncore;
        const v = (q / 2) - ncore;
        const w = (r / 2) - ncore;
        const x = (s / 2) - ncore;

        if (u < nact and v < nact and w < nact and x < nact) {
            if ((p % 2 == r % 2) and (q % 2 == s % 2)) {
                d_act.ptr(.{ u, w, v, x }).* += c_prod * phase;
                d_act.ptr(.{ v, x, u, w }).* += c_prod * phase;
            }

            if ((p % 2 == s % 2) and (q % 2 == r % 2)) {
                d_act.ptr(.{ u, x, v, w }).* -= c_prod * phase;
                d_act.ptr(.{ v, w, u, x }).* -= c_prod * phase;
            }
        }
    }
}

/// Accumulates 1-RDM and 2-RDM contributions between configurations differing by one spin-orbital.
fn accumulateRdmSingle(comptime T: type, D_act: *Matrix(T), d_act: *Tensor(T, 4), det: []const usize, p: usize, q: usize, phase: T, c_prod: T, ncore: usize, nact: usize) void {
    if (p >= 2 * ncore and q >= 2 * ncore) {
        const u = (p / 2) - ncore;
        const v = (q / 2) - ncore;

        if (u < nact and v < nact and (p % 2 == q % 2)) {
            D_act.ptr(u, v).* += c_prod * phase;

            for (0..nact) |w| {
                const ka = 2 * (ncore + w) + 0;
                const kb = 2 * (ncore + w) + 1;

                const w_a = std.mem.indexOfScalar(usize, det, ka) != null;
                const w_b = std.mem.indexOfScalar(usize, det, kb) != null;

                const occ_ka = w_a and ka != p and ka != q;
                const occ_kb = w_b and kb != p and kb != q;

                const nw: T = (if (occ_ka) @as(T, 1) else @as(T, 0)) + (if (occ_kb) @as(T, 1) else @as(T, 0));

                d_act.ptr(.{ u, v, w, w }).* += nw * c_prod * phase;
                d_act.ptr(.{ w, w, u, v }).* += nw * c_prod * phase;

                var exch: T = 0;

                if ((p % 2 == 0) and occ_ka) exch += 1;
                if ((p % 2 == 1) and occ_kb) exch += 1;

                d_act.ptr(.{ u, w, w, v }).* -= exch * c_prod * phase;
                d_act.ptr(.{ w, v, u, w }).* -= exch * c_prod * phase;
            }
        }
    }
}

/// Adds weight w to the symmetrized density elements read by the diagonal Slater-Condon rule of det.
fn accumulateSpinRdmDiagonal(comptime T: type, gamma: *Matrix(T), Gamma: *Tensor(T, 4), det: []const usize, w: T) void {
    for (det, 0..) |p, i| {
        gamma.ptr(p, p).* += 2 * w;

        for (det[i + 1 ..]) |q| {
            addFoldedElement(T, Gamma, .{ p, q, p, q }, 0 + w);
            addFoldedElement(T, Gamma, .{ p, q, q, p }, 0 - w);
        }
    }
}

/// Adds weight w to the symmetrized density elements read by the single-excitation Slater-Condon rule p <- q over the orbitals of det.
fn accumulateSpinRdmSingle(comptime T: type, gamma: *Matrix(T), Gamma: *Tensor(T, 4), det: []const usize, p: usize, q: usize, w: T) void {
    gamma.ptr(p, q).* += w;
    gamma.ptr(q, p).* += w;

    for (det) |k| if (k != p) {
        addFoldedElement(T, Gamma, .{ p, k, q, k }, 0 + w);
        addFoldedElement(T, Gamma, .{ p, k, k, q }, 0 - w);
    };
}

/// Adds w at (a,b,c,d), (b,a,d,c), (c,b,a,d), and (d,a,b,c), folding the 2-RDM by the permutational symmetry of real <pq|rs>.
fn addFoldedElement(comptime T: type, Gamma: *Tensor(T, 4), idx: [4]usize, w: T) void {
    const a, const b, const c, const d = idx;

    Gamma.ptr(.{ a, b, c, d }).* += w;
    Gamma.ptr(.{ b, a, d, c }).* += w;
    Gamma.ptr(.{ c, b, a, d }).* += w;
    Gamma.ptr(.{ d, a, b, c }).* += w;
}

/// Returns the symmetrized product (c_iI c_jJ + c_iJ c_jI) / 2 of two states or, with weights, the state average sum_I w_I c_iI c_jI.
fn coefficientProduct(comptime T: type, C_ci: Matrix(T), i: usize, j: usize, states: [2]usize, w: ?[]const T) T {
    const I, const J = states;

    const weights = w orelse return 0.5 * (C_ci.at(i, I) * C_ci.at(j, J) + C_ci.at(i, J) * C_ci.at(j, I));

    var sum: T = 0;

    for (weights, 0..) |w_K, K| sum += w_K * C_ci.at(i, K) * C_ci.at(j, K);

    return sum;
}
