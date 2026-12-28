//! Generates and compares electronic Slater determinants for complete active space and truncated CI expansions.

const std = @import("std");

const Allocator = std.mem.Allocator;

const Matrix = @import("tensor.zig").Matrix;

const alignColumnSign = @import("linear_algebra.zig").alignColumnSign;
const spinSquaredFromDensity = @import("spin_analysis.zig").spinSquaredFromDensity;
const mo2msCoef = @import("integral_transform.zig").mo2msCoef;
const printf = @import("read_write.zig").printf;

/// Smallest weight |C|^2 of a determinant printed among the leading contributions of a CI state.
const LEADING_WEIGHT_MIN = 0.01;

/// Options configuring leading determinant printing and active space partitioning.
pub const PrintOptions = struct {
    nstates: usize,
    ncore: usize,
    norbs: usize,
    gen: bool = false,
};

/// Holds determinant index, expansion coefficient, and contribution weight for printing.
const DetContrib = struct { d_idx: usize, coeff: f64, weight: f64 };

/// Aligns orbital column signs (spin-orbital columns when gen) and CI state signs with a reference to preserve wavefunction continuity.
pub fn alignPhases(comptime T: type, C_mo: *Matrix(T), C_ci: *Matrix(T), mo_prev: ?Matrix(T), ci_prev: ?Matrix(T), dets: []const []const usize, gen: bool, flipped: ?[]bool) void {
    if (mo_prev) |prev| for (0..C_mo.ncol()) |p| {
        if (!alignColumnSign(T, C_mo, prev, p)) continue;

        for (dets, 0..) |det, d| {
            const indexOf = std.mem.indexOfScalar;

            var flip_det = (indexOf(usize, det, 2 * p) != null) != (indexOf(usize, det, 2 * p + 1) != null);

            if (gen) {
                flip_det = indexOf(usize, det, p) != null;
            }

            if (flip_det) for (0..C_ci.ncol()) |k| {
                C_ci.ptr(d, k).* = -C_ci.at(d, k);
            };
        }
    };

    if (ci_prev) |prev| for (0..C_ci.ncol()) |k| {
        if (!alignColumnSign(T, C_ci, prev, k)) continue;

        if (flipped) |f| if (k < f.len) {
            f[k] = true;
        };
    };
}

/// Evaluates the total spin squared expectation value <S^2> of a Slater determinant with orthonormal spatial orbitals.
pub fn determinantSpinSquared(det: []const usize) f64 {
    var n_a: usize = 0;
    var n_b: usize = 0;

    var n_pair: usize = 0;

    for (det) |k| {
        if (k % 2 == 0) {
            n_a += 1;

            if (std.mem.indexOfScalar(usize, det, k + 1) != null) {
                n_pair += 1;
            }
        }

        if (k % 2 == 1) {
            n_b += 1;
        }
    }

    const n_a_f = @as(f64, @floatFromInt(n_a));
    const n_b_f = @as(f64, @floatFromInt(n_b));

    const n_p_f = @as(f64, @floatFromInt(n_pair));

    const ms = 0.5 * (n_a_f - n_b_f);

    return ms * (ms + 1.0) + (n_b_f - n_p_f);
}

/// Evaluates the total spin squared expectation value <S^2> of a single Slater determinant from its density matrix.
pub fn determinantSpinSquaredFromOrbitals(comptime T: type, det: []const usize, C_ms: Matrix(T), S_ao: Matrix(T), gpa: Allocator) !T {
    const nsp = C_ms.shape[0];

    var P = try Matrix(T).initZero(nsp, nsp, gpa);
    defer P.deinit(gpa);

    for (det) |k| for (0..nsp) |mu| {
        const c_mu = C_ms.at(mu, k);

        if (c_mu == 0) continue;

        for (0..nsp) |nu| {
            P.ptr(mu, nu).* += c_mu * C_ms.at(nu, k);
        }
    };

    return try spinSquaredFromDensity(T, P, S_ao, gpa);
}

/// Evaluates the total spin squared expectation value <S^2> of a CI electronic state from determinant coefficients.
pub fn stateSpinSquared(comptime T: type, C_ci: Matrix(T), state: usize, dets: []const []const usize) f64 {
    var s2: f64 = 0;

    for (0..dets.len) |i| {
        const c_i = @as(f64, @floatCast(C_ci.at(i, state)));

        if (@abs(c_i) < 1e-15) continue;

        s2 += c_i * c_i * determinantSpinSquared(dets[i]);

        for (i + 1..dets.len) |j| {
            const c_j = @as(f64, @floatCast(C_ci.at(j, state)));

            if (@abs(c_j) < 1e-15) continue;

            if (spinFlipPhase(dets[i], dets[j])) |phase| s2 += 2.0 * c_i * c_j * phase;
        }
    }

    return s2;
}

/// Compares two Slater determinants and extracts orbital differences when excitation degree is at most two.
pub fn findDeterminantDifferences(A: []const usize, B: []const usize) ?struct { a: [2]usize, b: [2]usize, len: usize } {
    var diff_A: [2]usize = undefined;
    var diff_B: [2]usize = undefined;

    var diff_a_len: usize = 0;
    var diff_b_len: usize = 0;

    var idx_a: usize = 0;
    var idx_b: usize = 0;

    while (idx_a < A.len and idx_b < B.len) {
        switch (std.math.order(A[idx_a], B[idx_b])) {
            .lt => {
                if (diff_a_len == 2) return null;

                diff_A[diff_a_len] = A[idx_a];

                diff_a_len, idx_a = .{ diff_a_len + 1, idx_a + 1 };
            },
            .gt => {
                if (diff_b_len == 2) return null;

                diff_B[diff_b_len] = B[idx_b];

                diff_b_len, idx_b = .{ diff_b_len + 1, idx_b + 1 };
            },
            .eq => {
                idx_a += 1;
                idx_b += 1;
            },
        }
    }

    while (idx_a < A.len) : (idx_a += 1) {
        if (diff_a_len == 2) return null;

        diff_A[diff_a_len] = A[idx_a];

        diff_a_len += 1;
    }

    while (idx_b < B.len) : (idx_b += 1) {
        if (diff_b_len == 2) return null;

        diff_B[diff_b_len] = B[idx_b];

        diff_b_len += 1;
    }

    if (diff_a_len != diff_b_len) return null;

    return .{ .a = diff_A, .b = diff_B, .len = diff_a_len };
}

/// Returns the S-_S+ coupling phase between determinants related by swapping the spins of two singly occupied orbitals.
pub fn spinFlipPhase(A: []const usize, B: []const usize) ?f64 {
    const diff = findDeterminantDifferences(A, B) orelse return null;

    if (diff.len != 2) return null;

    const same_spatial = diff.a[0] / 2 == diff.b[0] / 2 and diff.a[1] / 2 == diff.b[1] / 2;

    if (!same_spatial or diff.a[0] % 2 == diff.a[1] % 2 or diff.b[0] % 2 == diff.a[0] % 2) return null;

    return @floatFromInt(signOfExcitations(A, diff.a[0..2]) * signOfExcitations(B, diff.b[0..2]));
}

/// Frees every determinant occupation list and the list holding them.
pub fn freeDeterminants(dets: *std.ArrayList([]const usize), gpa: Allocator) void {
    for (dets.items) |det| gpa.free(det);

    dets.deinit(gpa);
}

/// Generates complete active space determinants preserving closed-shell core occupations.
pub fn generateCasDets(ncore: usize, nact: usize, nact_el: usize, mult: u32, gpa: Allocator) !std.ArrayList([]const usize) {
    var dets = std.ArrayList([]const usize).empty;

    errdefer freeDeterminants(&dets, gpa);

    if (mult == 0 or (nact_el + mult - 1) % 2 != 0) return error.InvalidInput;

    const n_alpha = (nact_el + mult - 1) / 2;

    if (n_alpha > nact_el) {
        std.log.err("MULTIPLICITY {d} IS NOT REACHABLE WITH {d} ACTIVE ELECTRONS", .{ mult, nact_el });

        return error.InvalidInput;
    }

    const n_beta = nact_el - n_alpha;

    if (n_alpha > nact or n_beta > nact) return error.InvalidInput;

    var alpha_combs = try generateCombinations(nact, n_alpha, 0, gpa);

    defer freeDeterminants(&alpha_combs, gpa);

    var beta_combs = try generateCombinations(nact, n_beta, 0, gpa);

    defer freeDeterminants(&beta_combs, gpa);

    const nel = 2 * ncore + nact_el;

    for (alpha_combs.items) |ac| for (beta_combs.items) |bc| {
        const det = try gpa.alloc(usize, nel);
        errdefer gpa.free(det);

        for (0..2 * ncore) |k| {
            det[k] = k;
        }

        for (ac, 0..) |a, k| {
            det[2 * ncore + k] = 2 * (ncore + a);
        }

        for (bc, 0..) |b, k| {
            det[2 * ncore + n_alpha + k] = 2 * (ncore + b) + 1;
        }

        std.mem.sort(usize, det, {}, std.sort.asc(usize));

        try dets.append(gpa, det);
    };

    return dets;
}

/// Generates all k-combinations from a set of size n, representing orbital indices.
pub fn generateCombinations(n: usize, k: usize, offset: usize, gpa: Allocator) !std.ArrayList([]const usize) {
    var results: std.ArrayList([]const usize) = .empty;

    errdefer freeDeterminants(&results, gpa);

    if (k > n) return results;

    const current = try gpa.alloc(usize, k);
    defer gpa.free(current);

    for (current, offset..) |*c, i| c.* = i;

    while (true) {
        try results.ensureUnusedCapacity(gpa, 1);

        results.appendAssumeCapacity(try gpa.dupe(usize, current));

        if (!nextCombination(current, n + offset)) return results;
    }
}

/// Removes the determinants whose spin projection differs from M_S = (multiplicity - 1) / 2, counting even spin orbitals as alpha.
pub fn keepSpinProjection(dets: *std.ArrayList([]const usize), multiplicity: u32, gpa: Allocator) void {
    var kept: usize = 0;

    for (dets.items) |det| {
        var n_alpha: usize = 0;

        for (det) |k| n_alpha += @intFromBool(k % 2 == 0);

        if (2 * n_alpha == det.len + multiplicity - 1) {
            dets.items[kept] = det;

            kept += 1;
        }

        if (2 * n_alpha != det.len + multiplicity - 1) {
            gpa.free(det);
        }
    }

    dets.shrinkRetainingCapacity(kept);
}

/// Generates excited Slater determinants up to specified excitation levels from a Hartree-Fock reference.
pub fn generateDets(nel: usize, nsp: usize, excitations: []const u32, gpa: Allocator) !std.ArrayList([]const usize) {
    var dets = std.ArrayList([]const usize).empty;

    errdefer freeDeterminants(&dets, gpa);

    {
        const ref_det = try gpa.alloc(usize, nel);
        errdefer gpa.free(ref_det);

        for (0..nel) |i| {
            ref_det[i] = i;
        }

        try dets.append(gpa, ref_det);
    }

    for (0..excitations.len) |i| {
        const k = excitations[i];

        if (k == 0 or k > nel or nel + k > nsp) continue;

        var occ_combs = try generateCombinations(nel, k, 0, gpa);

        defer freeDeterminants(&occ_combs, gpa);

        var vir_combs = try generateCombinations(nsp - nel, k, nel, gpa);

        defer freeDeterminants(&vir_combs, gpa);

        for (0..occ_combs.items.len) |j| for (0..vir_combs.items.len) |l| {
            var list = try std.ArrayList(usize).initCapacity(gpa, nel);
            errdefer list.deinit(gpa);

            for (0..nel) |p| if (std.mem.indexOfScalar(usize, occ_combs.items[j], p) == null) {
                list.appendAssumeCapacity(p);
            };

            list.appendSliceAssumeCapacity(vir_combs.items[l]);

            std.mem.sort(usize, list.items, {}, std.sort.asc(usize));

            const det = try list.toOwnedSlice(gpa);
            errdefer gpa.free(det);

            try dets.append(gpa, det);
        };
    }

    return dets;
}

/// Prints leading electronic determinants, configuration interaction coefficients, and weights for each state.
pub fn printDeterminants(comptime T: type, io: std.Io, C_ci: Matrix(T), C_mo: Matrix(T), S_ao: Matrix(T), dets: []const []const usize, opt: PrintOptions, gpa: Allocator) !void {
    const nstates, const ncore, const norbs, const gen = .{ opt.nstates, opt.ncore, opt.norbs, opt.gen };

    const nsp = if (gen) C_mo.shape[0] else 2 * C_mo.shape[0];

    var C_ms = if (gen) C_mo else try Matrix(T).initZero(nsp, nsp, gpa);
    defer if (!gen) C_ms.deinit(gpa);

    if (!gen) {
        mo2msCoef(T, &C_ms, C_mo);
    }

    for (0..nstates) |s| {
        var list = std.ArrayList(DetContrib).empty;
        defer list.deinit(gpa);

        var max_w: f64 = 0;
        var max_c: f64 = 0;

        var max_i: usize = 0;

        for (0..C_ci.nrow()) |d| {
            const c_val: f64 = @floatCast(C_ci.at(d, s));

            const weight: f64 = c_val * c_val;

            if (weight > max_w) {
                max_w, max_c, max_i = .{ weight, c_val, d };
            }

            if (weight >= LEADING_WEIGHT_MIN) {
                try list.append(gpa, .{ .d_idx = d, .coeff = c_val, .weight = weight });
            }
        }

        if (list.items.len == 0 and C_ci.nrow() > 0) {
            try list.append(gpa, .{ .d_idx = max_i, .coeff = max_c, .weight = max_w });
        }

        std.mem.sort(DetContrib, list.items, {}, struct {
            fn desc(_: void, a: DetContrib, b: DetContrib) bool {
                return a.weight > b.weight;
            }
        }.desc);

        const occ_width = @max(10, norbs + 2);

        if (nstates == 1) {
            try printf(io, "\nLEADING DETERMINANT CONTRIBUTIONS (|C|^2 >= {d:.4})\n", .{LEADING_WEIGHT_MIN});
        }

        if (nstates > 1) {
            try printf(io, "\nSTATE {d:2} LEADING DETERMINANT CONTRIBUTIONS (|C|^2 >= {d:.4})\n", .{ s, LEADING_WEIGHT_MIN });
        }

        const hdr_fmt = "{[0]s:6} {[1]s:[2]} {[3]s:14} {[4]s:14} {[5]s:8}\n";

        try printf(io, hdr_fmt, .{ "DET", "OCCUPATION", occ_width, "COEF", "WEIGHT (|C|^2)", "<S^2>" });

        for (list.items) |item| {
            const desc = try formatDeterminant(dets[item.d_idx], ncore, norbs, gen, gpa);
            defer gpa.free(desc);

            const wght = item.weight * 100.0;

            const s_val = try determinantSpinSquaredFromOrbitals(T, dets[item.d_idx], C_ms, S_ao, gpa);

            const row_fmt = "{[0]d:6} {[1]s:[2]} {[3]d:14.6} {[4]d:12.2} % {[5]d:8.2}\n";

            try printf(io, row_fmt, .{ item.d_idx + 1, desc, occ_width, item.coeff, wght, s_val });
        }
    }
}

/// Computes the permutation sign (+1 or -1) associated with mapping two determinants via orbital excitations.
pub fn signOfExcitations(S: []const usize, U: []const usize) i2 {
    var exp: usize = 0;

    for (0..U.len) |j| {
        exp += std.mem.indexOfScalar(usize, S, U[j]).? - j;
    }

    return if (exp % 2 == 0) 1 else -1;
}

/// Advances the ascending index combination idx to the next one with entries below hi, returning false after the last one.
pub fn nextCombination(idx: []usize, hi: usize) bool {
    var i = idx.len;

    while (i > 0) {
        i -= 1;

        if (idx[i] + idx.len - i < hi) {
            idx[i] += 1;

            for (i + 1..idx.len) |k| idx[k] = idx[k - 1] + 1;

            return true;
        }
    }

    return false;
}

/// Formats a Slater determinant into an allocated occupation string representation over specified molecular orbitals.
fn formatDeterminant(det: []const usize, ncore: usize, norbs: usize, gen: bool, gpa: Allocator) ![]u8 {
    const len = norbs + 2;

    var buf = try gpa.alloc(u8, len);
    errdefer gpa.free(buf);

    var pos: usize = 0;

    buf[pos] = '|';

    pos += 1;

    for (0..norbs) |u| {
        const p = ncore + u;

        if (gen) {
            const has_p = std.mem.indexOfScalar(usize, det, p) != null;

            buf[pos] = if (has_p) '1' else '0';
        }

        if (!gen) {
            const has_a = std.mem.indexOfScalar(usize, det, 2 * p + 0) != null;
            const has_b = std.mem.indexOfScalar(usize, det, 2 * p + 1) != null;

            buf[pos] = if (has_a and has_b) '2' else if (has_a) 'a' else if (has_b) 'b' else '0';
        }

        pos += 1;
    }

    buf[pos] = '>';

    return buf;
}
