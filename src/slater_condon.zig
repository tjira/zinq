//! Evaluates Hamiltonian matrix elements between Slater determinants using the Slater-Condon rules.

const std = @import("std");

const Allocator = std.mem.Allocator;

const Matrix = @import("tensor.zig").Matrix;
const ScalarDual = @import("dual.zig").ScalarDual;
const Tensor = @import("tensor.zig").Tensor;
const Value = @import("value.zig").Value;

const determinantSpinSquared = @import("determinant.zig").determinantSpinSquared;
const dotSlice = @import("linear_algebra.zig").dotSlice;
const findDeterminantDifferences = @import("determinant.zig").findDeterminantDifferences;
const isDualMatrix = @import("value.zig").isDualMatrix;
const primType = @import("value.zig").primType;
const signOfExcitations = @import("determinant.zig").signOfExcitations;
const spinFlipPhase = @import("determinant.zig").spinFlipPhase;

/// Occupation bitstrings of a determinant list that screen out pairs differing by more than two spin orbitals, which never couple.
pub const DeterminantSpace = struct {
    dets: []const []const usize,

    bits: []u64,

    nword: usize,

    /// Packs the sorted spin-orbital occupations of every determinant into 64-bit words.
    pub fn init(dets: []const []const usize, gpa: Allocator) !DeterminantSpace {
        var nsp: usize = 1;

        for (dets) |det| if (det.len > 0) {
            nsp = @max(nsp, det[det.len - 1] + 1);
        };

        const nword = (nsp + 63) / 64;

        const bits = try gpa.alloc(u64, dets.len * nword);

        @memset(bits, 0);

        for (dets, 0..) |det, i| for (det) |p| {
            bits[i * nword + p / 64] |= @as(u64, 1) << @intCast(p % 64);
        };

        return .{ .dets = dets, .bits = bits, .nword = nword };
    }

    /// Frees the occupation bitstrings.
    pub fn deinit(self: *DeterminantSpace, gpa: Allocator) void {
        gpa.free(self.bits);
    }

    /// Returns true if determinants i and j differ by at most two spin orbitals, the only pairs a two-body Hamiltonian couples.
    pub fn connected(self: DeterminantSpace, i: usize, j: usize) bool {
        const a, const b = .{ self.bits[i * self.nword ..][0..self.nword], self.bits[j * self.nword ..][0..self.nword] };

        var ndiff: usize = @popCount(a[0] ^ b[0]);

        if (ndiff > 4) return false;

        for (a[1..], b[1..]) |a_w, b_w| ndiff += @popCount(a_w ^ b_w);

        return ndiff <= 4;
    }

    /// Returns the holes, particles, and phase of the excitation from determinant i to j, or null if they differ by more than two.
    pub fn excitation(self: DeterminantSpace, i: usize, j: usize) ?Excitation {
        if (!self.connected(i, j)) return null;

        var exc: Excitation = .{};

        var parity, var npart = .{ @as(usize, 0), @as(usize, 0) };

        for (0..self.nword) |w| {
            const a, const b = .{ self.bits[i * self.nword + w], self.bits[j * self.nword + w] };

            var holes, var parts = .{ a & ~b, b & ~a };

            while (holes != 0) : (holes &= holes - 1) {
                exc.holes[exc.degree] = 64 * w + @ctz(holes);

                parity, exc.degree = .{ parity + self.rank(i, exc.holes[exc.degree]) - exc.degree, exc.degree + 1 };
            }

            while (parts != 0) : (parts &= parts - 1) {
                exc.parts[npart] = 64 * w + @ctz(parts);

                parity, npart = .{ parity + self.rank(j, exc.parts[npart]) - npart, npart + 1 };
            }
        }

        exc.phase = if (parity % 2 == 0) 1 else -1;

        return exc;
    }

    /// Counts the spin orbitals below p occupied in determinant i, the number of fermionic transpositions that move p to the front.
    fn rank(self: DeterminantSpace, i: usize, p: usize) usize {
        const words = self.bits[i * self.nword ..][0..self.nword];

        var count: usize = @popCount(words[p / 64] & ((@as(u64, 1) << @intCast(p % 64)) - 1));

        for (words[0 .. p / 64]) |word| count += @popCount(word);

        return count;
    }
};

/// Spin orbitals vacated in the bra determinant, filled in the ket determinant, their count, and the fermionic phase of the excitation.
pub const Excitation = struct {
    holes: [2]usize = .{ 0, 0 },
    parts: [2]usize = .{ 0, 0 },
    degree: usize = 0,
    phase: f64 = 1,
};

/// Penalty lambda (S^2 - S^2_target) added to the Hamiltonian that raises states of the wrong spin above the target spin states.
pub const SpinPenalty = struct {
    lambda: f64,
    s2: f64,
};

/// Slater-Condon couplings of the sigma build from antisymmetrized integrals tabulated as F[p][q][k] = <pk||qk> and D[p<q][r<s] = <pq||rs>.
pub fn SigmaKernel(comptime Out: type, comptime H: type, comptime G: type) type {
    return struct {
        h_ms: H,

        F: []Out,
        D: []Out,
        n: usize,

        penalty: ?SpinPenalty,

        /// Tabulates the antisymmetrized integrals of single excitations by occupied orbital and of double excitations by ordered pairs.
        pub fn init(h_ms: H, g_ms: G, penalty: ?SpinPenalty, gpa: Allocator) !@This() {
            const n = h_ms.nrow();

            const npair = n * (n - 1) / 2;

            const F = try gpa.alloc(Out, n * n * n + npair * npair);

            for (0..n) |p| for (0..n) |q| for (0..n) |k| {
                F[(p * n + q) * n + k] = antisymmetrized(g_ms, .{ p, k, q, k });
            };

            const D = F[n * n * n ..];

            for (1..n) |q| for (0..q) |p| for (1..n) |s| for (0..s) |r| {
                D[pairIndex(p, q) * npair + pairIndex(r, s)] = antisymmetrized(g_ms, .{ p, q, r, s });
            };

            return .{ .h_ms = h_ms, .F = F[0 .. n * n * n], .D = D, .n = n, .penalty = penalty };
        }

        /// Frees the tabulated integrals.
        pub fn deinit(self: *@This(), gpa: Allocator) void {
            gpa.free(self.F.ptr[0 .. self.F.len + self.D.len]);
        }

        /// Returns the Hamiltonian coupling of bra determinant A with the excitation exc, plus the S^2 penalty, diagonal or spin flip, if any.
        pub fn coupling(self: @This(), A: []const usize, exc: Excitation) Value(Out) {
            const H_ij = switch (exc.degree) {
                0 => self.diagonalElement(A),
                1 => self.singleElement(A, exc),
                else => self.doubleElement(exc),
            };

            const pen = self.penalty orelse return H_ij;

            const shift = if (exc.degree == 0) determinantSpinSquared(A) - pen.s2 else spinFlipSign(exc) orelse 0;

            return H_ij.add(Value(Out).fromFloat(@floatCast(pen.lambda * shift)));
        }

        /// Evaluates sum_k h_kk + sum_(k<l) <kl||kl> over the occupied spin orbitals of A.
        fn diagonalElement(self: @This(), A: []const usize) Value(Out) {
            var sum = Value(Out).fromFloat(0);

            for (A, 0..) |k, a| {
                sum = sum.add(Value(Out).init(self.h_ms.at(k, k)));

                for (A[a + 1 ..]) |l| sum = sum.add(Value(Out).init(self.F[(k * self.n + k) * self.n + l]));
            }

            return sum;
        }

        /// Evaluates <pq||rs> times the phase of a double excitation pq -> rs.
        fn doubleElement(self: @This(), exc: Excitation) Value(Out) {
            const pq, const rs = .{ pairIndex(exc.holes[0], exc.holes[1]), pairIndex(exc.parts[0], exc.parts[1]) };

            return Value(Out).init(self.D[pq * (self.n * (self.n - 1) / 2) + rs]).muls(@floatCast(exc.phase));
        }

        /// Evaluates h_pq + sum_(k != p) <pk||qk> over the occupied spin orbitals of A times the phase of a single excitation p -> q.
        fn singleElement(self: @This(), A: []const usize, exc: Excitation) Value(Out) {
            const p, const q = .{ exc.holes[0], exc.parts[0] };

            var sum = Value(Out).init(self.h_ms.at(p, q));

            for (A) |k| if (k != p) {
                sum = sum.add(Value(Out).init(self.F[(p * self.n + q) * self.n + k]));
            };

            return sum.muls(@floatCast(exc.phase));
        }
    };
}

/// Adds an S^2 penalty operator to the CI Hamiltonian to shift non-target spin states to higher energies.
pub fn applySpinPenalty(comptime T: type, H: *Matrix(T), dets: []const []const usize, lambda: f64, s2_target: f64) void {
    const val_lambda = Value(T).fromFloat(lambda);

    for (0..dets.len) |i| {
        const shift_diag = val_lambda.mul(Value(T).fromFloat(determinantSpinSquared(dets[i]) - s2_target));

        H.ptr(i, i).* = Value(T).init(H.at(i, i)).add(shift_diag).val;

        for (i + 1..dets.len) |j| if (spinFlipPhase(dets[i], dets[j])) |phase| {
            const shift_off = val_lambda.mul(Value(T).fromFloat(phase));

            H.ptr(i, j).* = Value(T).init(H.at(i, j)).add(shift_off).val;
            H.ptr(j, i).* = Value(T).init(H.at(j, i)).add(shift_off).val;
        };
    }
}

/// Assembles the electronic Hamiltonian matrix across Slater determinants via the Slater-Condon rules.
pub fn buildHamiltonianMatrix(comptime T: type, dets: anytype, h: anytype, g: anytype, gpa: Allocator) !if (isDualMatrix(@TypeOf(h))) Matrix(ScalarDual(T)) else Matrix(T) {
    const OutType = if (comptime isDualMatrix(@TypeOf(h))) ScalarDual(T) else T;

    var H = try Matrix(OutType).init(dets.len, dets.len, gpa);
    errdefer H.deinit(gpa);

    for (0..dets.len) |i| for (i..dets.len) |j| {
        const val = element(T, dets[i], dets[j], h, g);

        H.set(i, j, val);
        H.set(j, i, val);
    };

    return H;
}

/// Adds the CI energy derivative c^T dH c of each state to component coord of its gradient matrix through one direct sigma build.
pub fn accumulateCiGradient(comptime T: type, grads: []Matrix(T), coord: usize, ci: Matrix(T), states: []const u32, space: DeterminantSpace, dint: anytype, gpa: Allocator) !void {
    const ndet = space.dets.len;

    const C = try gpa.alloc(T, 2 * states.len * ndet);
    defer gpa.free(C);

    const S = C[states.len * ndet ..];

    for (states, 0..) |s, v| for (0..ndet) |m| {
        C[v * ndet + m] = ci.at(m, s);
    };

    var kernel = try SigmaKernel(T, Matrix(T), Tensor(T, 4)).init(dint[0], dint[1], null, gpa);
    defer kernel.deinit(gpa);

    sigma(S, C[0 .. states.len * ndet], space, kernel);

    for (grads, 0..) |*g, v| g.ptr(coord / 3, coord % 3).* += dotSlice(T, C[v * ndet ..][0..ndet], S[v * ndet ..][0..ndet]);
}

/// Adds sum_mn X_mn dH_mn of each symmetric determinant-space density X to component coord of its gradient matrix.
pub fn accumulateDensityGradient(comptime T: type, grads: []Matrix(T), coord: usize, X: []const Matrix(T), dets: anytype, dh: Matrix(T), dg: Tensor(T, 4)) void {
    for (0..dets.len) |m| for (m..dets.len) |n| {
        const factor: T = if (m == n) 1 else 2;

        const der = slater(T, dets[m], dets[n], dh, dg);

        for (X, grads) |x, *g| g.ptr(coord / 3, coord % 3).* += factor * x.at(m, n) * der;
    };
}

/// Computes the Hamiltonian matrix element between two Slater determinants using the Slater-Condon rules.
pub fn slater(comptime T: type, A: []const usize, B: []const usize, h_ms: Matrix(T), g_ms: Tensor(T, 4)) T {
    const diff = findDeterminantDifferences(A, B) orelse return Value(T).fromFloat(0).val;

    const s_A = signOfExcitations(A, diff.a[0..diff.len]);
    const s_B = signOfExcitations(B, diff.b[0..diff.len]);

    const phase = @as(primType(T), @floatFromInt(s_A * s_B));

    return evaluateSlaterCondon(T, A, diff.a, diff.b, diff.len, phase, h_ms, g_ms);
}

/// Fills d with the diagonal elements H_ii, penalized if the kernel carries a penalty, that precondition the Davidson iteration.
pub fn diagonal(comptime T: type, d: []T, space: DeterminantSpace, kernel: anytype) void {
    for (d, space.dets) |*d_i, det| d_i.* = kernel.coupling(det, .{}).val;
}

/// Accumulates S = (H + P) C for row vectors C of determinant coefficients from the kernel's tabulated integrals without storing H.
pub fn sigma(S: anytype, C: anytype, space: DeterminantSpace, kernel: anytype) void {
    const Out = std.meta.Elem(@TypeOf(S));

    const ndet = space.dets.len;

    const nvec = C.len / ndet;

    @memset(S, Value(Out).fromFloat(0).val);

    for (0..ndet) |i| for (i..ndet) |j| if (space.excitation(i, j)) |exc| {
        const H_ij = kernel.coupling(space.dets[i], exc);

        for (0..nvec) |v| {
            const S_i, const S_j = .{ &S[v * ndet + i], &S[v * ndet + j] };

            S_i.* = Value(Out).init(S_i.*).add(H_ij.mul(Value(Out).init(C[v * ndet + j]))).val;

            if (i != j) S_j.* = Value(Out).init(S_j.*).add(H_ij.mul(Value(Out).init(C[v * ndet + i]))).val;
        }
    };
}

/// Returns the single sigma element (H C)_i = sum_j H_ij C_j over the determinants j connected to i, without the full O(N^2) build.
pub fn sigmaElement(comptime Out: type, C: []const Out, space: DeterminantSpace, kernel: anytype, i: usize) Value(Out) {
    var sum = Value(Out).fromFloat(0);

    for (0..space.dets.len) |j| if (space.excitation(i, j)) |exc| {
        sum = sum.add(kernel.coupling(space.dets[i], exc).mul(Value(Out).init(C[j])));
    };

    return sum;
}

/// Evaluates the Hamiltonian coupling of determinants A and B, carrying its nuclear derivative when the integrals are dual.
fn element(comptime T: type, A: []const usize, B: []const usize, h_ms: anytype, g_ms: anytype) if (isDualMatrix(@TypeOf(h_ms))) ScalarDual(T) else T {
    if (comptime isDualMatrix(@TypeOf(h_ms))) {
        return ScalarDual(T).init(slater(T, A, B, h_ms.val, g_ms.val), slater(T, A, B, h_ms.der, g_ms.der));
    }

    return slater(T, A, B, h_ms, g_ms);
}

/// Evaluates Hamiltonian matrix elements between Slater determinants using the Slater-Condon excitation rules.
fn evaluateSlaterCondon(comptime T: type, A: []const usize, diff_a: [2]usize, diff_b: [2]usize, len: usize, phase: primType(T), h_ms: Matrix(T), g_ms: Tensor(T, 4)) T {
    return switch (len) {
        0 => slaterDiagonal(T, h_ms, g_ms, A),
        1 => slaterSingle(T, h_ms, g_ms, A, diff_a[0], diff_b[0], phase),
        2 => slaterDouble(T, g_ms, diff_a[0], diff_a[1], diff_b[0], diff_b[1], phase),
        else => Value(T).fromFloat(0).val,
    };
}

/// Evaluates diagonal Hamiltonian matrix elements between identical Slater determinants via Slater-Condon rules.
fn slaterDiagonal(comptime T: type, h_ms: Matrix(T), g_ms: Tensor(T, 4), det: []const usize) T {
    var sum = Value(T).fromFloat(0);

    for (0..det.len) |i| {
        sum = sum.add(Value(T).init(h_ms.at(det[i], det[i])));
    }

    for (0..det.len) |i| for (i + 1..det.len) |j| {
        const p, const q = .{ det[i], det[j] };

        const coulomb = Value(T).init(g_ms.at(.{ p, q, p, q }));

        const exchange = Value(T).init(g_ms.at(.{ p, q, q, p }));

        sum = sum.add(coulomb.sub(exchange));
    };

    return sum.val;
}

/// Evaluates Hamiltonian matrix elements between Slater determinants differing by two spin-orbitals.
fn slaterDouble(comptime T: type, g_ms: Tensor(T, 4), p: usize, q: usize, r: usize, s: usize, phase: primType(T)) T {
    const direct = Value(T).init(g_ms.at(.{ p, q, r, s }));

    const exchange = Value(T).init(g_ms.at(.{ p, q, s, r }));

    return direct.sub(exchange).muls(phase).val;
}

/// Evaluates Hamiltonian matrix elements between Slater determinants differing by a single spin-orbital.
fn slaterSingle(comptime T: type, h_ms: Matrix(T), g_ms: Tensor(T, 4), det: []const usize, p: usize, q: usize, phase: primType(T)) T {
    var elem = Value(T).init(h_ms.at(p, q));

    for (0..det.len) |idx| if (det[idx] != p) {
        const k = det[idx];

        const coulomb = Value(T).init(g_ms.at(.{ p, k, q, k }));

        const exchange = Value(T).init(g_ms.at(.{ p, k, k, q }));

        elem = elem.add(coulomb.sub(exchange));
    };

    return elem.muls(phase).val;
}

/// Returns the S-S+ phase of a double excitation that swaps the spins of two singly occupied spatial orbitals, or null otherwise.
fn spinFlipSign(exc: Excitation) ?f64 {
    const h, const q = .{ exc.holes, exc.parts };

    if (exc.degree != 2 or h[0] / 2 != q[0] / 2 or h[1] / 2 != q[1] / 2) return null;

    if (h[0] % 2 == h[1] % 2 or q[0] % 2 == h[0] % 2) return null;

    return exc.phase;
}

/// Returns the antisymmetrized integral <pq||rs> = <pq|rs> - <pq|sr> of the spin-orbital tensor g_ms.
fn antisymmetrized(g_ms: anytype, pqrs: [4]usize) @TypeOf(g_ms.at(pqrs)) {
    const p, const q, const r, const s = pqrs;

    return Value(@TypeOf(g_ms.at(pqrs))).init(g_ms.at(.{ p, q, r, s })).sub(Value(@TypeOf(g_ms.at(pqrs))).init(g_ms.at(.{ p, q, s, r }))).val;
}

/// Returns the packed index q (q - 1) / 2 + p of the ordered spin-orbital pair p < q.
fn pairIndex(p: usize, q: usize) usize {
    return q * (q - 1) / 2 + p;
}
