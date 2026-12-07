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
const isDual = @import("value.zig").isDual;
const isDualMatrix = @import("value.zig").isDualMatrix;
const primType = @import("value.zig").primType;
const signOfExcitations = @import("determinant.zig").signOfExcitations;
const spinFlipPhase = @import("determinant.zig").spinFlipPhase;

/// Cost of hashing and looking up one excited determinant relative to screening one determinant pair by popcounts.
const LOOKUP_COST = 4;

/// Occupation bitstrings of a determinant list with a hash index that screens pairs and locates the determinants reached by an excitation.
pub const DeterminantSpace = struct {
    excitation_count: usize,

    bits: []u64,

    nword: usize,
    beta: ?[]u64,

    varying: []const u64,

    index: std.HashMapUnmanaged(u32, void, Lookup, std.hash_map.default_max_load_percentage),

    /// Packs the sorted spin-orbital occupations of every determinant into 64-bit words and indexes them.
    pub fn init(dets: []const []const usize, gpa: Allocator) !DeterminantSpace {
        var nsp: usize = 1;

        for (dets) |det| if (det.len > 0) {
            nsp = @max(nsp, det[det.len - 1] + 1);
        };

        const nword = (nsp + 63) / 64;

        const bits = try gpa.alloc(u64, dets.len * nword);
        errdefer gpa.free(bits);

        @memset(bits, 0);

        for (dets, 0..) |det, i| for (det) |p| {
            bits[i * nword + p / 64] |= @as(u64, 1) << @intCast(p % 64);
        };

        return try initBits(bits, nword, null, gpa);
    }

    /// Indexes the determinants and takes ownership of the bitstrings and optional M_S beta mask on success.
    pub fn initBits(bits: []u64, nword: usize, beta: ?[]u64, gpa: Allocator) !DeterminantSpace {
        const varying = try gpa.alloc(u64, nword);
        errdefer gpa.free(varying);

        var self: DeterminantSpace = .{
            .bits = bits,
            .nword = nword,
            .beta = beta,
            .varying = varying,
            .excitation_count = 0,
            .index = .empty,
        };

        self.excitation_count = excitationMetadata(self, varying);

        if (self.len() > std.math.maxInt(u32)) return error.TooManyDeterminants;

        try self.index.ensureTotalCapacityContext(gpa, @intCast(self.len()), self.lookup());

        for (0..self.len()) |i| self.index.putAssumeCapacityNoClobberContext(@intCast(i), {}, self.lookup());

        return self;
    }

    /// Frees the occupation bitstrings, the orbital masks, and the hash index.
    pub fn deinit(self: *DeterminantSpace, gpa: Allocator) void {
        self.index.deinit(gpa);

        if (self.beta) |b| gpa.free(b);

        gpa.free(self.varying);

        gpa.free(self.bits);
    }

    /// Returns the number of electrons, equal in every determinant of the space.
    pub fn electrons(self: DeterminantSpace) usize {
        var nel: usize = 0;

        if (self.len() > 0) for (self.word(0)) |w| {
            nel += @popCount(w);
        };

        return nel;
    }

    /// Returns the holes, particles, and phase of the excitation from determinant i to j, or null if they differ by more than two.
    pub fn excitation(self: DeterminantSpace, i: usize, j: usize) ?Excitation {
        var ndiff: usize = 0;

        for (self.word(i), self.word(j)) |a, b| ndiff += @popCount(a ^ b);

        if (ndiff > 4) return null;

        var exc: Excitation = .{};

        var parity, var npart = .{ @as(usize, 0), @as(usize, 0) };

        for (self.word(i), self.word(j), 0..) |a, b, w| {
            var holes, var parts = .{ a & ~b, b & ~a };

            while (holes != 0) : (holes &= holes - 1) {
                exc.holes[exc.degree] = 64 * w + @ctz(holes);

                parity, exc.degree = .{ parity + rank(self.word(i), exc.holes[exc.degree]) - exc.degree, exc.degree + 1 };
            }

            while (parts != 0) : (parts &= parts - 1) {
                exc.parts[npart] = 64 * w + @ctz(parts);

                parity, npart = .{ parity + rank(self.word(j), exc.parts[npart]) - npart, npart + 1 };
            }
        }

        exc.phase = if (parity % 2 == 0) 1 else -1;

        return exc;
    }

    /// Returns the index of the determinant with occupation bitstring key, or null if it is not in the space.
    pub fn find(self: DeterminantSpace, key: []const u64) ?usize {
        const i = self.index.getKeyAdapted(key, self.lookup()) orelse return null;

        return i;
    }

    /// Returns the number of determinants.
    pub fn len(self: DeterminantSpace) usize {
        return self.bits.len / self.nword;
    }

    /// Writes the occupied spin orbitals of determinant i in ascending order to buf and returns them.
    pub fn occupied(self: DeterminantSpace, i: usize, buf: []usize) []usize {
        var n: usize = 0;

        for (self.word(i), 0..) |w, k| {
            var bits = w;

            while (bits != 0) : (bits &= bits - 1) {
                buf[n], n = .{ 64 * k + @ctz(bits), n + 1 };
            }
        }

        return buf[0..n];
    }

    /// Returns the occupation words of determinant i.
    pub fn word(self: DeterminantSpace, i: usize) []const u64 {
        return self.bits[i * self.nword ..][0..self.nword];
    }

    /// Returns the hash context that compares determinants and keys by their occupation words.
    fn lookup(self: DeterminantSpace) Lookup {
        return .{ .bits = self.bits, .nword = self.nword };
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

/// Hashes and compares stored determinants, given by index, and excited keys, given as occupation words, by their occupations.
const Lookup = struct {
    bits: []const u64,

    nword: usize,

    /// Hashes the occupation words of a determinant index or key.
    pub fn hash(self: Lookup, key: anytype) u64 {
        var h: u64 = 0;

        for (self.words(key)) |w| h = mix(h ^ w);

        return h;
    }

    /// Returns true if the determinant index or key a has the occupations of stored determinant b.
    pub fn eql(self: Lookup, a: anytype, b: u32) bool {
        return std.mem.eql(u64, self.words(a), self.words(b));
    }

    /// Returns the occupation words of a stored determinant index or the key itself.
    fn words(self: Lookup, key: anytype) []const u64 {
        return if (@TypeOf(key) == u32) self.bits[key * self.nword ..][0..self.nword] else key;
    }
};

/// Role of a swept determinant: row gathering, column scattering, upper row gathering, or linking the blocks of coupled pairs.
const Sweep = enum { row, column, upper, link };

/// Accumulates S_i += H_ij C_j for nvec row vectors whose rows S.len / nvec and columns C.len / nvec are prefixes of the space.
fn SigmaBuild(comptime Out: type, comptime K: type) type {
    return struct {
        space: DeterminantSpace,

        parent: []u32 = &.{},

        dropped: []f64 = &.{},

        S: []Out,

        C: []const Out,

        orbs: []usize,

        key: []u64,

        nvec: usize,

        kernel: K,

        tol: f64 = 0,

        /// Adds H_ij C_j to row i of every vector if i and j lie within the rows and columns of the block.
        fn add(self: @This(), i: usize, j: usize, H_ij: Value(Out)) void {
            const nrow, const ncol = .{ self.S.len / self.nvec, self.C.len / self.nvec };

            if (i >= nrow or j >= ncol) return;

            for (0..self.nvec) |v| {
                const S_i = &self.S[v * nrow + i];

                S_i.* = Value(Out).init(S_i.*).add(H_ij.mul(Value(Out).init(self.C[v * ncol + j]))).val;
            }
        }

        /// Returns true if column j is nonzero in any vector, the only columns that contribute to the sigma vectors.
        fn nonzero(self: @This(), j: usize) bool {
            const ncol = self.C.len / self.nvec;

            for (0..self.nvec) |v| if (!isZero(Out, self.C[v * ncol + j])) return true;

            return false;
        }

        /// Adds every coupled pair i <= j of a square block once to both of its rows, since H_ij = H_ji halves the screening and couplings.
        fn symmetricPairs(self: @This()) void {
            const n = self.S.len / self.nvec;

            for (0..n) |i| {
                const occ = self.space.occupied(i, self.orbs);

                for (i..n) |j| if (self.space.excitation(i, j)) |exc| {
                    const H_ij = self.kernel.coupling(occ, exc);

                    self.add(i, j, H_ij);

                    if (i != j) self.add(j, i, H_ij);
                };
            }
        }

        /// Adds the pairs of determinant k and its stored single and double excitations in the varying orbitals, spin-blocked at fixed M_S.
        fn sweep(self: @This(), k: usize, comptime mode: Sweep) void {
            const occ = self.space.occupied(k, self.orbs);

            const occupied_words = self.space.word(k);

            var ends: [4]usize, var n = .{ undefined, occ.len };

            for (0..4) |c| {
                for (self.space.varying, 0..) |mask, w| {
                    const beta = if (self.space.beta) |b| b[w] else 0;
                    const spin_mask = if (c % 2 == 1) beta else ~beta;

                    const occupancy_mask = if (c < 2) occupied_words[w] else ~occupied_words[w];

                    var bits = mask & spin_mask & occupancy_mask;

                    while (bits != 0) : (bits &= bits - 1) {
                        const p = 64 * w + @ctz(bits);

                        self.orbs[n], n = .{ p, n + 1 };
                    }
                }

                ends[c] = n;
            }

            const h = [2][]usize{ self.orbs[occ.len..ends[0]], self.orbs[ends[0]..ends[1]] };
            const r = [2][]usize{ self.orbs[ends[1]..ends[2]], self.orbs[ends[2]..ends[3]] };

            @memcpy(self.key, occupied_words);

            if (mode != .link) self.add(k, k, self.kernel.coupling(occ, .{}).muls(if (mode == .upper) 0.5 else 1));

            for (h, r) |h_c, r_c| {
                for (h_c) |a| for (r_c) |t| self.visit(k, occ, .{ .holes = .{ a, 0 }, .parts = .{ t, 0 }, .degree = 1 }, mode);

                for (0..h_c.len) |a| for (a + 1..h_c.len) |b| for (0..r_c.len) |t| for (t + 1..r_c.len) |u| {
                    self.visit(k, occ, .{ .holes = .{ h_c[a], h_c[b] }, .parts = .{ r_c[t], r_c[u] }, .degree = 2 }, mode);
                };
            }

            for (h[0]) |a| for (h[1]) |b| for (r[0]) |t| for (r[1]) |u| {
                self.visit(k, occ, .{ .holes = .{ @min(a, b), @max(a, b) }, .parts = .{ @min(t, u), @max(t, u) }, .degree = 2 }, mode);
            };
        }

        /// Applies the ascending holes and particles of exc to the key of determinant k and adds the pair if the result is stored.
        fn visit(self: @This(), k: usize, occ: []const usize, exc: Excitation, comptime mode: Sweep) void {
            const key = self.key;

            for (exc.holes[0..exc.degree], exc.parts[0..exc.degree]) |a, t| {
                key[a / 64] ^= @as(u64, 1) << @intCast(a % 64);
                key[t / 64] ^= @as(u64, 1) << @intCast(t % 64);
            }

            defer for (exc.holes[0..exc.degree], exc.parts[0..exc.degree]) |a, t| {
                key[a / 64] ^= @as(u64, 1) << @intCast(a % 64);
                key[t / 64] ^= @as(u64, 1) << @intCast(t % 64);
            };

            const l = self.space.find(key) orelse return;

            if ((mode == .upper or mode == .link) and l <= k) return;

            var parity: usize, var phased = .{ 0, exc };

            for (0..exc.degree) |d| parity += rank(self.space.word(k), exc.holes[d]) + rank(key, exc.parts[d]) - 2 * d;

            phased.phase = if (parity % 2 == 0) 1 else -1;

            const H_kl = self.kernel.coupling(occ, phased);

            switch (mode) {
                .column => self.add(l, k, H_kl),
                .link => if (@abs(H_kl.val) > self.tol) self.link(k, l) else self.drop(k, l, @floatCast(@abs(H_kl.val))),
                else => self.add(k, l, H_kl),
            }
        }

        /// Adds the magnitude of a coupling neglected between blocks to both of its rows, whose largest sum bounds the eigenvalue error.
        fn drop(self: @This(), k: usize, l: usize, H_kl: f64) void {
            self.dropped[k] += H_kl;
            self.dropped[l] += H_kl;
        }

        /// Merges the blocks of determinants k and l, pointing the larger root at the smaller one so that roots stay block minima.
        fn link(self: @This(), k: usize, l: usize) void {
            const a, const b = .{ blockRoot(self.parent, @intCast(k)), blockRoot(self.parent, @intCast(l)) };

            self.parent[@max(a, b)] = @min(a, b);
        }
    };
}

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

        /// Returns the Hamiltonian coupling of bra determinant A with the excitation exc, plus the S^2 penalty (diagonal or spin flip).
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
    const ndet = space.len();

    const C = try gpa.alloc(T, 2 * states.len * ndet);
    defer gpa.free(C);

    const S = C[states.len * ndet ..];

    for (states, 0..) |s, v| for (0..ndet) |m| {
        C[v * ndet + m] = ci.at(m, s);
    };

    var kernel = try SigmaKernel(T, Matrix(T), Tensor(T, 4)).init(dint[0], dint[1], null, gpa);
    defer kernel.deinit(gpa);

    try sigma(S, C[0 .. states.len * ndet], space, kernel, gpa);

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

/// Labels every determinant with the lowest index of its block, joined by |H_ij| > tol, and returns the largest row sum of dropped |H_ij|.
pub fn coupledBlocks(comptime T: type, labels: []u32, space: DeterminantSpace, kernel: anytype, tol: f64, gpa: Allocator) !f64 {
    const orbs = try gpa.alloc(usize, 2 * space.electrons() + 64 * space.nword);
    defer gpa.free(orbs);

    const key = try gpa.alloc(u64, space.nword);
    defer gpa.free(key);

    const dropped = try gpa.alloc(f64, labels.len);
    defer gpa.free(dropped);

    @memset(dropped, 0);

    for (labels, 0..) |*l_i, i| l_i.* = @intCast(i);

    const Build = SigmaBuild(T, @TypeOf(kernel));

    var build: Build = .{ .S = &.{}, .C = &.{}, .nvec = 1, .space = space, .kernel = kernel, .orbs = orbs, .key = key };

    build.parent, build.dropped, build.tol = .{ labels, dropped, tol };

    for (0..labels.len) |k| build.sweep(k, .link);

    for (0..labels.len) |i| labels[i] = blockRoot(labels, @intCast(i));

    return std.mem.max(f64, dropped);
}

/// Fills d with the diagonal elements H_ii, penalized if the kernel carries a penalty, that precondition the Davidson iteration.
pub fn diagonal(comptime T: type, d: []T, space: DeterminantSpace, kernel: anytype, gpa: Allocator) !void {
    const occ = try gpa.alloc(usize, space.electrons());
    defer gpa.free(occ);

    for (d, 0..) |*d_i, i| d_i.* = kernel.coupling(space.occupied(i, occ), .{}).val;
}

/// Accumulates S = (H + P) C for row vectors C over the whole determinant space directly from the kernel's tabulated integrals.
pub fn sigma(S: anytype, C: anytype, space: DeterminantSpace, kernel: anytype, gpa: Allocator) !void {
    try sigmaBlock(S, C, space, kernel, C.len / space.len(), gpa);
}

/// Accumulates S = H C for one vector C on the leading C.len determinants into the leading S.len rows, the level prefixes of RSPT.
pub fn sigmaPrefix(S: anytype, C: anytype, space: DeterminantSpace, kernel: anytype, gpa: Allocator) !void {
    try sigmaBlock(S, C, space, kernel, 1, gpa);
}

/// Returns C^T H C for one vector C on the leading C.len determinants, visiting each pair once by upper-triangle sweeps or pair screening.
pub fn quadraticForm(C: anytype, space: DeterminantSpace, kernel: anytype, gpa: Allocator) !Value(std.meta.Elem(@TypeOf(C))) {
    const Out = std.meta.Elem(@TypeOf(C));

    const S = try gpa.alloc(Out, C.len);
    defer gpa.free(S);

    @memset(S, Value(Out).fromFloat(0).val);

    const sweeps = nonzeroCount(C, 1) * (1 + space.excitation_count) * LOOKUP_COST < C.len * (C.len + 1) / 2;

    if (sweeps) try sweepColumns(S, C, space, kernel, 1, .upper, gpa) else try sigmaBlock(S, C, space, kernel, 1, gpa);

    var form = Value(Out).fromFloat(0);

    for (S, C) |S_k, C_k| form = form.add(Value(Out).init(S_k).mul(Value(Out).init(C_k)));

    return if (sweeps) form.muls(2) else form;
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

    const V = Value(@TypeOf(g_ms.at(pqrs)));

    return V.init(g_ms.at(.{ p, q, r, s })).sub(V.init(g_ms.at(.{ p, q, s, r }))).val;
}

/// Returns the packed index q (q - 1) / 2 + p of the ordered spin-orbital pair p < q.
fn pairIndex(p: usize, q: usize) usize {
    return q * (q - 1) / 2 + p;
}

/// Builds the sigma prefix S = H C by row or column excitation lookup or by pair screening, symmetric if square, whichever is cheapest.
fn sigmaBlock(S: anytype, C: anytype, space: DeterminantSpace, kernel: anytype, nvec: usize, gpa: Allocator) !void {
    const Out = std.meta.Elem(@TypeOf(S));

    @memset(S, Value(Out).fromFloat(0).val);

    if (S.len == 0 or C.len == 0) return;

    const nrow, const ncol = .{ S.len / nvec, C.len / nvec };

    const nnz = nonzeroCount(C, nvec);

    const lookup_cost = (1 + space.excitation_count) * LOOKUP_COST;

    const pair_cost = if (nrow == ncol) nrow * (nrow + 1) / 2 else nnz * nrow;

    if (nrow * lookup_cost < @min(nnz * lookup_cost, pair_cost)) return try sweepColumns(S, C, space, kernel, nvec, .row, gpa);

    if (nnz * lookup_cost < pair_cost) return try sweepColumns(S, C, space, kernel, nvec, .column, gpa);

    const orbs = try gpa.alloc(usize, space.electrons());
    defer gpa.free(orbs);

    const Build = SigmaBuild(Out, @TypeOf(kernel));

    const build: Build = .{ .S = S, .C = C, .nvec = nvec, .space = space, .kernel = kernel, .orbs = orbs, .key = &.{} };

    if (nrow == ncol) return build.symmetricPairs();

    for (0..ncol) |j| if (build.nonzero(j)) {
        const occ = space.occupied(j, orbs);

        for (0..nrow) |i| if (space.excitation(j, i)) |exc| build.add(i, j, kernel.coupling(occ, exc));
    };
}

/// Sweeps the excitations of every row, or of every nonzero column, for the row, column, or upper-triangle sigma contributions.
fn sweepColumns(S: anytype, C: anytype, space: DeterminantSpace, kernel: anytype, nvec: usize, comptime mode: Sweep, gpa: Allocator) !void {
    const Out = std.meta.Elem(@TypeOf(S));

    const orbs = try gpa.alloc(usize, 2 * space.electrons() + 64 * space.nword);
    defer gpa.free(orbs);

    const key = try gpa.alloc(u64, space.nword);
    defer gpa.free(key);

    const Build = SigmaBuild(Out, @TypeOf(kernel));

    const build: Build = .{ .S = S, .C = C, .nvec = nvec, .space = space, .kernel = kernel, .orbs = orbs, .key = key };

    if (mode == .row) {
        for (0..S.len / nvec) |i| build.sweep(i, .row);
    } else for (0..C.len / nvec) |j| if (build.nonzero(j)) build.sweep(j, mode);
}

/// Caches orbital occupation variability and counts candidate singles and doubles, conserving spin when M_S is fixed.
fn excitationMetadata(space: DeterminantSpace, varying: []u64) usize {
    if (space.len() == 0) {
        @memset(varying, 0);

        return 0;
    }

    var nvary = [2]usize{ 0, 0 };
    var nhole = [2]usize{ 0, 0 };

    for (0..space.nword) |w| {
        var any: u64, var all: u64 = .{ 0, ~@as(u64, 0) };

        for (0..space.len()) |i| {
            any, all = .{ any | space.word(i)[w], all & space.word(i)[w] };
        }

        const vary, const beta = .{ any & ~all, if (space.beta) |b| b[w] else 0 };

        varying[w] = vary;

        nvary = .{ nvary[0] + @popCount(vary & ~beta), nvary[1] + @popCount(vary & beta) };

        nhole = .{ nhole[0] + @popCount(space.word(0)[w] & vary & ~beta), nhole[1] + @popCount(space.word(0)[w] & vary & beta) };
    }

    const h, const p = .{ nhole, [2]usize{ nvary[0] - nhole[0], nvary[1] - nhole[1] } };

    var count = h[0] * h[1] * p[0] * p[1];

    for (h, p) |h_c, p_c| count += h_c * p_c + (h_c * (h_c -| 1) / 2) * (p_c * (p_c -| 1) / 2);

    return count;
}

/// Returns the number of columns j of the nvec row vectors C that are nonzero in at least one vector.
fn nonzeroCount(C: anytype, nvec: usize) usize {
    const ncol, var nnz = .{ C.len / nvec, @as(usize, 0) };

    for (0..ncol) |j| for (0..nvec) |v| if (!isZero(std.meta.Elem(@TypeOf(C)), C[v * ncol + j])) {
        nnz += 1;

        break;
    };

    return nnz;
}

/// Returns true if x and, for a dual number, its derivative vanish exactly.
fn isZero(comptime T: type, x: T) bool {
    return if (comptime isDual(T)) x.val == 0 and x.der == 0 else x == 0;
}

/// Returns the root of determinant i in the union-find forest parent, halving the path to it on the way.
fn blockRoot(parent: []u32, i: u32) u32 {
    var x = i;

    while (parent[x] != x) : (x = parent[x]) parent[x] = parent[parent[x]];

    return x;
}

/// Returns the splitmix64 finalizer of z, a bijective avalanche mix for hashing occupation words.
fn mix(z: u64) u64 {
    var x = z;

    x = (x ^ (x >> 30)) *% 0xbf58476d1ce4e5b9;
    x = (x ^ (x >> 27)) *% 0x94d049bb133111eb;

    return x ^ (x >> 31);
}

/// Counts the spin orbitals below p occupied in the occupation words, the fermionic transpositions that move p to the front.
fn rank(words: []const u64, p: usize) usize {
    var count: usize = @popCount(words[p / 64] & ((@as(u64, 1) << @intCast(p % 64)) - 1));

    for (words[0 .. p / 64]) |w| count += @popCount(w);

    return count;
}
