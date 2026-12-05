//! Davidson-Liu eigensolver for the lowest roots of a large symmetric operator known only through its action on vectors and its diagonal.

const std = @import("std");

const Allocator = std.mem.Allocator;

const Matrix = @import("tensor.zig").Matrix;
const Vector = @import("tensor.zig").Vector;

const dotSlice = @import("linear_algebra.zig").dotSlice;
const formatElapsed = @import("read_write.zig").formatElapsed;
const gemm = @import("linear_algebra.zig").gemm;
const printf = @import("read_write.zig").printf;
const syevd = @import("linear_algebra.zig").syevd;

/// Diagonal elements within this distance in Eh of the last guessed one are degenerate partners that join the initial subspace.
const DEGENERACY_TOLERANCE = 1e-6;

/// Unit vector guesses per requested root, so that the initial subspace spans more symmetry sectors than the roots alone.
const GUESSES_PER_ROOT = 2;

/// Smallest magnitude in Eh of the preconditioner denominator theta - H_ii, which keeps near-singular corrections bounded.
const DENOMINATOR_FLOOR = 1e-8;

/// Norm below which an orthogonalized correction vector is linearly dependent on the subspace and is discarded.
const LINEAR_DEPENDENCE = 1e-10;

/// Convergence controls of the Davidson iteration: iteration cap, subspace vectors per root before collapse, and residual norm threshold.
pub const Options = struct {
    iterations: u32 = 100,
    subspace: u32 = 8,
    threshold: f64 = 1e-8,
};

/// Lowest eigenvalues and orthonormal eigenvectors, stored as rows, of the operator restricted to the converged Davidson subspace.
pub fn Solution(comptime T: type) type {
    return struct { Vector(T), Matrix(T) };
}

/// Orthonormal subspace basis V, its images W = A V, and the Ritz vectors X with images AX of the projected eigenproblem.
fn Subspace(comptime T: type) type {
    return struct {
        AX: Matrix(T),

        V: Matrix(T),
        W: Matrix(T),
        X: Matrix(T),

        theta: []T,

        G: []T,
        U: []T,

        m: usize = 0,

        /// Allocates room for mmax basis vectors of length n and nroot Ritz vectors.
        pub fn init(n: usize, nroot: usize, mmax: usize, gpa: Allocator) !@This() {
            var V = try Matrix(T).initZero(mmax, n, gpa);
            errdefer V.deinit(gpa);

            var W = try Matrix(T).initZero(mmax, n, gpa);
            errdefer W.deinit(gpa);

            var X = try Matrix(T).initZero(nroot, n, gpa);
            errdefer X.deinit(gpa);

            var AX = try Matrix(T).initZero(nroot, n, gpa);
            errdefer AX.deinit(gpa);

            const small = try gpa.alloc(T, 2 * mmax * mmax + mmax);

            return .{ .V = V, .W = W, .X = X, .AX = AX, .G = small[0 .. mmax * mmax], .U = small[mmax * mmax .. 2 * mmax * mmax], .theta = small[2 * mmax * mmax ..] };
        }

        /// Frees the basis, image, Ritz, and projected matrix storage.
        pub fn deinit(self: *@This(), gpa: Allocator) void {
            self.V.deinit(gpa);
            self.W.deinit(gpa);
            self.X.deinit(gpa);

            self.AX.deinit(gpa);

            gpa.free(self.G.ptr[0 .. self.G.len + self.U.len + self.theta.len]);
        }

        /// Appends the Gram-Schmidt orthonormalized vector t to the basis unless it is linearly dependent on it.
        pub fn append(self: *@This(), t: []T) void {
            const n, const scale = .{ self.V.ncol(), @sqrt(dotSlice(T, t, t)) };

            for (t) |*t_i| t_i.* /= scale;

            for (0..2) |_| for (0..self.m) |a| {
                const v_a = self.V.data[a * n ..][0..n];

                const overlap = dotSlice(T, v_a, t);

                for (t, v_a) |*t_i, v_i| t_i.* -= overlap * v_i;
            };

            const norm = @sqrt(dotSlice(T, t, t));

            if (norm < LINEAR_DEPENDENCE) return;

            for (self.V.data[self.m * n ..][0..n], t) |*v_i, t_i| v_i.* = t_i / norm;

            self.m += 1;
        }

        /// Replaces the basis by the current Ritz vectors and their images, which keeps the subspace within its size limit.
        pub fn collapse(self: *@This()) void {
            const k = self.X.nrow();

            @memcpy(self.V.data[0..self.X.data.len], self.X.data);

            @memcpy(self.W.data[0..self.AX.data.len], self.AX.data);

            self.m = k;
        }

        /// Seeds the basis with unit vectors on the lowest ranked elements, two per root plus all ties, so degenerate partners span every sector.
        pub fn guess(self: *@This(), rank: []const T, nroot: usize, gpa: Allocator) !void {
            const order = try gpa.alloc(usize, rank.len);
            defer gpa.free(order);

            for (order, 0..) |*o, i| o.* = i;

            std.mem.sort(usize, order, rank, struct {
                fn lessThan(d: []const T, a: usize, b: usize) bool {
                    return d[a] < d[b];
                }
            }.lessThan);

            const n, const room = .{ self.V.ncol(), self.V.nrow() - nroot };

            const nmin = @min(room, GUESSES_PER_ROOT * nroot);

            const cutoff = rank[order[nmin - 1]] + DEGENERACY_TOLERANCE;

            for (order, 0..) |d, i| {
                if (i >= room or (i >= nmin and rank[d] > cutoff)) break;

                self.V.data[i * n + d] = 1;

                self.m += 1;
            }
        }

        /// Solves the projected eigenproblem V^T A V and forms the lowest Ritz vectors X and their images AX.
        pub fn rayleighRitz(self: *@This()) !void {
            const m, const k = .{ self.m, self.X.nrow() };

            const Vm, const Wm = .{ self.V.sliceRows(0, m), self.W.sliceRows(0, m) };

            var G = Matrix(T).fromSlice(m, m, self.G[0 .. m * m]);
            var U = Matrix(T).fromSlice(m, m, self.U[0 .. m * m]);

            var theta = Vector(T).fromSlice(self.theta[0..m]);

            gemm(T, &G, Vm, Wm, 1, 0, false, true);

            G.symmetrize();

            try syevd(T, &theta, &U, G);

            var Uk = Matrix(T).fromSlice(k, m, self.G[0 .. k * m]);

            for (0..k) |r| for (0..m) |a| Uk.set(r, a, U.at(a, r));

            gemm(T, &self.X, Uk, Vm, 1, 0, false, false);

            gemm(T, &self.AX, Uk, Wm, 1, 0, false, false);
        }

        /// Writes the residual r = A x - theta x of root r into t and returns its norm.
        pub fn residual(self: @This(), t: []T, r: usize) T {
            const n = self.V.ncol();

            for (t, self.AX.data[r * n ..][0..n], self.X.data[r * n ..][0..n]) |*t_i, ax_i, x_i| t_i.* = ax_i - self.theta[r] * x_i;

            return @sqrt(dotSlice(T, t, t));
        }
    };
}

/// Finds the lowest nroot eigenpairs of the symmetric operator op from its action op.apply(S, C, gpa) on row vectors, its diagonal, and a guess ranking.
pub fn solve(comptime T: type, io: ?std.Io, op: anytype, diag: []const T, rank: []const T, nroot: usize, opt: Options, gpa: Allocator) !Solution(T) {
    const n = diag.len;

    var sub = try Subspace(T).init(n, nroot, @min(n, nroot * opt.subspace), gpa);
    defer sub.deinit(gpa);

    const t = try gpa.alloc(T, n);
    defer gpa.free(t);

    if (io) |out| try printf(out, "\nDAVIDSON SOLVER FOR {d} STATES\n{s:4} {s:9} {s:5} {s:5} {s:9}\n", .{ nroot, "ITER", "MAX(RES)", "CONV", "NVEC", "TIME" });

    var timer = if (io) |out| std.Io.Timestamp.now(out, .real) else null;

    try sub.guess(rank, nroot, gpa);

    try op.apply(sub.W.data[0 .. sub.m * n], sub.V.data[0 .. sub.m * n], gpa);

    for (0..opt.iterations) |i| {
        try sub.rayleighRitz();

        const max_res, const nconv = convergence(T, sub, t, opt.threshold);

        if (io) |out| try logIteration(T, out, &timer.?, .{ i + 1, nconv, sub.m }, max_res);

        if (nconv == nroot) {
            if (io) |out| try printf(out, "\n", .{});

            return try extractSolution(T, sub, gpa);
        }

        const start = expand(T, &sub, t, diag, .{ opt.threshold, nconv });

        if (sub.m == start) break;

        try op.apply(sub.W.data[start * n .. sub.m * n], sub.V.data[start * n .. sub.m * n], gpa);
    }

    std.log.err("DAVIDSON SOLVER DID NOT CONVERGE IN '{d}' ITERATIONS", .{opt.iterations});

    return error.DavidsonNotConverged;
}

/// Returns the largest residual norm of the Ritz pairs and the number of roots whose residual norm is below the threshold.
fn convergence(comptime T: type, sub: Subspace(T), t: []T, threshold: f64) struct { T, usize } {
    var max_res: T = 0;

    var nconv: usize = 0;

    for (0..sub.X.nrow()) |r| {
        const res = sub.residual(t, r);

        max_res, nconv = .{ @max(max_res, res), nconv + @intFromBool(res < threshold) };
    }

    return .{ max_res, nconv };
}

/// Appends the preconditioned residuals of the unconverged roots to the basis, collapsing it first if full, and returns the first new row.
fn expand(comptime T: type, sub: *Subspace(T), t: []T, diag: []const T, conv: struct { f64, usize }) usize {
    const threshold, const nconv = conv;

    if (sub.m + sub.X.nrow() - nconv > sub.V.nrow()) sub.collapse();

    const start = sub.m;

    for (0..sub.X.nrow()) |r| if (sub.residual(t, r) >= threshold) {
        for (t, diag) |*t_i, d_i| {
            const denom = sub.theta[r] - d_i;

            t_i.* /= if (@abs(denom) < DENOMINATOR_FLOOR) std.math.copysign(@as(T, DENOMINATOR_FLOOR), denom) else denom;
        }

        sub.append(t);
    };

    return start;
}

/// Copies the converged Ritz values and Ritz vectors out of the subspace.
fn extractSolution(comptime T: type, sub: Subspace(T), gpa: Allocator) !Solution(T) {
    var E = try Vector(T).init(sub.X.nrow(), gpa);
    errdefer E.deinit(gpa);

    @memcpy(E.data, sub.theta[0..sub.X.nrow()]);

    return .{ E, try sub.X.clone(gpa) };
}

/// Prints the iteration number, largest residual norm, converged root count, subspace size, and time since the previous line.
fn logIteration(comptime T: type, io: std.Io, timer: *std.Io.Timestamp, counts: [3]usize, max_res: T) !void {
    var time_buf: [32]u8 = undefined;

    const time_str = formatElapsed(&time_buf, timer.untilNow(io, .real));

    try printf(io, "{d:4} {e:9.3} {d:5} {d:5} {s:9}\n", .{ counts[0], max_res, counts[1], counts[2], time_str });

    timer.* = std.Io.Timestamp.now(io, .real);
}
