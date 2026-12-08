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

/// Ritz vectors kept per requested root when the subspace collapses, so the next roots up keep their convergence across restarts.
const RESTART_PER_ROOT = 2;

/// Davidson controls: iteration cap, subspace vectors per root, residual threshold, and the smallest coupling joining two CI blocks.
pub const Options = struct {
    coupling: f64 = 1e-8,
    iterations: u32 = 200,
    subspace: u32 = 8,
    threshold: f64 = 1e-8,
};

/// Identifies the operator or subspace whose eigenpairs are reported in the iteration table.
pub const Log = struct {
    io: std.Io,
    label: []const u8 = "",
};

/// Initial subspace: the start vectors stored as rows, such as roots of a nearby geometry, then unit vectors on the lowest rank elements.
pub fn Guess(comptime T: type) type {
    return struct {
        rank: []const T,
        start: []const T = &.{},
    };
}

/// Lowest eigenvalues and orthonormal eigenvectors, stored as rows, of the operator restricted to the converged Davidson subspace.
pub fn Solution(comptime T: type) type {
    return struct { Vector(T), Matrix(T) };
}

/// Orthonormal subspace basis V, its images W = A V, and the lowest Ritz vectors X, kept beyond the nroot roots, with images AX.
fn Subspace(comptime T: type) type {
    return struct {
        nroot: usize,

        nritz: usize = 0,

        AX: Matrix(T),

        V: Matrix(T),
        W: Matrix(T),
        X: Matrix(T),

        theta: []T,

        G: []T,
        U: []T,

        m: usize = 0,

        /// Allocates room for mmax basis vectors of length n and the Ritz vectors kept on restart, leaving nroot rows to expand.
        pub fn init(n: usize, nroot: usize, mmax: usize, gpa: Allocator) !@This() {
            const nkeep = @min(RESTART_PER_ROOT * nroot, mmax - nroot);

            var V = try Matrix(T).initZero(mmax, n, gpa);
            errdefer V.deinit(gpa);

            var W = try Matrix(T).initZero(mmax, n, gpa);
            errdefer W.deinit(gpa);

            var X = try Matrix(T).initZero(nkeep, n, gpa);
            errdefer X.deinit(gpa);

            var AX = try Matrix(T).initZero(nkeep, n, gpa);
            errdefer AX.deinit(gpa);

            const small = try gpa.alloc(T, 2 * mmax * mmax + mmax);

            const G, const U, const theta = .{ small[0 .. mmax * mmax], small[mmax * mmax .. 2 * mmax * mmax], small[2 * mmax * mmax ..] };

            return .{ .nroot = nroot, .V = V, .W = W, .X = X, .AX = AX, .G = G, .U = U, .theta = theta };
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

            if (!(scale > std.math.floatMin(T)) or !std.math.isFinite(scale)) return;

            for (t) |*t_i| t_i.* /= scale;

            for (0..2) |_| for (0..self.m) |a| {
                const v_a = self.V.data[a * n ..][0..n];

                const overlap = dotSlice(T, v_a, t);

                for (t, v_a) |*t_i, v_i| t_i.* -= overlap * v_i;
            };

            const norm = @sqrt(dotSlice(T, t, t));

            if (!(norm >= LINEAR_DEPENDENCE)) return;

            for (self.V.data[self.m * n ..][0..n], t) |*v_i, t_i| v_i.* = t_i / norm;

            self.m += 1;
        }

        /// Replaces the basis by the kept Ritz vectors and their images, which keeps the subspace within its size limit.
        pub fn collapse(self: *@This()) void {
            const len = self.nritz * self.V.ncol();

            @memcpy(self.V.data[0..len], self.X.data[0..len]);

            @memcpy(self.W.data[0..len], self.AX.data[0..len]);

            self.m = self.nritz;
        }

        /// Seeds the start vectors, then unit vectors on the lowest ranked elements, two per root plus ties, so partners span every sector.
        pub fn guess(self: *@This(), seed: Guess(T), nroot: usize, gpa: Allocator) !void {
            const rank = seed.rank;

            const order = try gpa.alloc(usize, rank.len);
            defer gpa.free(order);

            for (order, 0..) |*o, i| o.* = i;

            std.mem.sort(usize, order, rank, struct {
                fn lessThan(d: []const T, a: usize, b: usize) bool {
                    return d[a] < d[b];
                }
            }.lessThan);

            const n, const room = .{ self.V.ncol(), self.V.nrow() - nroot };

            const t, const nmin = .{ self.X.data[0..n], @min(room, GUESSES_PER_ROOT * nroot) };

            for (0..@min(seed.start.len / n, room)) |s| {
                @memcpy(t, seed.start[s * n ..][0..n]);

                self.append(t);
            }

            const cutoff = rank[order[nmin - 1]] + DEGENERACY_TOLERANCE;

            for (order, 0..) |d, i| {
                if (self.m >= room or (i >= nmin and rank[d] > cutoff)) break;

                @memset(t, 0);

                t[d] = 1;

                self.append(t);
            }
        }

        /// Solves the projected eigenproblem V^T A V and forms the lowest Ritz vectors X and their images AX.
        pub fn rayleighRitz(self: *@This()) !void {
            const m, const k = .{ self.m, @min(self.m, self.X.nrow()) };

            const Vm, const Wm = .{ self.V.sliceRows(0, m), self.W.sliceRows(0, m) };

            var G = Matrix(T).fromSlice(m, m, self.G[0 .. m * m]);
            var U = Matrix(T).fromSlice(m, m, self.U[0 .. m * m]);

            var theta = Vector(T).fromSlice(self.theta[0..m]);

            gemm(T, &G, Vm, Wm, 1, 0, false, true);

            G.symmetrize();

            try syevd(T, &theta, &U, G);

            var Uk = Matrix(T).fromSlice(k, m, self.G[0 .. k * m]);

            for (0..k) |r| for (0..m) |a| Uk.set(r, a, U.at(a, r));

            var Xk, var AXk = .{ self.X.sliceRows(0, k), self.AX.sliceRows(0, k) };

            gemm(T, &Xk, Uk, Vm, 1, 0, false, false);

            gemm(T, &AXk, Uk, Wm, 1, 0, false, false);

            self.nritz = k;
        }

        /// Writes the residual r = A x - theta x of root r into t and returns its norm.
        pub fn residual(self: @This(), t: []T, r: usize) T {
            const n = self.V.ncol();

            for (t, self.AX.data[r * n ..][0..n], self.X.data[r * n ..][0..n]) |*t_i, ax_i, x_i| t_i.* = ax_i - self.theta[r] * x_i;

            return @sqrt(dotSlice(T, t, t));
        }
    };
}

/// Finds the lowest nroot eigenpairs of the symmetric operator op from its action op.apply(S, C, gpa), its diagonal, and a guess.
pub fn solve(comptime T: type, io: ?std.Io, op: anytype, diag: []const T, seed: Guess(T), nroot: usize, opt: Options, gpa: Allocator) !Solution(T) {
    return solveWithLog(T, if (io) |out| .{ .io = out } else null, op, diag, seed, nroot, opt, gpa);
}

/// Finds the lowest eigenpairs and labels the iteration table with the operator or subspace being solved.
pub fn solveWithLog(comptime T: type, log: ?Log, op: anytype, diag: []const T, seed: Guess(T), nroot: usize, opt: Options, gpa: Allocator) !Solution(T) {
    var solution, const stopped = try iterate(T, log, op, diag, seed, nroot, opt, gpa);

    const iterations = stopped orelse return solution;

    solution[0].deinit(gpa);
    solution[1].deinit(gpa);

    const plural = if (iterations == 1) "" else "S";

    std.log.err("DAVIDSON SOLVER STOPPED AFTER {d} ITERATION{s} WITHOUT CONVERGING", .{ iterations, plural });

    return error.DavidsonNotConverged;
}

/// Returns the lowest Ritz pairs reached within the iteration limit, converged or not, for callers that only need an improving guess.
pub fn solveBest(comptime T: type, op: anytype, diag: []const T, seed: Guess(T), nroot: usize, opt: Options, gpa: Allocator) !Solution(T) {
    return (try iterate(T, null, op, diag, seed, nroot, opt, gpa))[0];
}

/// Runs the Davidson iterations and returns the Ritz pairs with null if they converged, or with the iteration count at which they stopped.
fn iterate(comptime T: type, log: ?Log, op: anytype, diag: []const T, seed: Guess(T), nroot: usize, opt: Options, gpa: Allocator) !struct { Solution(T), ?u32 } {
    const n = diag.len;

    if (n <= nroot) return error.InvalidInput;

    var sub = try Subspace(T).init(n, nroot, @min(n, nroot * opt.subspace), gpa);
    defer sub.deinit(gpa);

    const t = try gpa.alloc(T, 2 * n);
    defer gpa.free(t);

    if (log) |out| {
        const plural = if (nroot == 1) "" else "S";

        if (out.label.len == 0) {
            try printf(out.io, "\nDAVIDSON SOLVER FOR {d} STATE{s}\n", .{ nroot, plural });
        }

        if (out.label.len != 0) {
            try printf(out.io, "\nDAVIDSON SOLVER ({s}) FOR {d} STATE{s}\n", .{ out.label, nroot, plural });
        }

        try printf(out.io, "{s:4} {s:9} {s:5} {s:5} {s:9}\n", .{ "ITER", "MAX(RES)", "CONV", "NVEC", "TIME" });
    }

    var timer = if (log) |out| std.Io.Timestamp.now(out.io, .real) else null;

    try sub.guess(seed, nroot, gpa);

    try op.apply(sub.W.data[0 .. sub.m * n], sub.V.data[0 .. sub.m * n], gpa);

    var iterations: u32 = 0;

    while (iterations < opt.iterations) {
        try sub.rayleighRitz();

        iterations += 1;

        const max_res, const nconv = convergence(T, sub, t[0..n], opt.threshold);

        if (log) |out| try logIteration(T, out.io, &timer.?, .{ iterations, nconv, sub.m }, max_res);

        if (nconv == nroot) return .{ try extractSolution(T, sub, gpa), null };

        const start = expand(T, &sub, t, diag, .{ opt.threshold, nconv });

        if (sub.m == start) break;

        try op.apply(sub.W.data[start * n .. sub.m * n], sub.V.data[start * n .. sub.m * n], gpa);
    }

    return .{ try extractSolution(T, sub, gpa), iterations };
}

/// Returns the largest residual norm of the Ritz pairs and the number of roots whose residual norm is below the threshold.
fn convergence(comptime T: type, sub: Subspace(T), t: []T, threshold: f64) struct { T, usize } {
    var max_res: T = 0;

    var nconv: usize = 0;

    for (0..sub.nroot) |r| {
        const res = sub.residual(t, r);

        max_res, nconv = .{ @max(max_res, res), nconv + @intFromBool(res < threshold) };
    }

    return .{ max_res, nconv };
}

/// Appends the preconditioned residuals of the unconverged roots to the basis, collapsing it first if full, and returns the first new row.
fn expand(comptime T: type, sub: *Subspace(T), t: []T, diag: []const T, conv: struct { f64, usize }) usize {
    const threshold, const nconv = conv;

    if (sub.m + sub.nroot - nconv > sub.V.nrow()) sub.collapse();

    const start, const n = .{ sub.m, diag.len };

    const r_t, const v = .{ t[0..n], t[n .. 2 * n] };

    for (0..sub.nroot) |r| if (sub.residual(r_t, r) >= threshold) {
        const x = sub.X.data[r * n ..][0..n];

        for (r_t, v, x, diag) |*t_i, *v_i, x_i, d_i| {
            const denom = sub.theta[r] - d_i;

            const inv = 1 / if (@abs(denom) < DENOMINATOR_FLOOR) std.math.copysign(@as(T, DENOMINATOR_FLOOR), denom) else denom;

            t_i.*, v_i.* = .{ t_i.* * inv, x_i * inv };
        }

        const x_v, const v_norm = .{ dotSlice(T, x, v), @sqrt(dotSlice(T, v, v)) };

        const eps = if (@abs(x_v) > DENOMINATOR_FLOOR * v_norm) dotSlice(T, x, r_t) / x_v else 0;

        for (r_t, v) |*t_i, v_i| t_i.* -= eps * v_i;

        sub.append(r_t);
    };

    return start;
}

/// Copies the converged Ritz values and Ritz vectors of the nroot requested roots out of the subspace.
fn extractSolution(comptime T: type, sub: Subspace(T), gpa: Allocator) !Solution(T) {
    var E = try Vector(T).init(sub.nroot, gpa);
    errdefer E.deinit(gpa);

    @memcpy(E.data, sub.theta[0..sub.nroot]);

    return .{ E, try sub.X.sliceRows(0, sub.nroot).clone(gpa) };
}

/// Prints the iteration number, largest residual norm, converged root count, subspace size, and time since the previous line.
fn logIteration(comptime T: type, io: std.Io, timer: *std.Io.Timestamp, counts: [3]usize, max_res: T) !void {
    var time_buf: [32]u8 = undefined;

    const time_str = formatElapsed(&time_buf, timer.untilNow(io, .real));

    try printf(io, "{d:4} {e:9.3} {d:5} {d:5} {s:9}\n", .{ counts[0], max_res, counts[1], counts[2], time_str });

    timer.* = std.Io.Timestamp.now(io, .real);
}
