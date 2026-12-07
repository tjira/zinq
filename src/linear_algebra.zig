//! BLAS and LAPACK wrapper for matrix operations, eigendecompositions, and linear system solvers.

const std = @import("std");

const Allocator = std.mem.Allocator;

const cblas = @import("cimport.zig").cblas;
const lapacke = @import("cimport.zig").lapacke;

const Matrix = @import("tensor.zig").Matrix;
const Vector = @import("tensor.zig").Vector;

const isComplex = @import("value.zig").isComplex;
const isDual = @import("value.zig").isDual;
const isDualMatrix = @import("value.zig").isDualMatrix;
const primType = @import("value.zig").primType;

/// Flips column k of A when its overlap with column k of ref is negative, keeping eigenvector phases continuous, and reports a flip.
pub fn alignColumnSign(comptime T: type, A: *Matrix(T), ref: Matrix(T), k: usize) bool {
    std.debug.assert(A.nrow() == ref.nrow() and k < A.ncol() and k < ref.ncol());

    var overlap: T = 0;

    for (0..A.nrow()) |i| overlap += A.at(i, k) * ref.at(i, k);

    if (overlap >= 0) return false;

    for (0..A.nrow()) |i| A.ptr(i, k).* = -A.at(i, k);

    return true;
}

/// Scales a vector and adds it to another: y = alpha * x + y (AXPY operation).
pub fn axpy(comptime T: type, y: *Vector(T), x: Vector(T), alpha: T) void {
    std.debug.assert(x.length() == y.length());

    axpySlice(T, y.data, x.data, alpha);
}

/// Returns the scalar map w -> sqrt(max(floor, w)) used for positive semi-definite square roots.
pub fn clampedSqrt(comptime T: type) fn (T, T) T {
    return struct {
        fn f(w: T, floor: T) T {
            return @sqrt(@max(floor, w));
        }
    }.f;
}

/// Computes the determinant of a square matrix by Gaussian elimination with partial pivoting, overwriting A with its U factor.
pub fn det(comptime T: type, A: *Matrix(T)) T {
    std.debug.assert(A.nrow() == A.ncol());

    const n, const lu = .{ A.nrow(), A.data };

    var d: T = 1;

    for (0..n) |k| {
        var piv = k;

        for (k + 1..n) |i| if (@abs(lu[i * n + k]) > @abs(lu[piv * n + k])) {
            piv = i;
        };

        if (lu[piv * n + k] == 0) return 0;

        if (piv != k) {
            for (0..n) |j| std.mem.swap(T, &lu[k * n + j], &lu[piv * n + j]);

            d = -d;
        }

        d *= lu[k * n + k];

        for (k + 1..n) |i| {
            const f = lu[i * n + k] / lu[k * n + k];

            for (k..n) |j| lu[i * n + j] -= f * lu[k * n + j];
        }
    }

    return d;
}

/// Computes the dot product (inner product) of two vectors: x^T * y using CBLAS ddot.
pub fn dot(comptime T: type, x: Vector(T), y: Vector(T)) T {
    std.debug.assert(x.length() == y.length());

    return dotSlice(T, x.data, y.data);
}

/// Computes the dot product of two contiguous slices using CBLAS ddot.
pub fn dotSlice(comptime T: type, x: []const T, y: []const T) T {
    std.debug.assert(x.len == y.len);

    ensureF64(T, "dot");

    return cblas.cblas_ddot(@intCast(x.len), x.ptr, 1, y.ptr, 1);
}

/// Validates that numeric scalar type is strictly 64-bit real floating-point.
pub fn ensureF64(comptime T: type, comptime op: []const u8) void {
    if (comptime isDual(T)) {
        @compileError("OPERATION '" ++ op ++ "' DOES NOT SUPPORT DUAL NUMBERS");
    }

    if (comptime T != f64) {
        @compileError("OPERATION '" ++ op ++ "' ONLY SUPPORTS F64, FOUND TYPE '" ++ @typeName(T) ++ "' INSTEAD");
    }
}

/// Returns the scalar map w -> 1/sqrt(max(floor, w)) used for Lowdin orthogonalization of a possibly near-singular overlap.
pub fn flooredInvSqrt(comptime T: type) fn (T, T) T {
    return struct {
        fn f(w: T, floor: T) T {
            return 1 / @sqrt(@max(floor, w));
        }
    }.f;
}

/// Computes the real Schur factorization of a square matrix A = Z * T * Z^T using LAPACKE dgees.
pub fn gees(comptime T: type, T_mat: *Matrix(T), Z_mat: *Matrix(T), wr: *Vector(T), wi: *Vector(T), A: Matrix(T)) !void {
    std.debug.assert(A.nrow() == A.ncol());

    std.debug.assert(T_mat.nrow() == A.nrow() and T_mat.ncol() == A.ncol());
    std.debug.assert(Z_mat.nrow() == A.nrow() and Z_mat.ncol() == A.ncol());

    std.debug.assert(wr.length() == A.nrow() and wi.length() == A.nrow());

    return geesSlice(T, T_mat.data, Z_mat.data, wr.data, wi.data, A.data);
}

/// Performs general matrix-matrix multiplication: C = alpha * op(A) * op(B) + beta * C (GEMM).
pub fn gemm(comptime T: type, C: anytype, A: anytype, B: anytype, alpha: T, beta: T, ta: bool, tb: bool) void {
    const MatA = if (@typeInfo(@TypeOf(A)) == .pointer) @typeInfo(@TypeOf(A)).pointer.child else @TypeOf(A);

    if (comptime isDualMatrix(MatA)) {
        gemm(T, &C.val, A.val, B.val, alpha, beta, ta, tb);
        gemm(T, &C.der, A.val, B.der, alpha, beta, ta, tb);

        gemm(T, &C.der, A.der, B.val, alpha, 1, ta, tb);

        return;
    }

    const m = if (ta) A.ncol() else A.nrow();
    const k = if (ta) A.nrow() else A.ncol();
    const n = if (tb) B.nrow() else B.ncol();

    const k2 = if (tb) B.ncol() else B.nrow();

    std.debug.assert(k == k2);

    std.debug.assert(C.nrow() == m);
    std.debug.assert(C.ncol() == n);

    gemmSlice(T, C.data, A.data, B.data, m, n, k, alpha, beta, ta, tb);
}

/// Performs general matrix-vector multiplication: y = alpha * op(A) * x + beta * y (GEMV).
pub fn gemv(comptime T: type, y: *Vector(T), A: Matrix(T), x: Vector(T), alpha: T, beta: T, ta: bool) void {
    if (ta) {
        std.debug.assert(A.nrow() == x.length());
        std.debug.assert(A.ncol() == y.length());
    }

    if (!ta) {
        std.debug.assert(A.ncol() == x.length());
        std.debug.assert(A.nrow() == y.length());
    }

    gemvSlice(T, y.data, A.data, x.data, A.nrow(), A.ncol(), alpha, beta, ta);
}

/// Performs a rank-1 outer product matrix update: A = alpha * x * y^T + A (GER operation).
pub fn geru(comptime T: type, A: *Matrix(T), x: Vector(T), y: Vector(T), alpha: T) void {
    std.debug.assert(A.nrow() == x.length());
    std.debug.assert(A.ncol() == y.length());

    geruSlice(T, A.data, x.data, y.data, A.nrow(), A.ncol(), alpha);
}

/// Computes the LU factorization of a square matrix with partial pivoting: P * A = L * U.
pub fn getrf(comptime T: type, A: *Matrix(T), ipiv: []i32) !void {
    std.debug.assert(A.nrow() == A.ncol());
    std.debug.assert(ipiv.len == A.nrow());

    try getrfSlice(T, A.data, ipiv);
}

/// Solves a system of linear equations A * X = B using precomputed LU factors from getrf.
pub fn getrs(comptime T: type, X: *Matrix(T), LU: Matrix(T), ipiv: []const i32, B: Matrix(T)) !void {
    std.debug.assert(LU.nrow() == LU.ncol());

    std.debug.assert(LU.nrow() == B.nrow());
    std.debug.assert(ipiv.len == LU.nrow());

    std.debug.assert(X.nrow() == B.nrow());
    std.debug.assert(X.ncol() == B.ncol());

    try getrsSlice(T, X.data, LU.data, ipiv, B.data);
}

/// Assembles the symmetric matrix function F = U diag(f(w_k, c)) U^T from an eigendecomposition A = U diag(w) U^T.
pub fn assembleMatrixFunction(comptime T: type, F: *Matrix(T), U: Matrix(T), W: Vector(T), comptime f: fn (T, T) T, c: T, gpa: Allocator) !void {
    const n = U.nrow();

    var U_scaled = try Matrix(T).init(n, n, gpa);
    defer U_scaled.deinit(gpa);

    for (0..n) |i| for (0..n) |k| {
        U_scaled.ptr(i, k).* = U.at(i, k) * f(W.at(k), c);
    };

    gemm(T, F, U_scaled, U, 1, 0, false, true);
}

/// Computes eigenvalues and eigenvectors of a real symmetric matrix via divide-and-conquer.
pub fn syevd(comptime T: type, W: *Vector(T), U: *Matrix(T), V: Matrix(T)) !void {
    std.debug.assert(V.ncol() == W.length());

    std.debug.assert(U.nrow() == V.nrow());
    std.debug.assert(U.ncol() == V.ncol());

    try syevdSlice(T, W.data, U.data, V.data);
}

/// Computes eigenvalues and eigenvectors for a batch of symmetric matrices.
pub fn syevdBatch(comptime T: type, W: *Matrix(T), U: *Matrix(T), V: Matrix(T)) !void {
    std.debug.assert(V.ncol() == W.ncol() * W.ncol());

    std.debug.assert(W.nrow() == V.nrow());
    std.debug.assert(U.nrow() == V.nrow());
    std.debug.assert(U.ncol() == V.ncol());

    for (0..V.nrow()) |i| {
        const Vi = V.rowSlice(i);
        const Wi = W.rowSlice(i);
        const Ui = U.rowSlice(i);

        try syevdSlice(T, Wi, Ui, Vi);
    }
}

/// Solves the generalized symmetric-definite eigenproblem: A * x = lambda * B * x.
pub fn sygvd(comptime T: type, W: *Vector(T), U: *Matrix(T), V: Matrix(T), B: *Matrix(T)) !void {
    std.debug.assert(V.ncol() == W.length());

    std.debug.assert(U.nrow() == V.nrow());
    std.debug.assert(U.ncol() == V.ncol());
    std.debug.assert(B.nrow() == V.nrow());
    std.debug.assert(B.ncol() == V.ncol());

    try sygvdSlice(T, W.data, U.data, V.data, B.data);
}

/// Diagonalizes the symmetric matrix A and returns the matrix function U diag(f(w_k, c)) U^T, such as A^{1/2} or A^{-1/2}.
pub fn symmetricMatrixFunction(comptime T: type, A: Matrix(T), comptime f: fn (T, T) T, c: T, gpa: Allocator) !Matrix(T) {
    const n = A.nrow();

    var W = try Vector(T).init(n, gpa);
    defer W.deinit(gpa);

    var U = try Matrix(T).init(n, n, gpa);
    defer U.deinit(gpa);

    try syevd(T, &W, &U, A);

    var F = try Matrix(T).init(n, n, gpa);
    errdefer F.deinit(gpa);

    try assembleMatrixFunction(T, &F, U, W, f, c, gpa);

    return F;
}

/// Returns the scalar map w -> 1/w for w above the cutoff and zero otherwise, the pseudoinverse kernel of a singular metric.
pub fn truncatedInv(comptime T: type) fn (T, T) T {
    return struct {
        fn f(w: T, cutoff: T) T {
            return if (w > cutoff) 1 / w else 0;
        }
    }.f;
}

/// Returns the scalar map w -> 1/sqrt(w) for w above the cutoff and zero otherwise, discarding linearly dependent metric directions.
pub fn truncatedInvSqrt(comptime T: type) fn (T, T) T {
    return struct {
        fn f(w: T, cutoff: T) T {
            return if (w > cutoff) 1 / @sqrt(w) else 0;
        }
    }.f;
}

/// Performs the AXPY operation (y = alpha * x + y) on contiguous slices using CBLAS daxpy or zaxpy.
fn axpySlice(comptime T: type, y: []T, x: []const T, alpha: T) void {
    std.debug.assert(x.len == y.len);

    ensureF64OrComplex(T, "axpy");

    if (comptime T == f64) {
        return cblas.cblas_daxpy(@intCast(x.len), alpha, x.ptr, 1, y.ptr, 1);
    }

    if (comptime isComplex(T)) {
        return cblas.cblas_zaxpy(@intCast(x.len), &alpha, x.ptr, 1, y.ptr, 1);
    }
}

/// Validates that numeric scalar type is either 64-bit real floating-point or complex double precision.
fn ensureF64OrComplex(comptime T: type, comptime op: []const u8) void {
    if (comptime isDual(T)) {
        @compileError("OPERATION '" ++ op ++ "' DOES NOT SUPPORT DUAL NUMBERS");
    }

    if (comptime T != f64 and !isComplex(T)) {
        @compileError("OPERATION '" ++ op ++ "' ONLY SUPPORTS F64 OR COMPLEX(F64), FOUND TYPE '" ++ @typeName(T) ++ "' INSTEAD");
    }

    if (comptime isComplex(T) and primType(T) != f64) {
        @compileError("OPERATION '" ++ op ++ "' COMPLEX OPERATIONS REQUIRE F64, FOUND TYPE '" ++ @typeName(T) ++ "' INSTEAD");
    }
}

/// Computes the real Schur decomposition on contiguous slices using LAPACKE dgees.
fn geesSlice(comptime T: type, T_out: []T, Z_out: []T, wr: []T, wi: []T, A_in: []const T) !void {
    std.debug.assert(A_in.len == T_out.len and A_in.len == Z_out.len);

    std.debug.assert(wr.len == wi.len and wr.len * wr.len == A_in.len);

    ensureF64(T, "gees");

    if (wr.len == 0) return;

    const n: i32 = @intCast(wr.len);

    @memcpy(T_out, A_in);

    var sdim: i32 = 0;

    const info = lapacke.LAPACKE_dgees(lapacke.LAPACK_ROW_MAJOR, 'V', 'N', null, n, T_out.ptr, n, &sdim, wr.ptr, wi.ptr, Z_out.ptr, n);

    if (info != 0) return error.LapackError;
}

/// Performs general matrix-matrix multiplication on raw contiguous slices using CBLAS dgemm.
fn gemmSlice(comptime T: type, C: []T, A: []const T, B: []const T, m: usize, n: usize, k: usize, alpha: T, beta: T, ta: bool, tb: bool) void {
    std.debug.assert(A.len == m * k);
    std.debug.assert(B.len == k * n);
    std.debug.assert(C.len == m * n);

    if (m == 0 or n == 0) return;

    if (k == 0) {
        for (C) |*c| c.* = if (beta == 0) 0 else c.* * beta;

        return;
    }

    ensureF64(T, "gemm");

    const at: c_uint = if (ta) @intCast(cblas.CblasTrans) else @intCast(cblas.CblasNoTrans);
    const bt: c_uint = if (tb) @intCast(cblas.CblasTrans) else @intCast(cblas.CblasNoTrans);

    const mi: i32 = @intCast(m);
    const ni: i32 = @intCast(n);
    const ki: i32 = @intCast(k);

    const Ap: [*]const f64 = @ptrCast(A.ptr);
    const Bp: [*]const f64 = @ptrCast(B.ptr);

    const Cp: [*]f64 = @ptrCast(C.ptr);

    const ldai: i32 = @intCast(if (ta) m else k);
    const ldbi: i32 = @intCast(if (tb) k else n);

    const ldci: i32 = @intCast(n);

    cblas.cblas_dgemm(cblas.CblasRowMajor, at, bt, mi, ni, ki, alpha, Ap, ldai, Bp, ldbi, beta, Cp, ldci);
}

/// Performs general matrix-vector multiplication on raw slices using CBLAS dgemv.
fn gemvSlice(comptime T: type, y: []T, A: []const T, x: []const T, m: usize, n: usize, alpha: T, beta: T, ta: bool) void {
    ensureF64(T, "gemv");

    const out_len, const in_len = if (ta) .{ n, m } else .{ m, n };

    if (out_len == 0) return;

    if (in_len == 0) {
        for (y[0..out_len]) |*v| v.* = if (beta == 0) 0 else v.* * beta;

        return;
    }

    const trans: c_uint = if (ta) @intCast(cblas.CblasTrans) else @intCast(cblas.CblasNoTrans);

    const mi: i32 = @intCast(m);
    const ni: i32 = @intCast(n);

    cblas.cblas_dgemv(cblas.CblasRowMajor, trans, mi, ni, alpha, A.ptr, ni, x.ptr, 1, beta, y.ptr, 1);
}

/// Performs a rank-1 outer product update on a row-major matrix slice using CBLAS dger or zgeru.
fn geruSlice(comptime T: type, A: []T, x: []const T, y: []const T, m: usize, n: usize, alpha: T) void {
    std.debug.assert(A.len == m * n);
    std.debug.assert(x.len == m);
    std.debug.assert(y.len == n);

    ensureF64OrComplex(T, "geru");

    if (m == 0 or n == 0) return;

    const mi: i32 = @intCast(m);
    const ni: i32 = @intCast(n);

    if (comptime T == f64) {
        cblas.cblas_dger(cblas.CblasRowMajor, mi, ni, alpha, x.ptr, 1, y.ptr, 1, A.ptr, ni);
    }

    if (comptime isComplex(T)) {
        cblas.cblas_zgeru(cblas.CblasRowMajor, mi, ni, &alpha, x.ptr, 1, y.ptr, 1, A.ptr, ni);
    }
}

/// Computes the LU factorization of a matrix slice using LAPACKE dgetrf.
fn getrfSlice(comptime T: type, A: []T, ipiv: []i32) !void {
    std.debug.assert(ipiv.len * ipiv.len == A.len);

    ensureF64(T, "getrf");

    if (ipiv.len == 0) return;

    const n: i32 = @intCast(std.math.sqrt(A.len));

    const info = lapacke.LAPACKE_dgetrf(lapacke.LAPACK_ROW_MAJOR, n, n, A.ptr, n, ipiv.ptr);

    if (info != 0) return error.LapackError;
}

/// Solves a system of linear equations on slices using precomputed LU factors via LAPACKE dgetrs.
fn getrsSlice(comptime T: type, X: []T, LU: []const T, ipiv: []const i32, B: []const T) !void {
    std.debug.assert(ipiv.len * ipiv.len == LU.len);

    ensureF64(T, "getrs");

    if (ipiv.len == 0 or B.len == 0) return;

    const n: i32 = @intCast(std.math.sqrt(LU.len));
    const nofrhs: i32 = @intCast(B.len / ipiv.len);

    if (X.ptr != B.ptr) @memcpy(X[0..B.len], B);

    const info = lapacke.LAPACKE_dgetrs(lapacke.LAPACK_ROW_MAJOR, 'N', n, nofrhs, LU.ptr, n, ipiv.ptr, X.ptr, nofrhs);

    if (info != 0) return error.LapackError;
}

/// Solves the symmetric eigenvalue problem on contiguous slices using LAPACKE dsyevd.
fn syevdSlice(comptime T: type, W: []T, U: []T, V: []T) !void {
    std.debug.assert(V.len == W.len * W.len);
    std.debug.assert(U.len == W.len * W.len);

    ensureF64(T, "syevd");

    if (W.len == 0) return;

    if (W.len == 1) {
        W[0], U[0] = .{ V[0], 1 };

        return;
    }

    if (W.len == 2) {
        const A, const B, const C = .{ V[0], V[1], V[3] };

        const theta = 0.5 * std.math.atan2(B, 0.5 * (A - C));

        const c = @cos(theta);
        const s = @sin(theta);

        W[0] = A * s * s - 2 * B * c * s + C * c * c;
        W[1] = A * c * c + 2 * B * c * s + C * s * s;

        U[0], U[1], U[2], U[3] = .{ -s, c, c, s };

        return;
    }

    const n: i32 = @intCast(W.len);

    if (U.ptr != V.ptr) @memcpy(U, V);

    const info = lapacke.LAPACKE_dsyevd(lapacke.LAPACK_ROW_MAJOR, 'V', 'U', n, U.ptr, n, W.ptr);

    if (info != 0) return error.LapackError;
}

/// Solves the generalized symmetric-definite eigenproblem on raw slices using LAPACKE dsygvd.
fn sygvdSlice(comptime T: type, W: []T, U: []T, V: []T, B: []T) !void {
    std.debug.assert(V.len == W.len * W.len);
    std.debug.assert(U.len == W.len * W.len);
    std.debug.assert(B.len == W.len * W.len);

    ensureF64(T, "sygvd");

    if (W.len == 0) return;

    const n: i32 = @intCast(W.len);

    if (U.ptr != V.ptr) @memcpy(U, V);

    const info = lapacke.LAPACKE_dsygvd(lapacke.LAPACK_ROW_MAJOR, 1, 'V', 'U', n, U.ptr, n, B.ptr, n, W.ptr);

    if (info != 0) return error.LapackError;
}
