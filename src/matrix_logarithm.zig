//! Skew-symmetric matrix logarithm of orthogonal matrices using real Schur decomposition.

const std = @import("std");

const Matrix = @import("tensor.zig").Matrix;
const Vector = @import("tensor.zig").Vector;

const ensureF64 = @import("linear_algebra.zig").ensureF64;
const gees = @import("linear_algebra.zig").gees;
const gemm = @import("linear_algebra.zig").gemm;

/// Computes the skew-symmetric logarithm of an orthogonal matrix using caller-provided workspace memory.
pub fn logmOrthogonalWithWorkspace(comptime T: type, L: *Matrix(T), A: Matrix(T), work: []T) !void {
    std.debug.assert(A.nrow() == A.ncol());

    std.debug.assert(L.nrow() == A.nrow() and L.ncol() == A.ncol());

    std.debug.assert(work.len >= logmWorkspaceSize(A.nrow()));

    return logmSliceWithWorkspace(T, L.data, A.data, work);
}

/// Computes the required workspace slice length for real Schur matrix logarithm evaluations.
pub fn logmWorkspaceSize(n: usize) usize {
    return if (n <= 2) 0 else 2 * n * n + 2 * n;
}

/// Computes the orthogonal matrix logarithm on contiguous slices, where every Schur block is a pure rotation by its angle.
fn logmSliceWithWorkspace(comptime T: type, L: []T, A: []const T, work: []T) !void {
    ensureF64(T, "logmOrthogonal");

    const n = std.math.sqrt(A.len);

    std.debug.assert(A.len == n * n and L.len == n * n);

    if (n == 0) return;

    if (n == 1) {
        if (A[0] < 0) return reflectionError();

        L[0] = 0;

        return;
    }

    if (n == 2) {
        if (A[0] * A[3] - A[1] * A[2] < 0) return reflectionError();

        const theta = blockAngle(T, A[0], A[1], A[2], A[3]);

        L[0], L[1], L[2], L[3] = .{ 0, -theta, theta, 0 };

        return;
    }

    std.debug.assert(work.len >= 2 * n * n + 2 * n);

    const nn = n * n;

    const T_slice, const Z_slice = .{ work[0..nn], work[nn .. 2 * nn] };

    const wr = work[2 * nn + 0 .. 2 * nn + 1 * n];
    const wi = work[2 * nn + n .. 2 * nn + 2 * n];

    var T_mat = Matrix(T){ .data = T_slice, .shape = .{ n, n } };
    var Z_mat = Matrix(T){ .data = Z_slice, .shape = .{ n, n } };

    var wr_vec = Vector(T){ .data = wr, .shape = .{n} };
    var wi_vec = Vector(T){ .data = wi, .shape = .{n} };

    const A_mat = Matrix(T){ .data = @constCast(A), .shape = .{ n, n } };

    try gees(T, &T_mat, &Z_mat, &wr_vec, &wi_vec, A_mat);

    var k: usize, var unpaired: ?usize = .{ 0, null };

    while (k < n) {
        if (wi[k] == 0) {
            const negative = T_slice[k * n + k] < 0;

            @memset(T_slice[k * n .. (k + 1) * n], 0);

            const m = unpaired;

            if (negative and m != null) {
                T_slice[m.? * n + k], T_slice[k * n + m.?], unpaired = .{ -std.math.pi, std.math.pi, null };
            }

            if (negative and m == null) {
                unpaired = k;
            }

            k += 1;

            continue;
        }

        const idx0, const idx1 = .{ k * n + k, (k + 1) * n + k };

        const theta = blockAngle(T, T_slice[idx0], T_slice[idx0 + 1], T_slice[idx1], T_slice[idx1 + 1]);

        @memset(T_slice[k * n .. (k + 2) * n], 0);

        T_slice[idx0 + 1], T_slice[idx1] = .{ -theta, theta };

        k += 2;
    }

    if (unpaired != null) return reflectionError();

    var L_mat = Matrix(T){ .data = L, .shape = .{ n, n } };

    gemm(T, &L_mat, Z_mat, T_mat, 1, 0, false, false);

    gemm(T, &T_mat, L_mat, Z_mat, 1, 0, false, true);

    for (0..n) |i| {
        L[i * n + i] = 0;

        for (i + 1..n) |j| {
            const val = 0.5 * (T_slice[i * n + j] - T_slice[j * n + i]);

            L[i * n + j], L[j * n + i] = .{ val, -val };
        }
    }
}

/// Computes the rotation angle of a 2x2 real Schur block of an orthogonal matrix.
fn blockAngle(comptime T: type, a: T, b: T, c: T, d: T) T {
    return std.math.atan2(c - b, a + d);
}

/// Logs and returns the error raised for an orthogonal matrix with determinant -1, which has no real logarithm.
fn reflectionError() error{InvalidInput} {
    std.log.err("ORTHOGONAL MATRIX HAS AN ODD NUMBER OF '-1' EIGENVALUES AND NO REAL LOGARITHM, ITS DETERMINANT MUST BE +1", .{});

    return error.InvalidInput;
}
