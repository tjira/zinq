//! Tests of the eigenvalue decomposition: analytic spectra, reconstruction of the matrix, precision, and written files.

const std = @import("std");
const zinq = @import("zinq");

const Matrix = zinq.tensor.Matrix(f64);

const gpa = std.testing.allocator;

const Files = @import("../support.zig").Files;

const solveTensor = @import("../support.zig").solveTensor;

/// Largest accepted deviation of quantities that are equal in exact arithmetic.
const TOLERANCE = 1e-14;

/// Largest accepted deviation in single precision from quantities in double precision.
const SINGLE_TOLERANCE = 7e-6;

/// Dimension of the diagonalized matrices.
const N = 50;

// The eigenvalues are 2 cos(k pi / (N + 1)) and the eigenvectors the standing waves sqrt(2 / (N + 1)) sin(i k pi / (N + 1)).
test "Eigenvalues and Eigenvectors of a Chain Match the Analytic Standing Waves" {
    var chain = try Matrix.initZero(N, N, gpa);
    defer chain.deinit(gpa);

    for (1..N) |i| {
        chain.ptr(i, i - 1).*, chain.ptr(i - 1, i).* = .{ 1, 1 };
    }

    var res = try diagonalize(chain);
    defer res.deinit(gpa);

    for (0..N) |j| {
        const angle = std.math.pi * @as(f64, @floatFromInt(N - j)) / (N + 1);

        try std.testing.expectApproxEqAbs(2 * @cos(angle), res.tensors[0].at(j, 0), TOLERANCE);

        const sign = std.math.sign(res.tensors[1].at(0, j));

        for (0..N) |i| {
            const wave = @sqrt(2.0 / (N + 1.0)) * @sin(angle * @as(f64, @floatFromInt(i + 1)));

            try std.testing.expectApproxEqAbs(wave, sign * res.tensors[1].at(i, j), TOLERANCE);
        }
    }
}

// One eigenvalue is N and all the others are zero, so their eigenvectors are not unique.
test "Degenerate Eigenvectors Are Orthonormal and Reproduce the Matrix" {
    var ones = try Matrix.init(N, N, gpa);
    defer ones.deinit(gpa);

    ones.fill(1);

    var res = try diagonalize(ones);
    defer res.deinit(gpa);

    for (0..N) |j| try std.testing.expectApproxEqAbs(if (j == N - 1) @as(f64, N) else 0, res.tensors[0].at(j, 0), TOLERANCE);

    try expectDecomposition(ones, res);
}

// Orthonormal eigenvectors that reproduce the matrix define the decomposition completely.
test "Eigenvalues and Eigenvectors of a Random Symmetric Matrix Reproduce It with One and Several Threads" {
    const source = zinq.tensor.RandomOptions{ .shape = .{ N, N }, .seed = 1, .symmetric = true };

    var random = try solveTensor(f64, .{ .random = source });
    defer random.deinit(gpa);

    for ([_]u32{ 1, 4 }) |nthreads| {
        var res = try solveTensor(f64, .{ .eig = .{ .matrix = .{ .random = source }, .nthreads = nthreads } });
        defer res.deinit(gpa);

        for (1..N) |j| try std.testing.expect(res.tensors[0].at(j - 1, 0) < res.tensors[0].at(j, 0));

        try expectDecomposition(random.tensors[0], res);
    }
}

// The files hold 14 decimals and the eigenvalues as a single column.
test "Written Files Hold the Returned Decomposition and Single Precision Gives the Same Eigenvalues" {
    var files = Files.init();
    defer files.deinit();

    var paths: [3][]const u8 = undefined;

    for (&paths, [_][]const u8{ "0", "1", "2" }) |*path, name| path.* = try files.path(name);

    const source = zinq.tensor.RandomOptions{ .shape = .{ N, N }, .seed = 1, .symmetric = true, .write = .{ .matrix = paths[0] } };

    var random = try solveTensor(f64, .{ .random = source });
    defer random.deinit(gpa);

    const opt = zinq.tensor.EigOptions{
        .matrix = .{ .file = paths[0] },
        .write = .{ .eigenvalues = paths[1], .eigenvectors = paths[2] },
    };

    var double = try solveTensor(f64, .{ .eig = opt });
    defer double.deinit(gpa);

    for (double.tensors, paths[1..]) |expected, path| try files.expectTensor(expected, path, TOLERANCE);

    var single = try solveTensor(f32, .{ .eig = .{ .matrix = .{ .file = paths[0] } } });
    defer single.deinit(gpa);

    for (double.tensors[0].data, single.tensors[0].data) |a, b| try std.testing.expectApproxEqAbs(a, b, SINGLE_TOLERANCE);
}

/// Diagonalizes a matrix given by its elements, which are integers here, so their file is exact.
fn diagonalize(A: Matrix) !zinq.tensor.Result(f64) {
    var files = Files.init();
    defer files.deinit();

    const path = try files.path("A.mat");

    try zinq.read_write.writeMatrix(f64, std.testing.io, path, A);

    return try solveTensor(f64, .{ .eig = .{ .matrix = .{ .file = path } } });
}

/// Expects orthonormal columns of eigenvectors that together with the eigenvalues reproduce the matrix.
fn expectDecomposition(A: Matrix, res: zinq.tensor.Result(f64)) !void {
    const W, const U = .{ res.tensors[0], res.tensors[1] };

    for (0..N) |i| for (0..N) |j| {
        var overlap: f64, var element: f64 = .{ 0, 0 };

        for (0..N) |k| {
            overlap += U.at(k, i) * U.at(k, j);

            element += U.at(i, k) * W.at(k, 0) * U.at(j, k);
        }

        try std.testing.expectApproxEqAbs(if (i == j) @as(f64, 1) else 0, overlap, TOLERANCE);

        try std.testing.expectApproxEqAbs(A.at(i, j), element, TOLERANCE);
    };
}
