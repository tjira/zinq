//! Tests of the matrix multiplication: direct summation for all transpositions, precision, threads, and written files.

const std = @import("std");
const zinq = @import("zinq");

const Matrix = zinq.tensor.Matrix(f64);

const gpa = std.testing.allocator;

const tmpPath = @import("../support.zig").tmpPath;

/// Largest accepted deviation of quantities that are equal in exact arithmetic.
const TOLERANCE = 7e-15;

/// Largest accepted deviation of the elements of a large product, which reach several hundreds.
const LARGE_TOLERANCE = 8e-14;

/// Largest accepted deviation in single precision from a product in double precision.
const SINGLE_TOLERANCE = 1.1e-6;

// Compares the product of random matrices with the direct sum over the inner index for all four combinations of transposed factors and with a scalar factor. The product has 7 rows, 13 columns, and 11 terms in every sum, and every shape is different, so a missing transposition would fail or give another matrix.
test "Products of Rectangular Matrices Equal the Direct Summation for All Transpositions" {
    for ([_]bool{ false, true }) |trans_a| for ([_]bool{ false, true }) |trans_b| {
        const a = zinq.tensor.RandomOptions{ .shape = if (trans_a) .{ 11, 7 } else .{ 7, 11 }, .seed = 1 };

        const b = zinq.tensor.RandomOptions{ .shape = if (trans_b) .{ 13, 11 } else .{ 11, 13 }, .seed = 2 };

        var A = try run(f64, .{ .random = a });
        defer A.deinit(gpa);

        var B = try run(f64, .{ .random = b });
        defer B.deinit(gpa);

        var C = try run(f64, .{ .matmul = .{
            .a = .{ .random = a },
            .b = .{ .random = b },

            .alpha = -0.7,

            .trans_a = trans_a,
            .trans_b = trans_b,
        } });

        defer C.deinit(gpa);

        try std.testing.expectEqual([2]usize{ 7, 13 }, C.tensors[0].shape);

        for (0..7) |i| for (0..13) |j| {
            var sum: f64 = 0;

            for (0..11) |k| sum += element(A.tensors[0], i, k, trans_a) * element(B.tensors[0], k, j, trans_b);

            try std.testing.expectApproxEqAbs(-0.7 * sum, C.tensors[0].at(i, j), TOLERANCE);
        };
    };
}

// Multiplies a random matrix by its transpose. The product must be symmetric, its trace must be the sum of the squares of all elements, and it must not depend on the number of threads. The matrix is large enough to be divided into blocks and between the threads.
test "Product of a Matrix with Its Transpose Is Symmetric and Independent of the Number of Threads" {
    const source = zinq.tensor.MatrixSource{ .random = .{ .shape = .{ 200, 300 }, .seed = 1 } };

    var A = try run(f64, .{ .random = source.random });
    defer A.deinit(gpa);

    var squares: f64 = 0;

    for (A.tensors[0].data) |x| squares += x * x;

    var products: [2]zinq.tensor.Result(f64) = undefined;

    for (&products, [_]u32{ 1, 4 }) |*product, nthreads| {
        product.* = try run(f64, .{ .matmul = .{ .a = source, .b = source, .trans_b = true, .nthreads = nthreads } });
    }

    defer for (&products) |*product| product.deinit(gpa);

    for (0..200) |i| for (0..200) |j| {
        try std.testing.expectApproxEqAbs(products[0].tensors[0].at(j, i), products[0].tensors[0].at(i, j), LARGE_TOLERANCE);

        try std.testing.expectApproxEqAbs(products[0].tensors[0].at(i, j), products[1].tensors[0].at(i, j), LARGE_TOLERANCE);
    };

    try std.testing.expectApproxEqAbs(1, products[0].tensors[0].trace() / squares, TOLERANCE);
}

// Writes the factors and the product to files and multiplies the factors read from the files in both precisions. The written product must be the returned one with 14 decimals, and the single-precision product must agree up to its rounding errors.
test "Product of Matrices from Files Is Written Correctly and Agrees in Single Precision" {
    var tmp = std.testing.tmpDir(.{});
    defer tmp.cleanup();

    var arena = std.heap.ArenaAllocator.init(gpa);
    defer arena.deinit();

    var paths: [3][]const u8 = undefined;

    for (&paths, [_][]const u8{ "0", "1", "2" }) |*path, name| path.* = try tmpPath(tmp, name, arena.allocator());

    for (paths[0..2], [_][2]usize{ .{ 9, 20 }, .{ 20, 5 } }, 1..) |path, shape, seed| {
        var factor = try run(f64, .{ .random = .{ .shape = shape, .seed = seed, .write = .{ .matrix = path } } });
        factor.deinit(gpa);
    }

    var opt = zinq.tensor.MatmulOptions{ .a = .{ .file = paths[0] }, .b = .{ .file = paths[1] }, .write = .{ .product = paths[2] } };

    var double = try run(f64, .{ .matmul = opt });
    defer double.deinit(gpa);

    const written = try zinq.read_write.readMatrix(f64, std.testing.io, paths[2], arena.allocator());

    try std.testing.expectEqual(double.tensors[0].shape, written.shape);

    opt.write = .{};

    var single = try run(f32, .{ .matmul = opt });
    defer single.deinit(gpa);

    for (double.tensors[0].data, written.data, single.tensors[0].data) |expected, a, b| {
        try std.testing.expectApproxEqAbs(expected, a, TOLERANCE);
        try std.testing.expectApproxEqAbs(expected, b, SINGLE_TOLERANCE);
    }
}

/// Returns an element of a matrix or of its transpose.
fn element(A: Matrix, i: usize, j: usize, transposed: bool) f64 {
    return if (transposed) A.at(j, i) else A.at(i, j);
}

/// Runs a tensor operation in the given precision.
fn run(comptime T: type, operation: zinq.tensor.Operation) !zinq.tensor.Result(T) {
    return try zinq.tensor.run(T, std.testing.io, .{ .operation = operation }, false, gpa);
}
