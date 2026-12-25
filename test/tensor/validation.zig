//! Tests that inconsistent tensor operations and damaged files are rejected with the message naming their cause.

const std = @import("std");
const zinq = @import("zinq");

const gpa = std.testing.allocator;

/// Random matrix with more columns than rows.
const wide = zinq.tensor.RandomOptions{ .shape = .{ 2, 3 }, .seed = 1 };

/// Operation that reads a file as a square matrix or as a tensor of real or complex numbers.
const Reader = enum { eig, format, format_complex };

// Rejects a decomposition and a symmetrization of matrices with different numbers of rows and columns and a product of matrices whose inner dimensions differ. The inner dimensions depend on the transpositions, so a product that is valid without them must be rejected with them, and the message must name the dimensions after the transposition.
test "Matrices with Unsuitable Shapes Are Rejected" {
    try expectRejected(.{ .eig = .{ .matrix = .{ .random = wide } } }, "EIGENVALUE DECOMPOSITION REQUIRES A SQUARE MATRIX");

    var opt = wide;

    opt.symmetric = true;

    try expectRejected(.{ .random = opt }, "SYMMETRIC MATRIX GENERATION REQUIRES A SQUARE MATRIX");

    const factors = .{ zinq.tensor.MatrixSource{ .random = wide }, zinq.tensor.MatrixSource{ .random = .{ .shape = .{ 3, 4 } } } };

    const plain = "INNER MATRIX DIMENSIONS 3 AND 2 DO NOT MATCH FOR MULTIPLICATION";

    try expectRejected(.{ .matmul = .{ .a = factors[0], .b = factors[0] } }, plain);

    const transposed = "INNER MATRIX DIMENSIONS 2 AND 4 DO NOT MATCH FOR MULTIPLICATION";

    try expectRejected(.{ .matmul = .{ .a = factors[0], .b = factors[1], .trans_a = true, .trans_b = true } }, transposed);
}

// Diagonalizes a matrix whose opposite elements differ by a relative rounding error of 1e-8, which must be accepted, and rejects one where they differ by 1e-4, one with exchanged signs, and one with an element that is not a number. The algorithm reads only one half of the matrix, so it would return the eigenvalues of another matrix without any warning. The message must name the first pair of different elements.
test "Eigenvalue Decomposition of a Non-Symmetric Matrix Is Rejected" {
    try diagonalize("3 3\n1 2 3\n2.00000002 4 5\n3 5 6\n");

    const first = "EIGENVALUE DECOMPOSITION REQUIRES A SYMMETRIC MATRIX BUT ELEMENT (1, 2) DIFFERS FROM ELEMENT (2, 1)";

    try expectFileRejected("2 2\n0 1\n-1 0\n", .eig, first);

    try expectFileRejected("2 2\n1 nan\nnan 1\n", .eig, first);

    const last = "EIGENVALUE DECOMPOSITION REQUIRES A SYMMETRIC MATRIX BUT ELEMENT (2, 3) DIFFERS FROM ELEMENT (3, 2)";

    try expectFileRejected("3 3\n1 2 3\n2 4 5\n3 5.0006 6\n", .eig, last);

    try expectRejected(.{ .eig = .{ .matrix = .{ .random = .{ .shape = .{ 2, 2 }, .seed = 1 } } } }, first);
}

// Rejects zero threads, which could not do any work, in both operations that use several threads.
test "Zero Threads Are Rejected" {
    const source = zinq.tensor.MatrixSource{ .random = .{ .shape = .{ 2, 2 } } };

    try expectRejected(.{ .eig = .{ .matrix = source, .nthreads = 0 } }, "THREAD COUNT MUST BE GREATER THAN 0");

    try expectRejected(.{ .matmul = .{ .a = source, .b = source, .nthreads = 0 } }, "THREAD COUNT MUST BE GREATER THAN 0");
}

// Rejects files whose first line is not a shape or whose numbers do not fit to it. The message must name the file and the number of values that were found or expected, so that the user can correct the file. A tensor of rank three must not be used where a matrix is needed, and a result that cannot be written must be reported.
test "Missing, Damaged, and Unsuitable Files Are Rejected" {
    try expectFileRejected("\n1 2\n", .format, "FIRST LINE OF THE '{s}' FILE MUST CONSIST OF THE TENSOR DIMENSIONS");

    try expectFileRejected("2 x\n1 2\n", .format, "FIRST LINE OF THE '{s}' FILE MUST CONSIST OF 2 TENSOR DIMENSIONS");

    try expectFileRejected("1 1 1 1 1 1\n1\n", .format, "TENSOR OF RANK 6 IS NOT SUPPORTED, THE RANK MUST BE BETWEEN 1 AND 5");

    try expectFileRejected("2 2\n1 2 3\n", .format, "FILE '{s}' HOLDS 3 INSTEAD OF THE 4 NUMBERS GIVEN BY ITS DIMENSIONS");

    try expectFileRejected("2 2\n1 2 3 4\n", .format_complex, "FILE '{s}' HOLDS 4 INSTEAD OF THE 8 NUMBERS GIVEN BY ITS DIMENSIONS");

    try expectFileRejected("2 2\n1 2 3 4 5\n", .format, "FILE '{s}' HOLDS MORE THAN THE 4 NUMBERS GIVEN BY ITS DIMENSIONS");

    try expectFileRejected("2 2\n1 2 y 4\n", .format, "VALUE 'y' IN THE '{s}' FILE IS NOT A NUMBER");

    try expectRejected(.{ .format = .{ .matrix = "missing.mat" } }, "FILE 'missing.mat' COULD NOT BE READ");

    try expectFileRejected("1 1 1\n1\n", .eig, "FIRST LINE OF THE '{s}' FILE MUST CONSIST OF 2 TENSOR DIMENSIONS");

    var opt = wide;

    opt.write.matrix = "missing/A.mat";

    try expectRejected(.{ .random = opt }, "FILE 'missing/A.mat' COULD NOT BE CREATED");
}

/// Diagonalizes a matrix given by the text of its file.
fn diagonalize(text: []const u8) !void {
    var tmp = std.testing.tmpDir(.{});
    defer tmp.cleanup();

    try tmp.dir.writeFile(std.testing.io, .{ .sub_path = "A.mat", .data = text });

    const path = try std.fmt.allocPrint(gpa, ".zig-cache/tmp/{s}/A.mat", .{tmp.sub_path});
    defer gpa.free(path);

    const operation = zinq.tensor.Operation{ .eig = .{ .matrix = .{ .file = path } } };

    var res = try zinq.tensor.run(f64, std.testing.io, .{ .operation = operation }, false, gpa);
    res.deinit(gpa);
}

/// Expects a file with the given text to be rejected with the message, in which its path is inserted.
fn expectFileRejected(text: []const u8, reader: Reader, message: []const u8) !void {
    var tmp = std.testing.tmpDir(.{});
    defer tmp.cleanup();

    try tmp.dir.writeFile(std.testing.io, .{ .sub_path = "A.mat", .data = text });

    const path = try std.fmt.allocPrint(gpa, ".zig-cache/tmp/{s}/A.mat", .{tmp.sub_path});
    defer gpa.free(path);

    const expected = try std.mem.replaceOwned(u8, gpa, message, "{s}", path);
    defer gpa.free(expected);

    try expectRejected(switch (reader) {
        .eig => .{ .eig = .{ .matrix = .{ .file = path } } },
        .format, .format_complex => .{ .format = .{ .matrix = path, .complex = reader == .format_complex } },
    }, expected);
}

/// Expects a tensor operation to fail with exactly the given message.
fn expectRejected(operation: zinq.tensor.Operation, message: []const u8) !void {
    var buffer: [512]u8 = undefined;

    var writer = std.Io.Writer.fixed(&buffer);

    zinq.read_write.log_capture = &writer;
    defer zinq.read_write.log_capture = null;

    var res = zinq.tensor.run(f64, std.testing.io, .{ .operation = operation }, false, gpa) catch {
        return try std.testing.expectEqualStrings(message, writer.buffered());
    };

    res.deinit(gpa);

    return error.TestUnexpectedResult;
}
