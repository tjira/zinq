//! Tests that inconsistent tensor operations and damaged files are rejected with the message naming their cause.

const std = @import("std");
const zinq = @import("zinq");

const gpa = std.testing.allocator;

const Files = @import("../support.zig").Files;
const expectError = @import("../support.zig").expectError;
const expectFileRejections = @import("../support.zig").expectFileRejections;
const solveTensor = @import("../support.zig").solveTensor;

/// Operation that reads a file as a square matrix or as a tensor of real or complex numbers.
const Reader = enum { eig, format, format_complex };

// The inner dimensions must be compared after the transposition.
test "Matrices with Unsuitable Shapes Are Rejected" {
    const wide = zinq.tensor.MatrixSource{ .random = .{ .shape = .{ 2, 3 } } };

    const long = zinq.tensor.MatrixSource{ .random = .{ .shape = .{ 3, 4 } } };

    try expectFailures(&.{
        .{ "EIGENVALUE DECOMPOSITION REQUIRES A SQUARE MATRIX", .{ .eig = .{ .matrix = wide } } },
        .{ "SYMMETRIC MATRIX GENERA", .{ .random = .{ .shape = .{ 2, 3 }, .symmetric = true } } },
        .{ "INNER MATRIX DIMENSIONS 3 AND 2 DO NOT M", .{ .matmul = .{ .a = wide, .b = wide } } },

        .{ "INNER MATRIX DIMENSIONS 2 AND 4 DO NOT MATCH FOR", .{ .matmul = .{ .a = wide, .b = long, .trans_a = true, .trans_b = true } } },
    });
}

// The algorithm reads only one half of the matrix, so it would return the eigenvalues of another one without a warning.
test "Eigenvalue Decomposition of a Non-Symmetric Matrix Is Rejected" {
    const random = zinq.tensor.MatrixSource{ .random = .{ .shape = .{ 2, 2 }, .seed = 1 } };

    try diagonalize("3 3\n1 2 3\n2.00000002 4 5\n3 5 6\n");

    try expectFileRejections(readFile, .{
        .{ "EIGENVALUE DECOMPOSITION REQUIRES A SYMMETRIC MATRIX BUT ELEMENT (1, 2) DIFFERS FROM ELEMENT (2, 1", "2 2\n0 1\n-1 0\n", .eig },
        .{ "EIGENVALUE DECOMPOSITION REQUIRES A SYMMETRIC MATRIX BUT ELEMENT (1, 2) DIFFERS FROM ELEMENT (2", "2 2\n1 nan\nnan 1\n", .eig },
        .{ "EIGENVALUE DECOMPOSITION REQUIRES A SYMMETRIC MATRIX BUT ELEMENT (2, 3) DIFFERS FRO", "3 3\n1 2 3\n2 4 5\n3 5.0006 6\n", .eig },
    });

    try expectFailures(&.{
        .{ "EIGENVALUE DECOMPOSITION REQUIRES A SYMMETRIC MATRIX BUT ELEMENT (1, 2) DIFFERS FROM ELEM", .{ .eig = .{ .matrix = random } } },
    });
}

// Zero threads could not do any work.
test "Zero Threads Are Rejected" {
    const square = zinq.tensor.MatrixSource{ .random = .{ .shape = .{ 2, 2 } } };

    try expectFailures(&.{
        .{ "THREAD COUNT MUST BE GREATER THAN 0", .{ .eig = .{ .matrix = square, .nthreads = 0 } } },
        .{ "THREAD COUNT MUST BE GRE", .{ .matmul = .{ .a = square, .b = square, .nthreads = 0 } } },
    });
}

// The message must name the file and the numbers that were found, so that the user can correct it.
test "Missing, Damaged, and Unsuitable Files Are Rejected" {
    try expectFileRejections(readFile, .{
        .{ "FIRST LINE OF THE '{s}' FILE MUST CONSIST OF THE T", "\n1 2\n", .format },
        .{ "FIRST LINE OF THE '{s}' FILE MUST CONSIST OF 2 ", "2 x\n1 2\n", .format },
        .{ "TENSOR OF RANK 6 IS NOT SUPPORTED, THE RA", "1 1 1 1 1 1\n1\n", .format },
        .{ "FILE '{s}' HOLDS 3 INSTEAD OF THE 4 NUMBERS G", "2 2\n1 2 3\n", .format },
        .{ "FILE '{s}' HOLDS 4 INSTEAD OF THE 8", "2 2\n1 2 3 4\n", .format_complex },
        .{ "FILE '{s}' HOLDS MORE THAN THE 4 NUMBERS ", "2 2\n1 2 3 4 5\n", .format },
        .{ "VALUE 'y' IN THE '{s}' FILE IS NOT A NUMBER", "2 2\n1 2 y 4\n", .format },
        .{ "FIRST LINE OF THE '{s}' FILE MUST CONSIST OF 2 TEN", "1 1 1\n1\n", .eig },
    });

    try expectFailures(&.{
        .{ "FILE 'missing.mat' COULD NOT BE READ", .{ .format = .{ .matrix = "missing.mat" } } },

        .{ "FILE 'missing/A.mat' COULD NOT BE CREATED", .{ .random = .{ .shape = .{ 2, 3 }, .write = .{ .matrix = "missing/A.mat" } } } },
    });
}

/// Diagonalizes a matrix given by the text of its file.
fn diagonalize(text: []const u8) !void {
    var files = Files.init();
    defer files.deinit();

    var res = try readFile(try files.create("A.mat", text), .eig);
    res.deinit(gpa);
}

/// Expects tensor operations to fail, where each row has the message and the operation.
fn expectFailures(rows: []const struct { []const u8, zinq.tensor.Operation }) !void {
    for (rows) |row| try expectError(null, row[0], solveTensor, .{ f64, row[1] });
}

/// Reads the file by the operation that belongs to the reader.
fn readFile(path: []const u8, reader: Reader) !zinq.tensor.Result(f64) {
    const operation: zinq.tensor.Operation = switch (reader) {
        .eig => .{ .eig = .{ .matrix = .{ .file = path } } },
        .format, .format_complex => .{ .format = .{ .matrix = path, .complex = reader == .format_complex } },
    };

    return try solveTensor(f64, operation);
}
