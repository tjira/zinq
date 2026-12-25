//! Tests that tensors which cannot be transformed and damaged files are rejected with the message naming their cause.

const std = @import("std");
const zinq = @import("zinq");

const gpa = std.testing.allocator;

// Rejects tensors with an axis whose length is not a power of two, because the algorithm halves the transform repeatedly, and tensors with no or more than five dimensions. The message must name the wrong length or rank.
test "Axis Lengths Other Than Powers of Two and Unsupported Ranks Are Rejected" {
    try expectShapeRejected(&.{12}, "TENSOR DIMENSION 12 MUST BE A POWER OF TWO");

    try expectShapeRejected(&.{ 8, 6, 4 }, "TENSOR DIMENSION 6 MUST BE A POWER OF TWO");

    try expectShapeRejected(&.{ 4, 0 }, "TENSOR DIMENSION 0 MUST BE A POWER OF TWO");

    try expectShapeRejected(&.{}, "TENSOR OF RANK 0 IS NOT SUPPORTED, THE RANK MUST BE BETWEEN 1 AND 5");

    try expectShapeRejected(&.{ 2, 2, 2, 2, 2, 2 }, "TENSOR OF RANK 6 IS NOT SUPPORTED, THE RANK MUST BE BETWEEN 1 AND 5");
}

// Rejects a file that does not exist and files whose numbers do not fit to the dimensions in the first line. A complex tensor needs two numbers for every element, so a file with real data read as complex must be rejected too. A transform of incomplete data would be wrong at every wavenumber, so nothing may be guessed.
test "Missing, Incomplete, and Damaged Files Are Rejected" {
    try expectRejected(.{ .tensor = .{ .file = "missing.mat" } }, "FILE 'missing.mat' COULD NOT BE READ");

    try expectFileRejected("\n1 2\n", false, "FIRST LINE OF THE '{s}' FILE MUST CONSIST OF THE TENSOR DIMENSIONS");

    try expectFileRejected("2 x\n1 2\n", false, "FIRST LINE OF THE '{s}' FILE MUST CONSIST OF 2 TENSOR DIMENSIONS");

    try expectFileRejected("4\n1 2 3\n", false, "FILE '{s}' HOLDS 3 INSTEAD OF THE 4 NUMBERS GIVEN BY ITS DIMENSIONS");

    try expectFileRejected("4\n1 2 3 4\n", true, "FILE '{s}' HOLDS 4 INSTEAD OF THE 8 NUMBERS GIVEN BY ITS DIMENSIONS");

    try expectFileRejected("4\n1 2 3 4 5\n", false, "FILE '{s}' HOLDS MORE THAN THE 4 NUMBERS GIVEN BY ITS DIMENSIONS");

    try expectFileRejected("4\n1 2 y 4\n", false, "VALUE 'y' IN THE '{s}' FILE IS NOT A NUMBER");
}

/// Expects a file with the given text to be rejected with the message, in which its path is inserted.
fn expectFileRejected(text: []const u8, complex: bool, message: []const u8) !void {
    var tmp = std.testing.tmpDir(.{});
    defer tmp.cleanup();

    try tmp.dir.writeFile(std.testing.io, .{ .sub_path = "A.mat", .data = text });

    const path = try std.fmt.allocPrint(gpa, ".zig-cache/tmp/{s}/A.mat", .{tmp.sub_path});
    defer gpa.free(path);

    const expected = try std.mem.replaceOwned(u8, gpa, message, "{s}", path);
    defer gpa.free(expected);

    try expectRejected(.{ .tensor = .{ .file = path }, .complex = complex }, expected);
}

/// Expects the transform to fail with exactly the given message.
fn expectRejected(opt: zinq.fourier_transform.Options, message: []const u8) !void {
    var buffer: [512]u8 = undefined;

    var writer = std.Io.Writer.fixed(&buffer);

    zinq.read_write.log_capture = &writer;
    defer zinq.read_write.log_capture = null;

    var res = zinq.fourier_transform.run(f64, std.testing.io, opt, false, gpa) catch {
        return try std.testing.expectEqualStrings(message, writer.buffered());
    };

    res.deinit(gpa);

    return error.TestUnexpectedResult;
}

/// Expects the transform of a random tensor with the given shape to fail with exactly the given message.
fn expectShapeRejected(shape: []const usize, message: []const u8) !void {
    try expectRejected(.{ .tensor = .{ .random = .{ .shape = shape } } }, message);
}
