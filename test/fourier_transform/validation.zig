//! Tests that tensors which cannot be transformed and damaged files are rejected with the message naming their cause.

const zinq = @import("zinq");

const expectError = @import("../support.zig").expectError;
const expectFileRejections = @import("../support.zig").expectFileRejections;
const solve = @import("../support.zig").solve;

// The algorithm halves the transform repeatedly.
test "Axis Lengths Other Than Powers of Two and Unsupported Ranks Are Rejected" {
    try expectFailures(&.{
        .{ "TENSOR DIMENSION 12 MUST BE A POWER OF TWO", .{ .random = .{ .shape = &.{12} } } },
        .{ "TENSOR DIMENSION 6 MUST BE A POWER ", .{ .random = .{ .shape = &.{ 8, 6, 4 } } } },
        .{ "TENSOR DIMENSION 0 MUST BE A POWER OF ", .{ .random = .{ .shape = &.{ 4, 0 } } } },
        .{ "TENSOR OF RANK 0 IS NOT SUPPORTED, THE RANK ", .{ .random = .{ .shape = &.{} } } },
        .{ "TENSOR OF RANK 6 IS NOT SU", .{ .random = .{ .shape = &.{ 2, 2, 2, 2, 2, 2 } } } },
    });
}

// A transform of incomplete data would be wrong at every wavenumber, so nothing may be guessed.
test "Missing, Incomplete, and Damaged Files Are Rejected" {
    try expectFailures(&.{
        .{ "FILE 'missing.mat' COULD NOT BE READ", .{ .file = "missing.mat" } },
    });

    try expectFileRejections(transformFile, .{
        .{ "FIRST LINE OF THE '{s}' FILE MUST CONSIST OF THE", "\n1 2\n", false },
        .{ "FIRST LINE OF THE '{s}' FILE MUST CONSIST OF 2 ", "2 x\n1\n", false },
        .{ "FILE '{s}' HOLDS 3 INSTEAD OF THE 4 NUMBERS G", "4\n1 2 3\n", false },
        .{ "FILE '{s}' HOLDS 4 INSTEAD OF THE 8 NUMBERS ", "4\n1 2 3 4\n", true },
        .{ "FILE '{s}' HOLDS MORE THAN THE 4 NUMBERS ", "4\n1 2 3 4 5\n", false },
        .{ "VALUE 'y' IN THE '{s}' FILE IS NOT A NUMBER", "4\n1 2 y 4\n", false },
    });
}

/// Expects transforms to fail, where each row has the message and the source of the tensor.
fn expectFailures(rows: []const struct { []const u8, @FieldType(zinq.fourier_transform.Options, "tensor") }) !void {
    for (rows) |row| try expectError(null, row[0], solve, .{zinq.fourier_transform.Options{ .tensor = row[1] }});
}

/// Transforms the real or complex tensor in the file.
fn transformFile(path: []const u8, complex: bool) !zinq.fourier_transform.Result(f64) {
    return try solve(zinq.fourier_transform.Options{ .tensor = .{ .file = path }, .complex = complex });
}
