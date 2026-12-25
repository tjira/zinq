//! Tests of the tensor file format: free-form input, the standardized output, all ranks, and real and complex numbers.

const std = @import("std");
const zinq = @import("zinq");

const gpa = std.testing.allocator;

const solveTensor = @import("../support.zig").solveTensor;
const tmpPath = @import("../support.zig").tmpPath;

// Rewrites a matrix whose numbers are separated by spaces, tabs, and empty lines and written in several notations. The dimensions in the first line and the order of the numbers decide their places, not the line breaks, and the output must be the standardized text with one row in a line and 14 decimals.
test "Free-Form Matrix Is Rewritten in Aligned Columns" {
    const text =
        \\2 3
        \\    1.00000000000000    -2.50000000000000     0.00300000000000
        \\    4.00000000000000     0.33333333333333 -1200.00000000000000
        \\
    ;

    const values = [_]f64{ 1, -2.5, 0.003, 4, 0.33333333333333, -1200 };

    try expectFormatted("  2\t3 \r\n1 -2.5\r\n\n3e-3 4.0\t.33333333333333\n -1.2E3", text, false, &values, .{ 2, 3 });
}

// Rewrites tensors with one to five dimensions, all with the numbers from one to their number of elements. The first half of the axes, rounded up, numbers the lines of the file and the rows of the returned matrix, and the last axis runs fastest, so the numbers must stay in the same order for every rank.
test "Tensors with One to Five Dimensions Keep the Order of Their Elements" {
    const shapes = [_][]const u8{ "6", "2 3", "2 3 2", "2 1 3 2", "2 1 3 2 2" };

    for (shapes, [_][2]usize{ .{ 6, 1 }, .{ 2, 3 }, .{ 6, 2 }, .{ 2, 6 }, .{ 6, 4 } }) |shape, view| {
        var raw = std.Io.Writer.Allocating.init(gpa);
        defer raw.deinit();

        var formatted = std.Io.Writer.Allocating.init(gpa);
        defer formatted.deinit();

        var values: [24]f64 = undefined;

        const count = view[0] * view[1];

        try raw.writer.print("{s}\n", .{shape});
        try formatted.writer.print("{s}\n", .{shape});

        for (values[0..count], 1..) |*value, i| {
            value.* = @floatFromInt(i);

            try raw.writer.print("{d} ", .{i});

            try formatted.writer.print("{d:20.14}{s}", .{ value.*, if (i % view[1] == 0) "\n" else " " });
        }

        try expectFormatted(raw.written(), formatted.written(), false, values[0..count], view);
    }
}

// Rewrites a complex matrix, whose elements consist of two consecutive numbers, the real and the imaginary part. The dimensions in the first line count the complex elements, so there are twice as many numbers in the file.
test "Complex Matrix Is Read and Written as Pairs of Real and Imaginary Parts" {
    const text =
        \\2 2
        \\    1.00000000000000     2.00000000000000     3.00000000000000     4.00000000000000
        \\    5.00000000000000     6.00000000000000     7.00000000000000     8.00000000000000
        \\
    ;

    try expectFormatted("2 2\n1 2 3 4 5 6 7 8\n", text, true, &.{ 1, 2, 3, 4, 5, 6, 7, 8 }, .{ 2, 2 });
}

/// Expects a file to be read as the given numbers and shape of the returned matrix and to be rewritten as the formatted text.
fn expectFormatted(raw: []const u8, formatted: []const u8, complex: bool, values: []const f64, shape: [2]usize) !void {
    var tmp = std.testing.tmpDir(.{});
    defer tmp.cleanup();

    var arena = std.heap.ArenaAllocator.init(gpa);
    defer arena.deinit();

    var paths: [2][]const u8 = undefined;

    for (&paths, [_][]const u8{ "A.mat", "B.mat" }) |*path, name| {
        path.* = try tmpPath(tmp, name, arena.allocator());
    }

    try tmp.dir.writeFile(std.testing.io, .{ .sub_path = "A.mat", .data = raw });

    const opt = zinq.tensor.FormatOptions{ .matrix = paths[0], .complex = complex, .write = .{ .matrix = paths[1] } };

    var res = try solveTensor(f64, .{ .format = opt });
    defer res.deinit(gpa);

    const data = if (complex) std.mem.bytesAsSlice(f64, std.mem.sliceAsBytes(res.complex.?.data)) else res.tensors[0].data;

    try std.testing.expectEqual(shape, if (complex) res.complex.?.shape else res.tensors[0].shape);

    try std.testing.expectEqualSlices(f64, values, data);

    const written = try std.Io.Dir.cwd().readFileAlloc(std.testing.io, paths[1], arena.allocator(), .unlimited);

    try std.testing.expectEqualStrings(formatted, written);
}
