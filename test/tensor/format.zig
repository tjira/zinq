//! Tests of the tensor file format: free-form input, the standardized output, all ranks, and real and complex numbers.

const std = @import("std");

const gpa = std.testing.allocator;

const Files = @import("../support.zig").Files;
const solveTensor = @import("../support.zig").solveTensor;

// The dimensions and the order of the numbers decide their places, not the line breaks.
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

// The first half of the axes, rounded up, numbers the lines, and the last axis runs fastest.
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

// The dimensions count the complex elements, so there are twice as many numbers in the file.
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
    var files = Files.init();
    defer files.deinit();

    const input, const output = .{ try files.create("A.mat", raw), try files.path("B.mat") };

    var res = try solveTensor(f64, .{ .format = .{ .matrix = input, .complex = complex, .write = .{ .matrix = output } } });
    defer res.deinit(gpa);

    const data = if (complex) std.mem.bytesAsSlice(f64, std.mem.sliceAsBytes(res.complex.?.data)) else res.tensors[0].data;

    try std.testing.expectEqual(shape, if (complex) res.complex.?.shape else res.tensors[0].shape);

    try std.testing.expectEqualSlices(f64, values, data);

    const written = try std.Io.Dir.cwd().readFileAlloc(std.testing.io, output, files.arena.allocator(), .unlimited);

    try std.testing.expectEqualStrings(formatted, written);
}
