//! Tests that grids which cannot hold a potential energy surface are rejected with the message naming their cause.

const std = @import("std");
const zinq = @import("zinq");

const Options = zinq.potential_plot.Options;

const gpa = std.testing.allocator;

/// Valid input from which every rejected input differs in the tested options only.
const valid = Options{ .potential = .{ .harmonic = .{} }, .grid = .{ .bounds = &.{.{ -8, 8 }}, .npoint = 5 } };

// Validates an ordinary grid, a grid with a single point, and a number of points that is not a power of two. The grid is not used for a Fourier transform, so any positive number of points must be accepted.
test "Grids with Any Positive Number of Points Pass the Validation" {
    for ([_]u32{ 1, 5, 64 }) |npoint| {
        var opt = valid;

        opt.grid.npoint = npoint;

        try zinq.validation.checkInvalidInput(opt);
    }
}

// Rejects grids without points or axes and axes whose bounds are equal, exchanged, or not a number. NaN is tested separately because every comparison with it is false, so a check written as min >= max would let it pass.
test "Grids Without Points, Axes, or a Positive Length Are Rejected" {
    var opt = valid;

    opt.grid.npoint = 0;

    try expectRejected(opt, "POTENTIAL PLOT GRID MUST HAVE POINTS AND BOUNDS");

    opt = valid;

    opt.grid.bounds = &.{};

    try expectRejected(opt, "POTENTIAL PLOT GRID MUST HAVE POINTS AND BOUNDS");

    for ([_][1][2]f64{ .{.{ 1, 1 }}, .{.{ 8, -8 }}, .{.{ std.math.nan(f64), 8 }} }) |bounds| {
        opt.grid.bounds = &bounds;

        try expectRejected(opt, "GRID BOUNDS MIN MUST BE LESS THAN MAX");
    }
}

// Rejects a grid with another number of axes than the potential has coordinates. The number of coordinates is known only when the potential is created, so this is reported at the start of the run, and a coordinate must not be ignored or invented.
test "Grid with Another Dimension Than the Potential Is Rejected" {
    var opt = valid;

    opt.potential = .{ .henon_heiles = .{} };

    try expectRejected(opt, "POTENTIAL DIMENSION 2 DOES NOT MATCH THE 1 DIMENSIONS OF THE GRID");

    opt = valid;

    opt.grid.bounds = &.{ .{ -8, 8 }, .{ -8, 8 } };

    try expectRejected(opt, "POTENTIAL DIMENSION 1 DOES NOT MATCH THE 2 DIMENSIONS OF THE GRID");
}

/// Expects the run of the input to fail with exactly the given message.
fn expectRejected(opt: Options, message: []const u8) !void {
    var buffer: [512]u8 = undefined;

    var writer = std.Io.Writer.fixed(&buffer);

    zinq.read_write.log_capture = &writer;
    defer zinq.read_write.log_capture = null;

    try std.testing.expectError(error.InvalidInput, zinq.potential_plot.run(f64, std.testing.io, opt, false, gpa));

    try std.testing.expectEqualStrings(message, writer.buffered());
}
