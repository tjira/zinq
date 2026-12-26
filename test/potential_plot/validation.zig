//! Tests that grids which cannot hold a potential energy surface are rejected with the message naming their cause.

const std = @import("std");
const zinq = @import("zinq");

const Options = zinq.potential_plot.Options;

const expectAccepted = @import("../support.zig").expectAccepted;
const expectFailures = @import("../support.zig").expectFailures;

/// Valid input from which every rejected input differs in the tested options only.
const valid = Options{ .potential = .{ .harmonic = .{} }, .grid = .{ .bounds = &.{.{ -8, 8 }}, .npoint = 5 } };

// The grid is not used for a Fourier transform, so any positive number of points is valid.
test "Grids with Any Positive Number of Points Pass the Validation" {
    const changes = .{
        .{ .grid = .{ .npoint = 1 } },
        .{ .grid = .{ .npoint = 5 } },
        .{ .grid = .{ .npoint = 64 } },
    };

    try expectAccepted(valid, changes);
}

// Every comparison with NaN is false, so a check written as min >= max would let it pass.
test "Grids Without Points, Axes, or a Positive Length Are Rejected" {
    const nan, const inf = .{ std.math.nan(f64), std.math.inf(f64) };

    try expectFailures(valid, .{
        .{ "POTENTIAL PLOT GRID MUST HAVE POINTS AND BOUNDS", .{ .grid = .{ .npoint = 0 } } },
        .{ "POTENTIAL PLOT GRID MUST HAVE POINTS AND BOU", .{ .grid = .{ .bounds = &.{} } } },
        .{ "GRID BOUNDS MIN MUST BE FINITE AND ", .{ .grid = .{ .bounds = &.{.{ 1, 1 }} } } },
        .{ "GRID BOUNDS MIN MUST BE FINITE AND", .{ .grid = .{ .bounds = &.{.{ 8, -8 }} } } },
        .{ "GRID BOUNDS MIN MUST BE FINITE AN", .{ .grid = .{ .bounds = &.{.{ nan, 8 }} } } },
        .{ "GRID BOUNDS MIN MUST BE FINITE A", .{ .grid = .{ .bounds = &.{.{ -inf, 8 }} } } },
    });
}

// The number of coordinates is known only when the potential is created.
test "Grid with Another Dimension Than the Potential Is Rejected" {
    try expectFailures(valid, .{
        .{ "POTENTIAL DIMENSION 2 DOES NOT MATCH THE 1 DIMENSIONS OF THE GRID", .{ .potential = .{ .henon_heiles = .{} } } },
        .{ "POTENTIAL DIMENSION 1 DOES NOT MATCH THE 2 DIMENSIO", .{ .grid = .{ .bounds = &.{ .{ -8, 8 }, .{ -8, 8 } } } } },
    });
}
