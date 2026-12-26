//! Tests of potential energy surfaces on a grid: published formulas, adiabatic states, the order of the points, and written files.

const std = @import("std");
const zinq = @import("zinq");

const Options = zinq.potential_plot.Options;

const gpa = std.testing.allocator;

const Files = @import("../support.zig").Files;
const changed = @import("../support.zig").changed;
const solve = @import("../support.zig").solve;

/// Largest accepted deviation in atomic units of energies that are equal in exact arithmetic.
const TOLERANCE = 2e-14;

/// First Tully model on a line through its avoided crossing.
const tully = Options{ .potential = .{ .tully_1 = .{} }, .grid = .{ .bounds = &.{.{ -5, 5 }}, .npoint = 100 } };

// Every axis has as many intervals as points, so the upper bound is not included.
test "Points of a Two-Dimensional Grid Start at the Lower Bounds and the Last Coordinate Changes Fastest" {
    const opt = Options{
        .potential = .{ .harmonic = .{ .k = &.{ 1, 3 } } },
        .grid = .{ .bounds = &.{ .{ -2, 2 }, .{ 0, 5 } }, .npoint = 8 },
    };

    var res = try solve(opt);
    defer res.deinit(gpa);

    try std.testing.expectEqual([2]usize{ 64, 2 }, res.r.shape);
    try std.testing.expectEqual([2]usize{ 64, 1 }, res.U.shape);

    for (0..64) |i| {
        const x, const y = .{ 0.5 * @as(f64, @floatFromInt(i / 8)) - 2.0, 0.625 * @as(f64, @floatFromInt(i % 8)) };

        try std.testing.expectEqual(x, res.r.at(i, 0));
        try std.testing.expectEqual(y, res.r.at(i, 1));

        try std.testing.expectApproxEqAbs(0.5 * x * x + 1.5 * y * y, res.U.at(i, 0), TOLERANCE);
    }
}

// The four columns hold the matrix row by row.
test "Diabatic Surfaces of the Three Tully Models Match the Published Formulas" {
    var opt = tully;

    for ([_]zinq.potential.Options{ .{ .tully_1 = .{} }, .{ .tully_2 = .{} }, .{ .tully_3 = .{} } }, 0..) |model, k| {
        opt.potential = model;

        var res = try solve(opt);
        defer res.deinit(gpa);

        for (0..opt.grid.npoint) |i| {
            const x = res.r.at(i, 0);

            const slope = 0.01 * (1 - @exp(-1.6 * @abs(x))) * std.math.sign(x);

            const extended = if (x < 0) 0.1 * @exp(0.9 * x) else 0.1 * (2 - @exp(-0.9 * x));

            const lower, const upper, const coupling = switch (k) {
                0 => .{ slope, -slope, 0.005 * @exp(-x * x) },
                1 => .{ 0, 0.05 - 0.1 * @exp(-0.28 * x * x), 0.015 * @exp(-0.06 * x * x) },
                else => .{ 6e-4, -6e-4, extended },
            };

            for ([_]f64{ lower, coupling, coupling, upper }, 0..) |element, j| {
                try std.testing.expectApproxEqAbs(element, res.U.at(i, j), TOLERANCE);
            }
        }
    }
}

// The eigenvalues are the mean of the diagonal minus and plus the root of the squared half difference and coupling.
test "Adiabatic Surfaces Are the Eigenvalues of the Diabatic Matrix in Ascending Order" {
    for ([_]zinq.potential.Options{ .{ .tully_1 = .{} }, .{ .tully_2 = .{} }, .{ .tully_3 = .{} } }) |model| {
        var opt = changed(tully, .{ .potential = model });

        var diabatic = try solve(opt);
        defer diabatic.deinit(gpa);

        opt.adiabatic = true;

        var adiabatic = try solve(opt);
        defer adiabatic.deinit(gpa);

        var gap = std.math.inf(f64);

        for (0..opt.grid.npoint) |i| {
            const V, const U = .{ diabatic.U.rowSlice(i), adiabatic.U.rowSlice(i) };

            const mean, const split = .{ (V[0] + V[3]) / 2, std.math.hypot((V[0] - V[3]) / 2, V[1]) };

            for ([_]f64{ mean - split, 0, 0, mean + split }, U) |expected, actual| {
                try std.testing.expectApproxEqAbs(expected, actual, TOLERANCE);
            }

            gap = @min(gap, U[3] - U[0]);
        }

        if (model == .tully_1) try std.testing.expectApproxEqAbs(0.01, gap, TOLERANCE);
    }
}

// The eigenvalues of the chain are r^2/2 and r^2/2 plus and minus sqrt(2) r. More than two states are diagonalized numerically.
test "Adiabatic Surfaces of Three Coupled States Match the Analytic Eigenvalues of a Chain" {
    const opt = Options{
        .potential = .{ .custom = .{
            .matrix = &.{ &.{ "0.5*r1^2", "r1", "0" }, &.{ "r1", "0.5*r1^2", "r1" }, &.{ "0", "r1", "0.5*r1^2" } },
            .ndim = 1,
        } },
        .grid = .{ .bounds = &.{.{ -2, 2 }}, .npoint = 40 },
        .adiabatic = true,
    };

    var res = try solve(opt);
    defer res.deinit(gpa);

    try std.testing.expectEqual([2]usize{ 40, 9 }, res.U.shape);

    for (0..40) |i| {
        const x = res.r.at(i, 0);

        for ([_]f64{ -@sqrt(2.0), 0, @sqrt(2.0) }, 0..) |shift, j| {
            try std.testing.expectApproxEqAbs(0.5 * x * x + shift * @abs(x), res.U.at(i, 4 * j), TOLERANCE);
        }
    }
}

// The diabatic energies are a(t - a) and -a(t - a) at every point, and the default time is zero.
test "Time-Dependent Potential Is Evaluated at the Requested Time" {
    for ([_]?f64{ null, 1, 2, 3.5 }) |time| {
        var opt = Options{
            .potential = .{ .time_linear = .{ .a = 2, .g = 0.3 } },
            .grid = .{ .bounds = &.{.{ -1, 1 }}, .npoint = 4 },
        };

        if (time) |t| opt.time = t;

        var res = try solve(opt);
        defer res.deinit(gpa);

        const energy = 2 * ((time orelse 0) - 2);

        for (0..4) |i| for ([_]f64{ energy, 0.3, 0.3, -energy }, res.U.rowSlice(i)) |expected, actual| {
            try std.testing.expectApproxEqAbs(expected, actual, TOLERANCE);
        };
    }
}

// The file has the format of a tabulated potential.
test "Written Surfaces Can Be Read as a Tabulated Potential" {
    var files = Files.init();
    defer files.deinit();

    const path = try files.path("V.mat");

    var opt = Options{
        .potential = .{ .jahn_teller = .{} },
        .grid = .{ .bounds = &.{ .{ -2, 2 }, .{ -1, 1 } }, .npoint = 16 },
        .write = .{ .potential = path },
    };

    var model = try solve(opt);
    defer model.deinit(gpa);

    const written = try files.read(path);

    try std.testing.expectEqual([2]usize{ 256, 6 }, written.shape);

    opt.potential, opt.write.potential = .{ .{ .file = .{ .ndim = 2, .path = path } }, null };

    var table = try solve(opt);
    defer table.deinit(gpa);

    for (0..256) |i| {
        for (model.r.rowSlice(i), written.rowSlice(i)[0..2]) |a, b| try std.testing.expectApproxEqAbs(a, b, TOLERANCE);

        for (model.U.rowSlice(i), written.rowSlice(i)[2..], table.U.rowSlice(i)) |expected, a, b| {
            try std.testing.expectApproxEqAbs(expected, a, TOLERANCE);
            try std.testing.expectApproxEqAbs(expected, b, TOLERANCE);
        }
    }
}
