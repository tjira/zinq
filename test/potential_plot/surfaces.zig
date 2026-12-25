//! Tests of potential energy surfaces on a grid: published formulas, adiabatic states, the order of the points, and written files.

const std = @import("std");
const zinq = @import("zinq");

const Options = zinq.potential_plot.Options;
const Result = zinq.potential_plot.Result(f64);

const gpa = std.testing.allocator;

const tmpPath = @import("../support.zig").tmpPath;

/// Largest accepted deviation in atomic units of energies that are equal in exact arithmetic.
const TOLERANCE = 1.5e-15;

/// First Tully model on a line through its avoided crossing.
const tully = Options{ .potential = .{ .tully_1 = .{} }, .grid = .{ .bounds = &.{.{ -5, 5 }}, .npoint = 100 } };

// Compares the points of a two-dimensional grid with their positions and the energies with the formula of an anisotropic oscillator. Every axis is divided into as many intervals as there are points, so the first point is the lower bound and the upper bound itself is not included. The last coordinate changes fastest, and both axes have different bounds and force constants, so an exchange would be noticed.
test "Points of a Two-Dimensional Grid Start at the Lower Bounds and the Last Coordinate Changes Fastest" {
    var res = try run(.{
        .potential = .{ .harmonic = .{ .k = &.{ 1, 3 } } },
        .grid = .{ .bounds = &.{ .{ -2, 2 }, .{ 0, 5 } }, .npoint = 8 },
    });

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

// Compares the diabatic matrices of the three Tully models with the published formulas and default parameters at every point. The four columns hold the matrix row by row, so the coupling appears in the second and the third one. The diabatic energies of the first model cross at zero, those of the second one twice, and those of the third one are constant.
test "Diabatic Surfaces of the Three Tully Models Match the Published Formulas" {
    var opt = tully;

    for ([_]zinq.potential.Options{ .{ .tully_1 = .{} }, .{ .tully_2 = .{} }, .{ .tully_3 = .{} } }, 0..) |model, k| {
        opt.potential = model;

        var res = try run(opt);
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

// Compares the adiabatic surfaces with the eigenvalues of the diabatic matrix, which are the mean of its diagonal elements minus and plus the square root of the squared half difference and the squared coupling. The lower state comes first, the elements outside the diagonal vanish, and the smallest gap of the first Tully model is twice the coupling at the crossing, 0.01.
test "Adiabatic Surfaces Are the Eigenvalues of the Diabatic Matrix in Ascending Order" {
    for ([_]zinq.potential.Options{ .{ .tully_1 = .{} }, .{ .tully_2 = .{} }, .{ .tully_3 = .{} } }) |model| {
        var opt = tully;

        opt.potential = model;

        var diabatic = try run(opt);
        defer diabatic.deinit(gpa);

        opt.adiabatic = true;

        var adiabatic = try run(opt);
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

// Calculates three coupled states with equal diagonal elements r^2/2 and the coupling r between neighbors. The matrix is that of a chain, so its eigenvalues are r^2/2 minus, plus zero, and plus sqrt(2) r. For more than two states the energies come from a numerical diagonalization, whose order must be ascending at every point although the states cross at zero.
test "Adiabatic Surfaces of Three Coupled States Match the Analytic Eigenvalues of a Chain" {
    var res = try run(.{
        .potential = .{ .custom = .{
            .matrix = &.{ &.{ "0.5*r1^2", "r1", "0" }, &.{ "r1", "0.5*r1^2", "r1" }, &.{ "0", "r1", "0.5*r1^2" } },
            .ndim = 1,
        } },
        .grid = .{ .bounds = &.{.{ -2, 2 }}, .npoint = 40 },
        .adiabatic = true,
    });

    defer res.deinit(gpa);

    try std.testing.expectEqual([2]usize{ 40, 9 }, res.U.shape);

    for (0..40) |i| {
        const x = res.r.at(i, 0);

        for ([_]f64{ -@sqrt(2.0), 0, @sqrt(2.0) }, 0..) |shift, j| {
            try std.testing.expectApproxEqAbs(0.5 * x * x + shift * @abs(x), res.U.at(i, 4 * j), TOLERANCE);
        }
    }
}

// Evaluates the linear crossing that depends only on time before, at, and after the time of the crossing. The diabatic energies a(t - a) and -a(t - a) change with the requested time and are equal at every point, and the coupling is constant. Without a requested time the potential at zero must be returned.
test "Time-Dependent Potential Is Evaluated at the Requested Time" {
    for ([_]?f64{ null, 1, 2, 3.5 }) |time| {
        var opt = Options{
            .potential = .{ .time_linear = .{ .a = 2, .g = 0.3 } },
            .grid = .{ .bounds = &.{.{ -1, 1 }}, .npoint = 4 },
        };

        if (time) |t| opt.time = t;

        var res = try run(opt);
        defer res.deinit(gpa);

        const energy = 2 * ((time orelse 0) - 2);

        for (0..4) |i| for ([_]f64{ energy, 0.3, 0.3, -energy }, res.U.rowSlice(i)) |expected, actual| {
            try std.testing.expectApproxEqAbs(expected, actual, TOLERANCE);
        };
    }
}

// Writes the surfaces to a file, reads it back, and uses it as a potential on the same grid. The file holds the coordinates in the first columns and the matrix in the following ones, which is the format of a tabulated potential, so the potential read from it must give the same surfaces at the same points.
test "Written Surfaces Can Be Read as a Tabulated Potential" {
    var tmp = std.testing.tmpDir(.{});
    defer tmp.cleanup();

    const path = try tmpPath(tmp, "V.mat", gpa);
    defer gpa.free(path);

    var opt = Options{
        .potential = .{ .jahn_teller = .{} },
        .grid = .{ .bounds = &.{ .{ -2, 2 }, .{ -1, 1 } }, .npoint = 16 },
        .write = .{ .potential = path },
    };

    var model = try run(opt);
    defer model.deinit(gpa);

    var written = try zinq.read_write.readMatrix(f64, std.testing.io, path, gpa);
    defer written.deinit(gpa);

    try std.testing.expectEqual([2]usize{ 256, 6 }, written.shape);

    opt.potential, opt.write.potential = .{ .{ .file = .{ .ndim = 2, .path = path } }, null };

    var table = try run(opt);
    defer table.deinit(gpa);

    for (0..256) |i| {
        for (model.r.rowSlice(i), written.rowSlice(i)[0..2]) |a, b| try std.testing.expectApproxEqAbs(a, b, TOLERANCE);

        for (model.U.rowSlice(i), written.rowSlice(i)[2..], table.U.rowSlice(i)) |expected, a, b| {
            try std.testing.expectApproxEqAbs(expected, a, TOLERANCE);
            try std.testing.expectApproxEqAbs(expected, b, TOLERANCE);
        }
    }
}

/// Evaluates the potential on the grid of the input.
fn run(opt: Options) !Result {
    return try zinq.potential_plot.run(f64, std.testing.io, opt, false, gpa);
}
