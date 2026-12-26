//! Tests of single-surface trajectories in model potentials: the exact Verlet map, conservation laws, forces, and written files.

const std = @import("std");
const zinq = @import("zinq");

const gpa = std.testing.allocator;

const Files = @import("../support.zig").Files;
const changed = @import("../support.zig").changed;
const expectClose = @import("../support.zig").expectClose;
const solve = @import("../support.zig").solve;

/// Largest accepted deviation in atomic units of quantities that are equal in exact arithmetic.
const TOLERANCE = 5e-13;

/// Largest accepted deviation in atomic units with forces from finite differences of a custom formula.
const FORCE_TOLERANCE = 1e-7;

/// Largest accepted deviation of the ratio of the energy errors of two time steps from the ratio of a second-order method.
const ORDER_TOLERANCE = 1e-3;

/// Trajectory in the anharmonic Henon-Heiles potential with two different masses.
const reference = zinq.classical_dynamics.Options{
    .potential = .{ .henon_heiles = .{} },
    .initial_conditions = .{ .position = &.{ 0.8, -0.5 }, .momentum = &.{ 0.3, 0.6 } },
    .mass = &.{ 1, 2 },
    .iterations = 100,
    .time_step = 0.1,
    .trajectories = 1,
};

// The map of a harmonic force is linear, and its iterates are sines and cosines of n theta with cos(theta) = 1 - w^2 dt^2 / 2.
test "Harmonic Trajectory Matches the Closed Form of the Velocity Verlet Map" {
    const opt = changed(reference, .{ .potential = .{ .harmonic = .{ .k = &.{ 1, 0.3 } } } });

    var res = try solve(opt);
    defer res.deinit(gpa);

    for (opt.potential.harmonic.k, opt.mass.?, opt.initial_conditions.position.?, opt.initial_conditions.momentum.?, 0..) |k, m, x, p, i| {
        const theta = std.math.acos(1 - 0.5 * k / m * opt.time_step * opt.time_step);

        const angle, const w = .{ theta * @as(f64, @floatFromInt(opt.iterations)), @sin(theta) / opt.time_step };

        const position, const momentum = .{ x * @cos(angle) + p / (m * w) * @sin(angle), p * @cos(angle) - m * w * x * @sin(angle) };

        try std.testing.expectApproxEqAbs(position, res.position.at(0, i), TOLERANCE);
        try std.testing.expectApproxEqAbs(momentum, res.momentum.at(0, i), TOLERANCE);
    }
}

// The Verlet integrator is a second-order method. A wrong force would leave an error that does not vanish with the step.
test "Energy Error of a Henon-Heiles Trajectory Falls with the Square of the Time Step" {
    var opt = changed(reference, .{ .iterations = 0 });

    const exact = try totalEnergy(opt);

    var errors: [3]f64 = undefined;

    for (&errors, [_]u32{ 400, 800, 1600 }) |*err, iterations| {
        opt.iterations, opt.time_step = .{ iterations, 10 / @as(f64, @floatFromInt(iterations)) };

        err.* = try totalEnergy(opt) - exact;
    }

    try std.testing.expect(@abs(errors[0]) > 1e-6);

    try std.testing.expectApproxEqAbs(4, errors[0] / errors[1], ORDER_TOLERANCE);
    try std.testing.expectApproxEqAbs(4, errors[1] / errors[2], ORDER_TOLERANCE);
}

// The equations of motion and the integrator are symmetric under a reversal of time.
test "Henon-Heiles Trajectory Returns to Its Start After the Momentum Is Reversed" {
    var forward = try solve(reference);
    defer forward.deinit(gpa);

    var opt = reference;

    opt.initial_conditions = .{
        .position = forward.position.rowSlice(0),
        .momentum = &.{ -forward.momentum.at(0, 0), -forward.momentum.at(0, 1) },
    };

    var backward = try solve(opt);
    defer backward.deinit(gpa);

    for (0..2) |i| {
        try std.testing.expectApproxEqAbs(reference.initial_conditions.position.?[i], backward.position.at(0, i), TOLERANCE);

        try std.testing.expectApproxEqAbs(-reference.initial_conditions.momentum.?[i], backward.momentum.at(0, i), TOLERANCE);
    }
}

// The forces of the models come from automatic differentiation and those of the custom formulas from finite differences.
test "Trajectories in Model Potentials Equal Those in Custom Potentials with the Same Formulas" {
    const morse = zinq.potential.Options{ .morse = .{ .D = 3, .a = 0.6, .r0 = 0.5 } };

    try expectSameTrajectory(&.{0.9}, morse, &.{&.{"3*(1-exp(-0.6*(r1-0.5)))^2"}});

    const tully = zinq.potential.Options{ .tully_1 = .{ .A = 2, .B = 0.8, .C = 0.9, .D = 0.5 } };

    const v, const c = .{ "2*sgn(r1)*(1-exp(-0.8*abs(r1)))", "0.9*exp(-0.5*r1^2)" };

    try expectSameTrajectory(&.{0.9}, tully, &.{ &.{ v, c }, &.{ c, "-(" ++ v ++ ")" } });

    const jahn_teller = [_][]const []const u8{ &.{ "0.5*(r1^2+r2^2)+r1", "r2" }, &.{ "r2", "0.5*(r1^2+r2^2)-r1" } };

    try expectSameTrajectory(&.{ 0.9, -0.4 }, .{ .jahn_teller = .{} }, &jahn_teller);
}

// The lower adiabatic energy has a cusp at the crossing of the uncoupled lines.
test "Diabatic Trajectory Crosses to the Higher Line and Adiabatic Trajectory Stays on the Lower One" {
    var opt = reference;

    opt.potential = .{ .custom = .{ .matrix = &.{ &.{ "0.1*r1", "0" }, &.{ "0", "-0.1*r1" } }, .ndim = 1 } };

    opt.initial_conditions, opt.mass = .{ .{ .position = &.{-1}, .momentum = &.{2} }, &.{1} };

    opt.iterations = 20;

    for ([_]bool{ false, true }, [_]f64{ 0.1, -0.1 }) |adiabatic, slope| {
        opt.adiabatic = adiabatic;

        var res = try solve(opt);
        defer res.deinit(gpa);

        const x = res.position.at(0, 0);

        try std.testing.expect(x > 1);

        try std.testing.expectApproxEqAbs(slope * x, res.observables.epot.?, TOLERANCE);
    }
}

// The files have the time in the first column and one row for every step including the initial one.
test "Written and Streamed Time Series Start with the Initial Conditions and End with the Returned Observables" {
    var files = Files.init();
    defer files.deinit();

    var opt, var paths: [4][]const u8, var series: [4]zinq.tensor.Matrix(f64) = .{ reference, undefined, undefined };

    for (&paths, [_][]const u8{ "0", "1", "2", "3" }) |*path, name| path.* = try files.path(name);

    opt.write, opt.stream = .{ .{ .position = paths[0], .momentum = paths[1], .total_energy = paths[2] }, .{ .position = paths[3] } };

    var res = try solve(opt);
    defer res.deinit(gpa);

    for (paths, &series) |path, *matrix| matrix.* = try files.read(path);

    const last = opt.iterations;

    for (0..2) |i| {
        try std.testing.expectApproxEqAbs(opt.initial_conditions.position.?[i], series[0].at(0, i + 1), TOLERANCE);
        try std.testing.expectApproxEqAbs(opt.initial_conditions.momentum.?[i], series[1].at(0, i + 1), TOLERANCE);

        try std.testing.expectApproxEqAbs(res.position.at(0, i), series[0].at(last, i + 1), TOLERANCE);
        try std.testing.expectApproxEqAbs(res.momentum.at(0, i), series[1].at(last, i + 1), TOLERANCE);
    }

    try std.testing.expectApproxEqAbs(res.observables.etot.?, series[2].at(last, 1), TOLERANCE);

    try std.testing.expectApproxEqAbs(opt.time_step * @as(f64, @floatFromInt(last)), series[2].at(last, 0), TOLERANCE);

    try expectClose(series[0].data, series[3].data, TOLERANCE);
}

/// Expects a built-in potential and the matrix of custom formulas to give the same adiabatic trajectory on every state.
fn expectSameTrajectory(position: []const f64, model: zinq.potential.Options, matrix: []const []const []const u8) !void {
    for (0..matrix.len) |state| {
        var runs: [2]zinq.classical_dynamics.Result(f64) = undefined;

        const custom = zinq.potential.Options{ .custom = .{ .matrix = matrix, .ndim = @intCast(position.len) } };

        for (&runs, [_]zinq.potential.Options{ model, custom }) |*res, potential| {
            var opt = changed(reference, .{ .potential = potential, .mass = reference.mass.?[0..position.len] });

            opt.initial_conditions = .{
                .position = position,
                .momentum = reference.initial_conditions.momentum.?[0..position.len],
                .state = @intCast(state),
            };

            res.* = try solve(opt);
        }

        defer for (&runs) |*res| res.deinit(gpa);

        for (0..position.len) |i| {
            try std.testing.expectApproxEqAbs(runs[0].position.at(0, i), runs[1].position.at(0, i), FORCE_TOLERANCE);
            try std.testing.expectApproxEqAbs(runs[0].momentum.at(0, i), runs[1].momentum.at(0, i), FORCE_TOLERANCE);
        }
    }
}

/// Returns the final total energy of the trajectory.
fn totalEnergy(opt: zinq.classical_dynamics.Options) !f64 {
    var res = try solve(opt);
    defer res.deinit(gpa);

    return res.observables.etot.?;
}
