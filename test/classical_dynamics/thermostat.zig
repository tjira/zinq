//! Tests of the Berendsen and Langevin thermostats against exact relaxation laws and the canonical distribution.

const std = @import("std");
const zinq = @import("zinq");

const gpa = std.testing.allocator;

const expectClose = @import("../support.zig").expectClose;
const solve = @import("../support.zig").solve;

/// Largest accepted deviation in atomic units of quantities that are equal in exact arithmetic.
const TOLERANCE = 1e-11;

/// Largest accepted deviation of a sampled quantity from its expectation value in units of its standard error.
const STANDARD_ERRORS = 3;

/// Temperature of the heat bath in kelvin.
const TEMPERATURE = 300;

/// Free particle in two dimensions with two different masses, whose energy only a thermostat can change.
const free = zinq.classical_dynamics.Options{
    .potential = .{ .harmonic = .{ .k = &.{ 0, 0 } } },
    .initial_conditions = .{ .position = &.{ 0, 0 }, .momentum = &.{ 0.3, 0.6 } },
    .mass = &.{ 10, 20 },
    .iterations = 50,
    .time_step = 0.5,
    .trajectories = 1,
};

// Compares the temperature of a free particle coupled to a Berendsen thermostat with the exact solution of the discrete relaxation. The thermostat is applied twice in every step and each time removes the fraction dt/2 tau of the difference from the bath temperature, so the difference is multiplied by (1 - dt/2 tau)^2 per step. The direction of the momentum must not change, because all components are scaled by the same factor.
test "Berendsen Thermostat Relaxes the Temperature of a Free Particle Exponentially" {
    var opt = free;

    opt.thermostat = .{ .berendsen = .{ .tau = 20, .temperature = TEMPERATURE } };

    var res = try solve(opt);
    defer res.deinit(gpa);

    const initial = (0.3 * 0.3 / 20.0 + 0.6 * 0.6 / 40.0) * zinq.constants.AU2K;

    const decay = std.math.pow(f64, 1 - opt.time_step / 40, @floatFromInt(2 * opt.iterations));

    try std.testing.expectApproxEqAbs(TEMPERATURE + (initial - TEMPERATURE) * decay, res.observables.temp.?, TOLERANCE);

    try std.testing.expectApproxEqAbs(2 * res.momentum.at(0, 0), res.momentum.at(0, 1), TOLERANCE);
}

// Compares the momentum of a free particle in a bath of zero temperature with the exact friction law p exp(-gamma t). At zero temperature the random kicks vanish, so the motion is deterministic. Without friction the thermostat must not change a trajectory in a potential at any temperature.
test "Langevin Thermostat Reduces to Pure Friction at Zero Temperature and to Free Dynamics Without Friction" {
    var opt = free;

    opt.thermostat = .{ .langevin = .{ .gamma = 0.03, .temperature = 0 } };

    var slowed = try solve(opt);
    defer slowed.deinit(gpa);

    for (opt.initial_conditions.momentum.?, 0..) |p, i| {
        try std.testing.expectApproxEqAbs(p * @exp(-0.03 * 25.0), slowed.momentum.at(0, i), TOLERANCE);
    }

    opt.potential, opt.thermostat = .{ .{ .henon_heiles = .{} }, .{ .langevin = .{ .gamma = 0, .temperature = TEMPERATURE } } };

    var frictionless = try solve(opt);
    defer frictionless.deinit(gpa);

    opt.thermostat = null;

    var isolated = try solve(opt);
    defer isolated.deinit(gpa);

    try expectClose(isolated.momentum.data, frictionless.momentum.data, TOLERANCE);
    try expectClose(isolated.position.data, frictionless.position.data, TOLERANCE);
}

// Lets many oscillators start at rest in their minimum and equilibrate in a Langevin bath. In the canonical distribution the variance of the momentum is m kT and the variance of the position is kT/k, for every mass and force constant. The positions are heated only through the motion, so they confirm the combination of the thermostat with the forces. The accepted deviations are three standard errors of the finite sample.
test "Langevin Thermostat Equilibrates Harmonic Oscillators to the Canonical Distribution" {
    var opt = free;

    opt.potential, opt.initial_conditions = .{ .{ .harmonic = .{ .k = &.{ 1, 5 } } }, .{ .position = &.{ 0, 0 } } };

    opt.thermostat = .{ .langevin = .{ .gamma = 0.5, .temperature = TEMPERATURE } };

    opt.trajectories, opt.iterations, opt.time_step = .{ 20000, 400, 0.1 };

    var res = try solve(opt);
    defer res.deinit(gpa);

    const kt, const n = .{ @as(f64, TEMPERATURE) / zinq.constants.AU2K, @as(f64, @floatFromInt(opt.trajectories)) };

    for (opt.mass.?, opt.potential.harmonic.k, 0..) |m, k, i| {
        var position: f64, var momentum: f64 = .{ 0, 0 };

        for (0..opt.trajectories) |t| {
            position += res.position.at(t, i) * res.position.at(t, i) / n;
            momentum += res.momentum.at(t, i) * res.momentum.at(t, i) / n;
        }

        try std.testing.expectApproxEqAbs(1, position * (k / kt), STANDARD_ERRORS * @sqrt(2 / n));
        try std.testing.expectApproxEqAbs(1, momentum / (m * kt), STANDARD_ERRORS * @sqrt(2 / n));
    }
}

// Samples momenta at the temperature of the heat bath and couples free particles to it with equal seeds. The ensemble is in equilibrium from the start, so its temperature must not change. This holds only if the random forces are independent of the sampled momenta, because forces along them would heat the particles in the first steps.
test "Langevin Thermostat Keeps an Ensemble Sampled at Its Temperature in Equilibrium" {
    var opt = free;

    opt.initial_conditions = .{ .position = &.{ 0, 0 }, .distribution = .{ .maxwell_boltzmann = .{ .temperature = TEMPERATURE } } };

    opt.trajectories = 20000;

    for ([_]u32{ 0, 1, 10 }) |iterations| for ([_]f64{ 0.01, 1 }) |gamma| {
        opt.iterations, opt.thermostat = .{ iterations, .{ .langevin = .{ .gamma = gamma, .temperature = TEMPERATURE } } };

        var res = try solve(opt);
        defer res.deinit(gpa);

        const standard_error = @sqrt(1 / @as(f64, @floatFromInt(opt.trajectories)));

        try std.testing.expectApproxEqAbs(1, res.observables.temp.? / TEMPERATURE, STANDARD_ERRORS * standard_error);
    };
}
