//! Tests of fewest-switches and Landau-Zener surface hopping: transition probabilities, energy conservation, and rejected hops.

const std = @import("std");
const zinq = @import("zinq");

const gpa = std.testing.allocator;

const changed = @import("../support.zig").changed;
const solve = @import("../support.zig").solve;

/// Largest accepted deviation in atomic units of quantities that are equal in exact arithmetic.
const TOLERANCE = 1e-13;

/// Largest accepted deviation in Eh of the energy of a trajectory after a hop, given by the error of the time step.
const ENERGY_TOLERANCE = 6e-6;

/// Largest accepted deviation of the momentum after a rejected hop, given by the error of the time step.
const MOMENTUM_TOLERANCE = 2.5e-4;

/// Largest accepted population that remains on the other state after decoherence.
const COLLAPSE_TOLERANCE = 1e-12;

/// Largest accepted relative deviation of the decay of a population from the decoherence time, given by the remaining coupling.
const DECAY_TOLERANCE = 1e-7;

/// Largest accepted deviation from the population of a wavepacket, given by the approximations of surface hopping.
const QUANTUM_TOLERANCE = 0.04;

/// Largest accepted deviation of a population from its expectation value in units of its standard error.
const STANDARD_ERRORS = 3;

/// Trajectories crossing the avoided crossing of the first Tully model with the fewest-switches algorithm.
const tully = zinq.classical_dynamics.Options{
    .potential = .{ .tully_1 = .{} },
    .initial_conditions = .{ .position = &.{-6}, .momentum = &.{20} },
    .nonadiabatic = .{ .surface_hopping = .{ .fewest_switches = .{ .coupling = .{ .nacv = .{} } } } },
    .mass = &.{2000},
    .iterations = 600,
    .time_step = 2,
    .trajectories = 1000,
};

/// Trajectories in a linear crossing with the rate 1 and the coupling 0.3 at the time 20, which depends on time only.
const crossing = zinq.classical_dynamics.Options{
    .potential = .{ .custom = .{
        .matrix = &.{ &.{ "0.5*(t-20)", "0.3" }, &.{ "0.3", "-0.5*(t-20)" } },
        .ndim = 1,
        .time_dependent = true,
    } },
    .initial_conditions = .{ .position = &.{0} },
    .nonadiabatic = .{ .surface_hopping = .{ .landau_zener = .{} } },
    .mass = &.{1},
    .iterations = 800,
    .time_step = 0.05,
    .trajectories = 1000,
};

// Far from the crossing the energies are the constants -A and A of the model. In the diabatic basis the crossing exchanges the states.
test "Every Trajectory of the First Tully Model Conserves Its Energy Across Hops" {
    const methods = [_]zinq.surface_hopping.Options{
        .{ .fewest_switches = .{ .coupling = .{ .nacv = .{} } } },

        .{ .landau_zener = .{} },
        .{ .landau_zener = .{} },

        .{ .fewest_switches = .{} },
    };

    for (methods, [_]bool{ true, false, true, false }) |method, adiabatic| {
        const opt = changed(tully, .{ .nonadiabatic = .{ .surface_hopping = method }, .adiabatic = adiabatic });

        var res = try solve(opt);
        defer res.deinit(gpa);

        var upper: usize = 0;

        for (0..opt.trajectories) |k| {
            const p, const state = .{ res.momentum.at(k, 0), if (adiabatic) res.states.at(k) else 1 - res.states.at(k) };

            upper += state;

            const epot: f64 = if (state == 1) 0.01 else -0.01;

            try std.testing.expectApproxEqAbs(20.0 * 20.0 / 4000.0 - 0.01, p * p / 4000 + epot, ENERGY_TOLERANCE);
        }

        try std.testing.expect(upper > 250 and upper < 750);
    }
}

// Surface hopping describes a single crossing at a high energy well. The quantum population comes from a separate program.
test "Surface Hopping Reproduces the Quantum Population of the First Tully Model within a Few Percent" {
    const methods = [_]zinq.surface_hopping.Options{ .{ .fewest_switches = .{ .coupling = .{ .hst = .{} } } }, .{ .landau_zener = .{} } };

    for (methods) |method| {
        var opt = tully;

        opt.nonadiabatic, opt.initial_conditions.distribution = .{ .{ .surface_hopping = method }, .{ .wigner = .{ .gamma = &.{2} } } };

        opt.initial_conditions.momentum, opt.iterations = .{ &.{30}, 400 };

        var res = try solve(opt);
        defer res.deinit(gpa);

        try std.testing.expectApproxEqAbs(0.71496783699088, res.observables.pop.?.at(1), QUANTUM_TOLERANCE);
    }
}

// Fewest-switches hopping is constructed so that both are equal as long as no hop is forbidden by the energy.
test "Fraction of Trajectories in Each State Equals the Average Electronic Population" {
    const couplings = [_]?zinq.electronic_propagation.CouplingOptions{ .{ .nacv = .{} }, .{ .hst = .{} }, .{ .npi = .{} }, null };

    for (couplings) |coupling| {
        var opt = tully;

        opt.adiabatic, opt.nonadiabatic = .{ coupling != null, .{ .surface_hopping = .{ .fewest_switches = .{ .coupling = coupling } } } };

        try expectConsistentPopulations(opt);

        if (coupling != null and coupling.? == .nacv) continue;

        opt.potential, opt.initial_conditions = .{ crossing.potential, crossing.initial_conditions };

        opt.mass, opt.iterations, opt.time_step = .{ crossing.mass, crossing.iterations, crossing.time_step };

        try expectConsistentPopulations(opt);
    }
}

// The probability of keeping the diabatic state is exp(-2 pi c^2 / a) for the coupling c and the rate a of the energy difference.
test "Landau-Zener Hopping Follows the Analytic Formula in Both Representations" {
    const p = @exp(-2 * std.math.pi * 0.3 * 0.3);

    for ([_]bool{ true, false }, [_]f64{ p, 1 - p }) |adiabatic, probability| {
        try expectFractions(changed(crossing, .{ .adiabatic = adiabatic }), &.{ 1 - probability, probability });
    }
}

// The energies are uncoupled parabolas, whose gaps are known exactly. The nearest state is not the one with the largest curvature.
test "Multi-State Landau-Zener Options Select Both States, the Nearest One, or the One with the Largest Curvature" {
    var opt = crossing;

    opt.potential = .{ .custom = .{
        .matrix = &.{ &.{ "0", "0", "0" }, &.{ "0", "0.9+2*(t-20.4)^2", "0" }, &.{ "0", "0", "1.5+4*(t-20.4)^2" } },
        .ndim = 1,
        .time_dependent = true,
    } };

    opt.iterations, opt.time_step, opt.trajectories = .{ 40, 1, 10000 };

    const near, const far = .{ @exp(-0.5 * std.math.pi * @sqrt(0.729 / 4.0)), @exp(-0.5 * std.math.pi * @sqrt(3.375 / 8.0)) };

    const expected = [_][3]f64{ .{ 1 - near - far, near, far }, .{ 1 - near, near, 0 }, .{ 1 - far, 0, far } };

    for ([_]zinq.surface_hopping.MultiState{ .normal, .nearest, .maxdiff }, expected) |multi_state, fractions| {
        opt.nonadiabatic = .{ .surface_hopping = .{ .landau_zener = .{ .multi_state = multi_state } } };

        try expectFractions(opt, &fractions);
    }
}

// The potential depends only on the first coordinate, so the coupling vector has no component along the second one.
test "Hops Change the Momentum Only Along the Coupling Vector" {
    var opt = tully;

    opt.potential = .{ .custom = .{
        .matrix = &.{ &.{ "0.01*tanh(1.6*r1)", "0.005*exp(-r1^2)" }, &.{ "0.005*exp(-r1^2)", "-0.01*tanh(1.6*r1)" } },
        .ndim = 2,
    } };

    opt.initial_conditions = .{ .position = &.{ -6, 0 }, .momentum = &.{ 20, 5 } };

    opt.mass, opt.trajectories = .{ &.{ 2000, 2000 }, 100 };

    var res = try solve(opt);
    defer res.deinit(gpa);

    try std.testing.expect(res.observables.pop.?.at(0) > 0.1 and res.observables.pop.?.at(1) > 0.1);

    for (0..opt.trajectories) |k| try std.testing.expectApproxEqAbs(5, res.momentum.at(k, 1), TOLERANCE);
}

// The total energy lies below the minimum of the upper state.
test "Hops Without Enough Energy Are Rejected and Reverse the Momentum Only on Request" {
    for ([_]bool{ false, true }) |reflect| {
        var opt = changed(tully, .{ .initial_conditions = .{ .momentum = &.{7.6} }, .iterations = 2500, .trajectories = 200 });

        opt.nonadiabatic = .{ .surface_hopping = .{ .fewest_switches = .{ .coupling = .{ .nacv = .{} }, .reflect_frustrated = reflect } } };

        var res = try solve(opt);
        defer res.deinit(gpa);

        var reflected: usize = 0;

        for (0..opt.trajectories) |k| {
            try std.testing.expectEqual(0, res.states.at(k));

            try std.testing.expectApproxEqAbs(7.6, @abs(res.momentum.at(k, 0)), MOMENTUM_TOLERANCE);

            reflected += @intFromBool(res.momentum.at(k, 0) < 0);
        }

        try std.testing.expectEqual(reflect, reflected > 0);
    }
}

// The other state decays with the time (1 + alpha/E) / D for the kinetic energy E and the gap D, much shorter than the remaining time.
test "Decoherence Correction Collapses the Electronic Wavefunction onto the Current State" {
    for ([_]?f64{ null, 0.1 }) |alpha| for ([_]u64{ 1, 2, 3, 4 }) |seed| {
        var opt = changed(tully, .{ .trajectories = 1, .iterations = 2500 });

        opt.nonadiabatic = .{ .surface_hopping = .{ .fewest_switches = .{ .coupling = .{ .nacv = .{} }, .alpha = alpha, .seed = seed } } };

        var res = try solve(opt);
        defer res.deinit(gpa);

        const active = res.observables.state_coef.?.at(res.states.at(0));

        if (alpha == null) try std.testing.expect(active > 0.3 and active < 0.7);

        if (alpha != null) try std.testing.expectApproxEqAbs(1, active, COLLAPSE_TOLERANCE);
    };
}

// The kinetic energy and the gap are constant after the crossing. Damping the amplitudes instead of the populations would double the rate.
test "Population of the Other State Decays with the Granucci-Persico Decoherence Time" {
    for ([_]f64{ 0.1, 0.3 }) |alpha| {
        var opt = changed(tully, .{ .trajectories = 1 });

        opt.nonadiabatic = .{ .surface_hopping = .{ .fewest_switches = .{ .coupling = .{ .nacv = .{} }, .alpha = alpha } } };

        var populations: [2]f64, var ekin: f64 = .{ undefined, 0 };

        for (&populations, [_]u32{ 800, 900 }) |*population, iterations| {
            opt.iterations = iterations;

            var res = try solve(opt);
            defer res.deinit(gpa);

            population.* = res.observables.state_coef.?.at(1 - res.states.at(0));

            ekin = res.observables.ekin.?;
        }

        const expected = @exp(-100 * opt.time_step * 0.02 / (1 + alpha / ekin));

        try std.testing.expectApproxEqAbs(1, populations[1] / populations[0] / expected, DECAY_TOLERANCE);
    }
}

// Without a coupling no hop is possible in the diabatic representation.
test "Uncoupled States Give the Ordinary Trajectory and Equal Seeds Repeat the Hops" {
    var opt = changed(tully, .{ .potential = .{ .tully_1 = .{ .C = 0 } }, .adiabatic = false, .trajectories = 1 });

    opt.nonadiabatic = .{ .surface_hopping = .{ .fewest_switches = .{} } };

    var uncoupled = try solve(opt);
    defer uncoupled.deinit(gpa);

    opt.nonadiabatic = null;

    var ordinary = try solve(opt);
    defer ordinary.deinit(gpa);

    try std.testing.expectApproxEqAbs(ordinary.position.at(0, 0), uncoupled.position.at(0, 0), TOLERANCE);
    try std.testing.expectApproxEqAbs(ordinary.momentum.at(0, 0), uncoupled.momentum.at(0, 0), TOLERANCE);

    opt = tully;

    opt.trajectories = 100;

    var runs: [3]zinq.classical_dynamics.Result(f64) = undefined;

    for (&runs, [_]u64{ 1, 1, 2 }) |*res, seed| {
        opt.nonadiabatic.?.surface_hopping.fewest_switches.seed = seed;

        res.* = try solve(opt);
    }

    defer for (&runs) |*res| res.deinit(gpa);

    try std.testing.expectEqualSlices(usize, runs[0].states.data, runs[1].states.data);

    try std.testing.expect(!std.mem.eql(usize, runs[0].states.data, runs[2].states.data));
}

/// Expects the fraction of trajectories in the second state to equal the average population of its electronic coefficient.
fn expectConsistentPopulations(opt: zinq.classical_dynamics.Options) !void {
    var res = try solve(opt);
    defer res.deinit(gpa);

    const p = res.observables.state_coef.?.at(1);

    try std.testing.expect(p > 0.2 and p < 0.8);

    const standard_error = @sqrt(p * (1 - p) / @as(f64, @floatFromInt(opt.trajectories)));

    try std.testing.expectApproxEqAbs(p, res.observables.pop.?.at(1), STANDARD_ERRORS * standard_error);
}

/// Expects the final fractions of trajectories in all states to match the probabilities within the statistical error.
fn expectFractions(opt: zinq.classical_dynamics.Options, probabilities: []const f64) !void {
    var res = try solve(opt);
    defer res.deinit(gpa);

    for (probabilities, 0..) |p, i| {
        const standard_error = @sqrt(p * (1 - p) / @as(f64, @floatFromInt(opt.trajectories)));

        try std.testing.expectApproxEqAbs(p, res.observables.pop.?.at(i), STANDARD_ERRORS * standard_error);
    }
}
