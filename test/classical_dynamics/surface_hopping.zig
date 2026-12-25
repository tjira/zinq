//! Tests of fewest-switches and Landau-Zener surface hopping: transition probabilities, energy conservation, and rejected hops.

const std = @import("std");
const zinq = @import("zinq");

const gpa = std.testing.allocator;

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

// Compares the energy of every trajectory after the crossing with the initial one. A trajectory that has changed its state must have exchanged the energy difference of the states with its kinetic energy, so all trajectories have the same energy although they are on different states with different momenta. Far from the crossing the energies of the states are the constants -A and A of the model, so the test does not use the energies calculated by the program. In the diabatic representation the first state has the energy A after the crossing, because the crossing exchanges the states.
test "Every Trajectory of the First Tully Model Conserves Its Energy Across Hops" {
    const methods = [_]zinq.surface_hopping.Options{
        .{ .fewest_switches = .{ .coupling = .{ .nacv = .{} } } },

        .{ .landau_zener = .{} },

        .{ .fewest_switches = .{} },

        .{ .landau_zener = .{} },
    };

    for (methods, [_]bool{ true, true, false, false }) |method, adiabatic| {
        var opt = tully;

        opt.nonadiabatic, opt.adiabatic = .{ .{ .surface_hopping = method }, adiabatic };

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

// Compares the fraction of trajectories on the upper state after the crossing of the first Tully model with the population of an exact wavepacket. Surface hopping is an approximation, but this model with a single crossing passed at a high energy is known to be described well, so both algorithms must reproduce the quantum population within a few percent. The quantum population comes from a separate Python program, which diagonalizes the Hamiltonian on a grid.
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

// Compares the fraction of trajectories in each state with the average electronic population along the same trajectories. Fewest-switches surface hopping is constructed so that both are equal as long as no hop is forbidden by the energy, which is the case at this energy and in a potential that depends only on time. The adiabatic representation with every coupling scheme and the diabatic one are tested. The accepted deviation is three standard errors of the finite number of trajectories.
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

// Compares the fraction of trajectories that change their state in a linear crossing with the exact Landau-Zener formula exp(-2 pi c^2 / a) for the coupling c and the rate a of the energy difference. The adiabatic algorithm sees only the smallest gap and its curvature and hops to the other adiabatic state with this probability, while the diabatic one sees the coupling and hops to the other diabatic state with the opposite probability. The gap passes its minimum only once, so there is one chance for a hop.
test "Landau-Zener Hopping Follows the Analytic Formula in Both Representations" {
    const p = @exp(-2 * std.math.pi * 0.3 * 0.3);

    for ([_]bool{ true, false }, [_]f64{ p, 1 - p }) |adiabatic, probability| {
        var opt = crossing;

        opt.adiabatic = adiabatic;

        try expectFractions(opt, &.{ 1 - probability, probability });
    }
}

// Lets the gaps from the lowest state to two higher states pass through their minima at the same time. The energies are parabolas without a coupling, for which the gap minima and curvatures are known exactly and are reproduced even with a large time step that misses the minimum. Both hops are possible with their own Landau-Zener probabilities by default, while the other two options allow only the hop to the state with the smaller gap or to the state with the larger curvature, which are different states here.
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

// Sends trajectories through an avoided crossing that depends only on the first of two coordinates. The coupling vector then has no component along the second one, and a hop exchanges energy only along the coupling, so the second momentum must keep its initial value exactly in every trajectory. A rescaling of the whole momentum would conserve the energy as well and is found only by this test.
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

// Sends trajectories through the crossing with a total energy below the minimum of the upper state. Hops are attempted near the crossing, but none of them is possible, so all trajectories must stay on the lower state. A rejected hop leaves the momentum unchanged by default, so all trajectories must pass, and with the reflection option it reverses the momentum, so some of them must return. The energy must be the same in all cases.
test "Hops Without Enough Energy Are Rejected and Reverse the Momentum Only on Request" {
    for ([_]bool{ false, true }) |reflect| {
        var opt = tully;

        opt.initial_conditions.momentum, opt.iterations = .{ &.{7.6}, 2500 };

        opt.trajectories = 200;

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

// Follows single trajectories after the crossing with and without the correction for decoherence. The electronic wavefunction is a mixture of both states after the crossing, and without the correction it stays so, although the trajectory is on one state. With the correction the other state decays with the time (1 + alpha/E) / D for the kinetic energy E and the gap D, which is much shorter than the remaining time, so the population of the current state must become one.
test "Decoherence Correction Collapses the Electronic Wavefunction onto the Current State" {
    for ([_]?f64{ null, 0.1 }) |alpha| for ([_]u64{ 1, 2, 3, 4 }) |seed| {
        var opt = tully;

        opt.trajectories, opt.iterations = .{ 1, 2500 };

        opt.nonadiabatic = .{ .surface_hopping = .{ .fewest_switches = .{ .coupling = .{ .nacv = .{} }, .alpha = alpha, .seed = seed } } };

        var res = try solve(opt);
        defer res.deinit(gpa);

        const active = res.observables.state_coef.?.at(res.states.at(0));

        if (alpha == null) try std.testing.expect(active > 0.3 and active < 0.7);

        if (alpha != null) try std.testing.expectApproxEqAbs(1, active, COLLAPSE_TOLERANCE);
    };
}

// Compares the decay of the population of the other state between two times after the crossing with exp(-t/T) for the decoherence time T = (1 + alpha/E) / D. The coupling has vanished there, and the kinetic energy E and the gap D = 0.02 of the model are constant, so nothing else changes the populations. Two values of alpha are used, and damping the amplitudes instead of the populations with the time T would double the rate.
test "Population of the Other State Decays with the Granucci-Persico Decoherence Time" {
    for ([_]f64{ 0.1, 0.3 }) |alpha| {
        var opt = tully;

        opt.trajectories = 1;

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

// Runs surface hopping in the first Tully model without a coupling, where no hop is possible in the diabatic representation. The trajectory must then be the one of the ordinary dynamics on the same state. With a coupling, the same seed must repeat all hops exactly, and a different seed must change them.
test "Uncoupled States Give the Ordinary Trajectory and Equal Seeds Repeat the Hops" {
    var opt = tully;

    opt.potential, opt.adiabatic, opt.trajectories = .{ .{ .tully_1 = .{ .C = 0 } }, false, 1 };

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
