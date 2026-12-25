//! Tests of wavepackets on coupled electronic states: Rabi oscillations, Landau-Zener transitions, Tully models, and representations.

const std = @import("std");
const zinq = @import("zinq");

const gpa = std.testing.allocator;

/// Largest accepted deviation of populations that are equal in exact arithmetic.
const TOLERANCE = 1e-13;

/// Largest accepted deviation of populations from values without an error of the time step.
const TIME_STEP_TOLERANCE = 9e-7;

/// Largest accepted deviation from the Landau-Zener formula, given by the finite duration of the crossing.
const LANDAU_ZENER_TOLERANCE = 6e-6;

/// Largest accepted deviation of adiabatic from exchanged diabatic populations, given by the remaining coupling.
const EXCHANGE_TOLERANCE = 5e-8;

/// Largest accepted deviation of the ratio of the energy errors of two time steps from the ratio of a second-order method.
const ORDER_TOLERANCE = 0.035;

/// Packet crossing the avoided crossing of the first Tully model with the units and parameters of the original paper.
const tully = zinq.quantum_dynamics.Options{
    .potential = .{ .tully_1 = .{} },
    .grid = .{ .bounds = &.{.{ -16, 16 }}, .npoint = 512 },
    .initial_conditions = .{ .position = &.{-6}, .momentum = &.{20}, .gamma = &.{2} },
    .mass = &.{2000},
    .iterations = 2400,
    .time_step = 0.5,
};

/// Packet on the first of two harmonic states with the coupling 0.3 and the energy difference 0.8, equal at every position.
const rabi = zinq.quantum_dynamics.Options{
    .potential = .{ .custom = .{ .matrix = &.{ &.{ "0.5*r1^2", "0.3" }, &.{ "0.3", "0.5*r1^2+0.8" } }, .ndim = 1 } },
    .grid = .{ .bounds = &.{.{ -8, 8 }}, .npoint = 32 },
    .initial_conditions = .{ .position = &.{1}, .momentum = &.{0}, .gamma = &.{1} },
    .mass = &.{1},
    .iterations = 37,
    .time_step = 0.1,
};

// Compares the populations of two states with the same shape, a constant coupling c, and a constant energy difference d with the Rabi formula, c^2/w^2 sin^2(wt) with w^2 = c^2 + d^2/4 for the population of the second state. The vibration separates from the electrons, and the electronic part of the propagator is an exact exponential of the potential matrix, so the formula must hold to round-off for any time step.
test "Populations of Two Parallel States with a Constant Coupling Follow the Rabi Formula" {
    const w, const t = .{ @sqrt(0.3 * 0.3 + 0.4 * 0.4), 3.7 };

    const transferred = 0.09 / (w * w) * @sin(w * t) * @sin(w * t);

    try expectPopulations(rabi, .{ 1 - transferred, transferred }, TOLERANCE);
}

// Repeats the Rabi oscillation of two equal states with the coupling treated as a rotational one, which is multiplied by sqrt(J(J+1)) for the angular momentum J. The centrifugal potential is the same in both states and cannot change the populations, so they follow the Rabi formula with the scaled coupling. For J = 0 the states must stay uncoupled.
test "Rotational Coupling Transfers Population with the Strength sqrt(J(J+1))" {
    var opt = rabi;

    opt.potential = .{ .custom = .{ .matrix = &.{ &.{ "0", "0.3" }, &.{ "0.3", "0" } }, .ndim = 1 } };

    opt.grid.bounds, opt.initial_conditions.position, opt.rotational_coupling = .{ &.{.{ 5, 21 }}, &.{13}, true };

    for ([_]u32{ 0, 1, 4 }) |j| {
        opt.j_quantum_number = j;

        const amplitude = @sin(0.3 * 3.7 * @sqrt(@as(f64, @floatFromInt(j * (j + 1)))));

        try expectPopulations(opt, .{ 1 - amplitude * amplitude, amplitude * amplitude }, TOLERANCE);
    }
}

// Compares the populations after a crossing of two states whose energies change linearly in time with an accurate numerical solution of the two coupled equations by a separate Python program. The potential does not depend on the position, so the electrons and the packet separate. This checks the time at which the propagator takes a potential that depends on time.
test "Populations of the Time-Dependent Linear Crossing Match an Independent Solution" {
    var opt = rabi;

    opt.potential, opt.time_step, opt.iterations = .{ .{ .time_linear = .{ .a = 4, .g = 1 } }, 0.0005, 16000 };

    try expectPopulations(opt, .{ 0.40188570631927, 0.59811429368073 }, TIME_STEP_TOLERANCE);

    opt.adiabatic = true;

    try expectPopulations(opt, .{ 0.57085141767778, 0.42914858232222 }, TIME_STEP_TOLERANCE);
}

// Compares the probability of staying in the same diabatic state after a slow passage through a linear crossing with the exact Landau-Zener formula exp(-2 pi c^2 / a) for the coupling c and the rate a of the energy difference. The formula holds for an infinite time, so a long passage is used, and the adiabatic populations, which settle much faster than the diabatic ones, are compared. A larger coupling must follow the formula too.
test "Adiabatic Populations after a Long Linear Crossing Follow the Landau-Zener Formula" {
    var opt = rabi;

    opt.grid, opt.time_step, opt.iterations, opt.adiabatic = .{ .{ .bounds = &.{.{ -8, 8 }}, .npoint = 16 }, 0.005, 20000, true };

    opt.initial_conditions.adiabatic = true;

    for ([_][]const u8{ "0.3", "0.6" }, [_]f64{ 0.3, 0.6 }) |form, c| {
        opt.potential = .{ .custom = .{
            .matrix = &.{ &.{ "0.5*(t-50)", form }, &.{ form, "-0.5*(t-50)" } },
            .ndim = 1,
            .time_dependent = true,
        } };

        const p = @exp(-2 * std.math.pi * c * c);

        try expectPopulations(opt, .{ 1 - p, p }, LANDAU_ZENER_TOLERANCE);
    }
}

// Compares the diabatic populations after the passage of a packet through the coupling regions of the three Tully models with numbers from a separate Python program, which diagonalizes the full Hamiltonian of both states on the grid and therefore has no error of the time step. The three models are the standard test of nonadiabatic dynamics, with a single crossing, two interfering crossings, and an extended coupling.
test "Final Populations of the Three Tully Models Match an Exact Diagonalization of the Hamiltonian" {
    try expectPopulations(tully, .{ 0.49234649725705, 0.50765350274295 }, TIME_STEP_TOLERANCE);

    var opt = tully;

    opt.potential, opt.initial_conditions.position, opt.initial_conditions.momentum = .{ .{ .tully_2 = .{} }, &.{-8}, &.{30} };

    try expectPopulations(opt, .{ 0.34356178508328, 0.65643821491672 }, TIME_STEP_TOLERANCE);

    opt.potential, opt.initial_conditions.position, opt.iterations = .{ .{ .tully_3 = .{} }, &.{-6}, 1800 };

    try expectPopulations(opt, .{ 0.50020232238947, 0.49979767761053 }, TIME_STEP_TOLERANCE);
}

// Starts and analyses the packet in the adiabatic instead of the diabatic states. Far from the crossing of the first Tully model the coupling vanishes and both kinds of states are the same, but the diabatic energies cross, so the first diabatic state is the lower adiabatic one before the crossing and the upper one after it. The same dynamics must therefore end with exchanged populations.
test "Adiabatic and Diabatic Populations Are Exchanged by the Crossing of the First Tully Model" {
    var diabatic = try solve(tully);
    defer diabatic.deinit(gpa);

    var opt = tully;

    opt.adiabatic, opt.initial_conditions.adiabatic = .{ true, true };

    const pop = diabatic.observables.items[0].pop.?;

    try expectPopulations(opt, .{ pop.at(1), pop.at(0) }, EXCHANGE_TOLERANCE);
}

// Changes the sign of the coupling, and in a second calculation exchanges the two states. The sign depends only on the arbitrary phases of the electronic states and their order is a label, so the populations must stay the same or be exchanged. A packet starting in the upper adiabatic state is used, whose transformation to the diabatic states depends on the signs of the eigenvectors.
test "Populations Do Not Depend on the Sign of the Coupling or the Order of the States" {
    var opt = tully;

    opt.initial_conditions.adiabatic, opt.initial_conditions.state, opt.iterations = .{ true, 1, 800 };

    opt.initial_conditions.position = &.{-1};

    var res = try solve(opt);
    defer res.deinit(gpa);

    const pop = res.observables.items[0].pop.?;

    opt.potential.tully_1.C = -opt.potential.tully_1.C;

    try expectPopulations(opt, .{ pop.at(0), pop.at(1) }, TOLERANCE);

    opt.potential = .{ .tully_1 = .{ .A = -0.01 } };

    try expectPopulations(opt, .{ pop.at(1), pop.at(0) }, TOLERANCE);
}

// Follows a packet at the conical intersection of the Jahn-Teller model for the same time with three time steps, each half of the previous one. The populations and the norm must be conserved in sum, and the energy error must fall with the square of the step, which confirms that the potential propagator treats the coupling symmetrically where the adiabatic states change most.
test "Energy Error at the Conical Intersection of the Jahn-Teller Model Falls with the Square of the Time Step" {
    var opt = rabi;

    opt.potential, opt.mass = .{ .{ .jahn_teller = .{} }, &.{ 1, 1 } };

    opt.grid = .{ .bounds = &.{ .{ -8, 8 }, .{ -8, 8 } }, .npoint = 64 };

    opt.initial_conditions = .{ .position = &.{ 1, 0.2 }, .momentum = &.{ -1, 0 }, .gamma = &.{ 1, 1 } };

    var energies: [4]f64 = undefined;

    for (&energies, [_]u32{ 0, 20, 40, 80 }) |*energy, iterations| {
        opt.iterations, opt.time_step = .{ iterations, 2 / @as(f64, @floatFromInt(@max(iterations, 1))) };

        var res = try solve(opt);
        defer res.deinit(gpa);

        const obs = res.observables.items[0];

        try std.testing.expectApproxEqAbs(1, obs.norm.?, TOLERANCE);

        try std.testing.expectApproxEqAbs(1, obs.pop.?.at(0) + obs.pop.?.at(1), TOLERANCE);

        energy.* = obs.ekin.? + obs.epot.?;
    }

    try std.testing.expectApproxEqAbs(4, (energies[1] - energies[0]) / (energies[2] - energies[0]), ORDER_TOLERANCE);
    try std.testing.expectApproxEqAbs(4, (energies[2] - energies[0]) / (energies[3] - energies[0]), ORDER_TOLERANCE);
}

/// Expects the final populations of two electronic states.
fn expectPopulations(opt: zinq.quantum_dynamics.Options, expected: [2]f64, tolerance: f64) !void {
    var res = try solve(opt);
    defer res.deinit(gpa);

    for (expected, 0..) |population, i| {
        try std.testing.expectApproxEqAbs(population, res.observables.items[0].pop.?.at(i), tolerance);
    }
}

/// Runs the quantum dynamics of the input.
fn solve(opt: zinq.quantum_dynamics.Options) !zinq.quantum_dynamics.Result(f64) {
    return try zinq.quantum_dynamics.run(f64, std.testing.io, opt, false, gpa);
}
