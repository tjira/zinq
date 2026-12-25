//! Tests of Ehrenfest dynamics: electronic populations, equal results in both representations, and energy conservation.

const std = @import("std");
const zinq = @import("zinq");

const gpa = std.testing.allocator;

/// Largest accepted deviation of quantities that are equal in exact arithmetic.
const TOLERANCE = 1e-11;

/// Largest accepted deviation in atomic units from results without an error of the time step.
const TIME_STEP_TOLERANCE = 1.5e-4;

/// Largest accepted deviation of the populations from those of a wavepacket, given by the time steps of both methods.
const QUANTUM_TOLERANCE = 1e-8;

/// Largest accepted energy change in Eh in the diabatic basis and with the NACV, HST, and NPI couplings.
const CONSERVATION_TOLERANCES = [_]f64{ 4e-5, 4.5e-4, 1e-6, 6e-7 };

/// Trajectory crossing the avoided crossing of the first Tully model in the diabatic representation.
const tully = zinq.classical_dynamics.Options{
    .potential = .{ .tully_1 = .{} },
    .initial_conditions = .{ .position = &.{-6}, .momentum = &.{20} },
    .nonadiabatic = .{ .ehrenfest = .{} },
    .mass = &.{2000},
    .adiabatic = false,
    .iterations = 60000,
    .time_step = 0.02,
    .trajectories = 1,
};

// Compares the populations of two harmonic states with a constant coupling and a constant energy difference with the Rabi formula. The states have the same shape, so the coupled electrons do not influence the nuclear motion, and the electronic equation has an analytic solution. The populations must add up to one, and the default integrator with ten substeps must solve the equation almost exactly.
test "Ehrenfest Populations of Two Parallel States with a Constant Coupling Follow the Rabi Formula" {
    var opt = tully;

    opt.potential = .{ .custom = .{ .matrix = &.{ &.{ "0.5*r1^2", "0.3" }, &.{ "0.3", "0.5*r1^2+0.8" } }, .ndim = 1 } };

    opt.initial_conditions, opt.iterations = .{ .{ .position = &.{0}, .momentum = &.{0} }, 37 };

    var res = try solve(opt);
    defer res.deinit(gpa);

    const transferred = 0.36 * @sin(0.5 * 37 * 0.02) * @sin(0.5 * 37 * 0.02);

    try std.testing.expectApproxEqAbs(transferred, res.observables.pop.?.at(1), TOLERANCE);

    try std.testing.expectApproxEqAbs(1 - transferred, res.observables.pop.?.at(0), TOLERANCE);
}

// Compares the final position, momentum, and populations of the first Tully model with numbers from a separate Python program, which solves the same equations by an adaptive integrator of a high order. The diabatic representation and the adiabatic one with each of its three coupling schemes describe the same motion, so all four must agree with the numbers up to the error of the time step. The adiabatic states are exchanged by the crossing, so their populations have the opposite order.
test "Ehrenfest Dynamics of the First Tully Model Matches an Independent Solution in Every Representation" {
    try expectFinalState(tully, .{ 5.65551280478656, 18.97504119254646, 0.49938143843353, 0.50061856156647 });

    for ([_]zinq.electronic_propagation.CouplingOptions{ .{ .hst = .{} }, .{ .nacv = .{} }, .{ .npi = .{} } }) |coupling| {
        var opt = tully;

        opt.adiabatic, opt.nonadiabatic = .{ true, .{ .ehrenfest = .{ .coupling = coupling } } };

        try expectFinalState(opt, .{ 5.65551280478656, 18.97504119254646, 0.50061856156647, 0.49938143843353 });
    }
}

// Compares the populations of the linear crossing that depends only on time with those of a wavepacket. The nuclei do not influence the electrons in this model, so the classical and the quantum description solve the same electronic equation and must agree up to the errors of their time steps.
test "Ehrenfest Populations of the Time-Dependent Linear Crossing Equal the Quantum Ones" {
    const potential = zinq.potential.Options{ .time_linear = .{ .a = 4, .g = 1 } };

    var quantum = try zinq.quantum_dynamics.run(f64, std.testing.io, .{
        .potential = potential,
        .grid = .{ .bounds = &.{.{ -8, 8 }}, .npoint = 16 },
        .initial_conditions = .{ .position = &.{0}, .momentum = &.{0}, .gamma = &.{1}, .adiabatic = true },
        .mass = &.{1},
        .adiabatic = true,
        .iterations = 16000,
        .time_step = 0.0005,
    }, false, gpa);

    defer quantum.deinit(gpa);

    for ([_]zinq.electronic_propagation.CouplingOptions{ .{ .hst = .{} }, .{ .npi = .{} } }) |coupling| {
        var opt = tully;

        opt.potential, opt.adiabatic, opt.nonadiabatic = .{ potential, true, .{ .ehrenfest = .{ .coupling = coupling } } };

        opt.iterations, opt.time_step = .{ 80000, 0.0001 };

        var classical = try solve(opt);
        defer classical.deinit(gpa);

        const expected, const actual = .{ quantum.observables.items[0].pop.?, classical.observables.pop.? };

        for (0..2) |i| try std.testing.expectApproxEqAbs(expected.at(i), actual.at(i), QUANTUM_TOLERANCE);
    }
}

// Follows the total energy, the sum of the kinetic energy and the average electronic energy, of a trajectory at the conical intersection of the Jahn-Teller model. The mean-field force contains a part from the coupling of the states, without which the energy would change during every transfer of population. The error must fall at least five times when the time step is ten times shorter, and it is much smaller for the couplings that come from the overlap of the states at two steps. The trajectory passes around the intersection, where the signs of the calculated eigenvectors can change, so the energy is conserved only if the signs are kept continuous.
test "Ehrenfest Dynamics Conserves the Energy at a Conical Intersection in Both Representations" {
    const couplings = [_]?zinq.electronic_propagation.CouplingOptions{ null, .{ .nacv = .{} }, .{ .hst = .{} }, .{ .npi = .{} } };

    for (couplings, CONSERVATION_TOLERANCES) |coupling, tolerance| {
        var opt = tully;

        opt.potential, opt.mass, opt.adiabatic = .{ .{ .jahn_teller = .{} }, &.{ 1, 1 }, coupling != null };

        opt.initial_conditions = .{ .position = &.{ 1, 0.3 }, .momentum = &.{ -1, 0 }, .state = 1 };

        opt.nonadiabatic = .{ .ehrenfest = .{ .coupling = coupling } };

        var energies: [3]f64 = undefined;

        for (&energies, [_]u32{ 0, 400, 4000 }) |*energy, iterations| {
            opt.iterations, opt.time_step = .{ iterations, 4 / @as(f64, @floatFromInt(@max(iterations, 1))) };

            var res = try solve(opt);
            defer res.deinit(gpa);

            energy.* = res.observables.ekin.? + res.observables.epot.?;

            if (iterations > 0) try std.testing.expect(res.observables.pop.?.at(0) > 0.02 and res.observables.pop.?.at(1) > 0.02);
        }

        try std.testing.expectApproxEqAbs(energies[0], energies[2], tolerance);

        try std.testing.expect(@abs(energies[2] - energies[0]) < 0.2 * @abs(energies[1] - energies[0]));
    }
}

/// Expects the final position, momentum, and populations of both states.
fn expectFinalState(opt: zinq.classical_dynamics.Options, expected: [4]f64) !void {
    var res = try solve(opt);
    defer res.deinit(gpa);

    const actual = .{ res.position.at(0, 0), res.momentum.at(0, 0), res.observables.pop.?.at(0), res.observables.pop.?.at(1) };

    inline for (0..4) |i| try std.testing.expectApproxEqAbs(expected[i], actual[i], TIME_STEP_TOLERANCE);

    try std.testing.expectApproxEqAbs(1, actual[2] + actual[3], TOLERANCE);
}

/// Runs the classical dynamics of the input.
fn solve(opt: zinq.classical_dynamics.Options) !zinq.classical_dynamics.Result(f64) {
    return try zinq.classical_dynamics.run(f64, std.testing.io, opt, false, gpa);
}
