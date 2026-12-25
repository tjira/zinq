//! Tests of vibrational eigenstates from imaginary-time propagation: analytic levels, degeneracy, orthogonality, and angular momentum.

const std = @import("std");
const zinq = @import("zinq");

const gpa = std.testing.allocator;

const solve = @import("../support.zig").solve;

/// Largest accepted deviation in Eh from analytic eigenvalues, given by the splitting error of the time step.
const ENERGY_TOLERANCE = 6e-8;

/// Largest accepted deviation in Eh of the kinetic and potential parts, whose splitting errors cancel only in their sum.
const SPLITTING_TOLERANCE = 7e-5;

/// Largest accepted deviation in Eh of the energies in cylindrical coordinates from an independent diagonalization.
const CYLINDRICAL_TOLERANCE = 3e-6;

/// Largest accepted deviation in Eh of the energies extrapolated to zero grid spacing from the exact ones, given by the next order.
const EXTRAPOLATION_TOLERANCE = 4e-4;

/// Largest accepted deviation of the equal populations of two coupled states.
const POPULATION_TOLERANCE = 2e-8;

/// Largest accepted overlap of two different normalized eigenstates.
const OVERLAP_TOLERANCE = 5e-12;

/// Search for the three lowest states of a one-dimensional harmonic oscillator with unit mass and frequency.
const reference = zinq.quantum_dynamics.Options{
    .potential = .{ .harmonic = .{} },
    .grid = .{ .bounds = &.{.{ -8, 8 }}, .npoint = 32 },
    .initial_conditions = .{ .position = &.{0.5}, .momentum = &.{0}, .gamma = &.{2} },
    .imaginary = .{ .nstate = 3 },
    .mass = &.{1},
    .iterations = 1500,
    .time_step = 0.02,
};

// Compares the three lowest energies of the harmonic oscillator with n + 1/2. The virial theorem of the oscillator divides every energy equally between the kinetic and potential part, and the mean position and momentum of an eigenstate vanish, which confirms the wavefunctions and not only their energies.
test "Harmonic Oscillator States Have the Energies n + 1/2 with Equal Kinetic and Potential Parts" {
    var res = try solve(reference);
    defer res.deinit(gpa);

    for (res.observables.items, 0..) |obs, n| {
        const half = 0.5 * (@as(f64, @floatFromInt(n)) + 0.5);

        try std.testing.expectApproxEqAbs(half, obs.ekin.?, SPLITTING_TOLERANCE);
        try std.testing.expectApproxEqAbs(half, obs.epot.?, SPLITTING_TOLERANCE);

        try std.testing.expectApproxEqAbs(2 * half, obs.etot.?, ENERGY_TOLERANCE);

        try std.testing.expectApproxEqAbs(0, obs.pos.?.at(0), OVERLAP_TOLERANCE);
        try std.testing.expectApproxEqAbs(0, obs.mom.?.at(0), OVERLAP_TOLERANCE);
    }
}

// Compares the four lowest levels of a Morse oscillator with the analytic formula w (n + 1/2) - w^2 (n + 1/2)^2 / 4D with the frequency w = a sqrt(2D/m). The distances between the levels decrease with the energy, which a harmonic approximation of the potential would miss.
test "Morse Oscillator Levels Match the Analytic Formula" {
    var opt = reference;

    opt.potential, opt.grid = .{ .{ .morse = .{ .D = 10, .a = 0.3 } }, .{ .bounds = &.{.{ -5, 11 }}, .npoint = 64 } };

    opt.imaginary = .{ .nstate = 4 };

    var res = try solve(opt);
    defer res.deinit(gpa);

    const w = 0.3 * @sqrt(20.0);

    for (res.observables.items, 0..) |obs, n| {
        const v = @as(f64, @floatFromInt(n)) + 0.5;

        try std.testing.expectApproxEqAbs(w * v - w * w * v * v / 40, obs.etot.?, ENERGY_TOLERANCE);
    }
}

// Calculates the six lowest states of an isotropic two-dimensional oscillator, whose levels 1, 2, and 3 are one, two, and three times degenerate. All members of a level must be found although they have the same energy, which requires that every new state is kept orthogonal to all the previous ones, so the overlaps of all pairs of states must vanish too.
test "Degenerate States of a Two-Dimensional Oscillator Are All Found and Orthonormal" {
    var opt = reference;

    opt.potential, opt.mass = .{ .{ .harmonic = .{ .k = &.{ 1, 1 } } }, &.{ 1, 1 } };

    opt.grid.bounds = &.{ .{ -8, 8 }, .{ -8, 8 } };

    opt.initial_conditions = .{ .position = &.{ 0.5, 0.3 }, .momentum = &.{ 0, 0 }, .gamma = &.{ 2, 1.5 } };

    opt.imaginary = .{ .nstate = 6 };

    var res = try solve(opt);
    defer res.deinit(gpa);

    for (res.observables.items, [_]f64{ 1, 2, 2, 3, 3, 3 }) |obs, energy| {
        try std.testing.expectApproxEqAbs(energy, obs.etot.?, ENERGY_TOLERANCE);
    }

    try expectOrthonormal(res, 0.5 * 0.5);
}

// Calculates vibrational states on two coupled electronic states. The potentials are equal and the coupling is constant, so the electronic part separates, and every level n + 1/2 of the oscillator is split into two levels lower and higher by the coupling. The population must be divided equally between the two electronic states, although the search starts in the first one only.
test "Constant Coupling of Two Equal Oscillators Splits Every Vibrational Level by Twice the Coupling" {
    var opt = reference;

    opt.potential = .{ .custom = .{ .matrix = &.{ &.{ "0.5*r1^2", "0.3" }, &.{ "0.3", "0.5*r1^2" } }, .ndim = 1 } };

    opt.imaginary = .{ .nstate = 4 };

    var res = try solve(opt);
    defer res.deinit(gpa);

    for (res.observables.items, [_]f64{ 0.2, 0.8, 1.2, 1.8 }) |obs, energy| {
        try std.testing.expectApproxEqAbs(energy, obs.etot.?, ENERGY_TOLERANCE);

        for (0..2) |i| try std.testing.expectApproxEqAbs(0.5, obs.pop.?.at(i), POPULATION_TOLERANCE);
    }

    try expectOrthonormal(res, 0.5);
}

// Calculates the lowest radial state of a three-dimensional isotropic oscillator for several angular momenta. The motion of the angles is replaced by the centrifugal potential J(J+1)/2mr^2, and the exact energy of the lowest state is J + 3/2. The wavefunction vanishes like r^(J+1) in the center, which the Fourier grid describes accurately only when J is not too small, so J starts at two.
test "Lowest Radial States of a Three-Dimensional Oscillator with Angular Momentum J Have the Energies J + 3/2" {
    var opt = reference;

    opt.grid, opt.imaginary = .{ .{ .bounds = &.{.{ 0, 8 }}, .npoint = 128 }, .{ .tolerance = 0.1 } };

    opt.initial_conditions = .{ .position = &.{1.5}, .momentum = &.{0}, .gamma = &.{2} };

    opt.time_step, opt.iterations = .{ 0.002, 6000 };

    for ([_]u32{ 2, 3, 4 }) |j| {
        opt.j_quantum_number = j;

        var res = try solve(opt);
        defer res.deinit(gpa);

        const energy = res.observables.items[0].etot.?;

        try std.testing.expectApproxEqAbs(@as(f64, @floatFromInt(j)) + 1.5, energy, ENERGY_TOLERANCE);
    }
}

// Calculates the two lowest states of a three-dimensional isotropic oscillator in cylindrical coordinates, where the angle about the axis is removed and only the states symmetric about the axis remain. The effective radial potential -1/8mr^2 is singular on the axis, but it is matched to the grid, so the error of the energies decreases with the square of the grid spacing. The energies are compared with those of a separate Python program, which diagonalizes the radial Hamiltonian on the same grid in the space of odd functions, and their extrapolation from two grids to zero spacing with the exact 3/2 and 5/2.
test "Cylindrical Coordinates Give the Energies of an Independent Diagonalization and the Exact Ones in the Limit of a Fine Grid" {
    var energies: [2][2]f64 = undefined;

    for (&energies, [_]u32{ 32, 64 }, [_]f64{ 1.54055243169775, 1.50991013720592 }) |*pair, npoint, expected| {
        var opt = reference;

        opt.potential, opt.mass = .{ .{ .harmonic = .{ .k = &.{ 1, 1 } } }, &.{ 1, 1 } };

        opt.grid = .{ .bounds = &.{ .{ -8, 8 }, .{ -8, 8 } }, .npoint = npoint, .cylindrical = true };

        opt.initial_conditions = .{ .position = &.{ 0.5, 0 }, .momentum = &.{ 0, 0 }, .gamma = &.{ 1, 1 } };

        opt.imaginary, opt.iterations, opt.time_step = .{ .{ .nstate = 2, .tolerance = 1 }, 3000, 0.005 };

        var res = try solve(opt);
        defer res.deinit(gpa);

        for (pair, res.observables.items, 0..) |*energy, obs, quanta| {
            energy.* = obs.etot.?;

            try std.testing.expectApproxEqAbs(expected + @as(f64, @floatFromInt(quanta)), energy.*, CYLINDRICAL_TOLERANCE);
        }
    }

    for (energies[0], energies[1], [_]f64{ 1.5, 2.5 }) |coarse, fine, exact| {
        try std.testing.expectApproxEqAbs(exact, (4 * fine - coarse) / 3, EXTRAPOLATION_TOLERANCE);
    }
}

/// Expects the overlaps of all pairs of states to form the unit matrix, with the volume of one grid cell as the integration weight.
fn expectOrthonormal(res: zinq.quantum_dynamics.Result(f64), volume: f64) !void {
    for (res.wavefunctions.items, 0..) |bra, i| for (res.wavefunctions.items, 0..) |ket, j| {
        var overlap = std.math.Complex(f64).init(0, 0);

        for (bra.data, ket.data) |a, b| overlap = overlap.add(a.conjugate().mul(b));

        try std.testing.expectApproxEqAbs(if (i == j) @as(f64, 1) else 0, overlap.re * volume, OVERLAP_TOLERANCE);

        try std.testing.expectApproxEqAbs(0, overlap.im * volume, OVERLAP_TOLERANCE);
    };
}
