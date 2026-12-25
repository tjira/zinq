//! Tests of absorbing boundaries, energy-resolved reaction probabilities, and cross sections against analytic scattering theory.

const std = @import("std");
const zinq = @import("zinq");

const gpa = std.testing.allocator;

/// Largest accepted deviation of quantities that are equal in exact arithmetic.
const TOLERANCE = 1e-13;

/// Largest accepted deviation of the transmission of a free particle from one.
const FREE_TOLERANCE = 1e-6;

/// Largest accepted deviation of the norm of a resting packet in an absorbing boundary from the exact decay.
const DECAY_TOLERANCE = 5e-12;

/// Largest accepted deviation of absorbed populations from those on a large grid.
const ABSORPTION_TOLERANCE = 5e-8;

/// Largest accepted deviation of the sum of transmission and reflection from one.
const TOTAL_TOLERANCE = 1e-3;

/// Largest accepted deviation of the total radial probability from one, limited by particles that return late.
const RADIAL_TOLERANCE = 8e-3;

/// Largest accepted relative deviation of the cross section from the inverse transverse density of the packet.
const AREA_TOLERANCE = 6e-3;

/// Largest accepted deviation of probabilities, limited by the absorbing boundaries and the finite propagation time.
const PROBABILITY_TOLERANCE = 7e-4;

/// Free packet with unit mass and kinetic energies around 4.5 Eh between two absorbing boundaries.
const free = zinq.quantum_dynamics.Options{
    .potential = .{ .harmonic = .{ .k = &.{0} } },
    .grid = .{ .bounds = &.{.{ -60, 60 }}, .npoint = 512 },
    .initial_conditions = .{ .position = &.{-12}, .momentum = &.{3}, .gamma = &.{0.3} },
    .absorbing_potential = .{ .bounds = &.{.{ -25, 25 }}, .exponent = 0.03 },
    .flux_analysis = .{ .flux_bounds = &.{.{ -55, 20 }}, .e_min = 3, .e_max = 6, .npoint = 7 },
    .mass = &.{1},
    .iterations = 3000,
    .time_step = 0.05,
};

/// Packet crossing the avoided crossing of the first Tully model between two absorbing boundaries.
const tully = zinq.quantum_dynamics.Options{
    .potential = .{ .tully_1 = .{} },
    .grid = .{ .bounds = &.{.{ -24, 24 }}, .npoint = 512 },
    .initial_conditions = .{ .position = &.{-9}, .momentum = &.{24}, .gamma = &.{12}, .adiabatic = true },
    .absorbing_potential = .{ .bounds = &.{.{ -15, 15 }}, .exponent = 0.003, .track_population = true },
    .flux_analysis = .{ .flux_bounds = &.{.{ -14, 14 }}, .e_min = 0.1, .e_max = 0.2, .npoint = 3 },
    .mass = &.{2000},
    .adiabatic = true,
    .iterations = 1500,
    .time_step = 4,
};

/// Packet approaching a repulsive center with a second state coupled at small distances, analysed on a logarithmic energy scale.
const radial = zinq.quantum_dynamics.Options{
    .potential = .{ .custom = .{
        .matrix = &.{ &.{ "5*exp(-r1)", "0.8*exp(-(r1-2)^2)" }, &.{ "0.8*exp(-(r1-2)^2)", "5*exp(-r1)-0.2" } },
        .ndim = 1,
    } },
    .grid = .{ .bounds = &.{.{ 0, 60 }}, .npoint = 256 },
    .initial_conditions = .{ .position = &.{18}, .momentum = &.{-1.5}, .gamma = &.{0.3} },
    .absorbing_potential = .{ .bounds = &.{.{ 0, 28 }}, .exponent = 0.015 },
    .flux_analysis = .{ .flux_bounds = &.{.{ 0.3, 25 }}, .e_min = 0.5, .e_max = 2, .npoint = 3, .logarithmic = true },
    .mass = &.{1},
    .iterations = 2000,
    .time_step = 0.05,
};

// Calculates the probability that a free particle passes a surface in front of it. Nothing can reflect it, so the probability is one at every energy contained in the packet. The packet holds very different amounts of the individual energies, so the result is right only if the flux is divided by the correct energy distribution of the initial packet.
test "Free Particle Is Transmitted with Unit Probability at Every Energy" {
    var res = try solve(free);
    defer res.deinit(gpa);

    for (res.cross_section.?.data) |probability| try std.testing.expectApproxEqAbs(1, probability, FREE_TOLERANCE);
}

// Compares the probability of passing the Eckart barrier V / cosh^2(x) with its analytic formula at energies from two thirds to four thirds of the height of the barrier. The left surface lies behind the absorbing boundary, where the reflected part has already vanished, so only the transmitted part is counted. Classical mechanics would give zero below and one above the barrier, so the comparison confirms tunneling and the reflection above the barrier. When the left surface is moved between the packet and its boundary, the reflected part is counted too, and the sum must be one.
test "Transmission Through an Eckart Barrier Matches the Analytic Tunneling Probability" {
    var opt = free;

    opt.potential = .{ .custom = .{ .matrix = &.{&.{"4.5/cosh(r1)^2"}}, .ndim = 1 } };

    var res = try solve(opt);
    defer res.deinit(gpa);

    for (res.cross_section.?.data, 0..) |probability, i| {
        const k = @sqrt(2 * (3 + 0.5 * @as(f64, @floatFromInt(i))));

        const open, const barrier = .{ std.math.sinh(std.math.pi * k), std.math.cosh(0.5 * std.math.pi * @sqrt(@as(f64, 35))) };

        try std.testing.expectApproxEqAbs(open * open / (open * open + barrier * barrier), probability, PROBABILITY_TOLERANCE);
    }

    opt.flux_analysis.?.flux_bounds = &.{.{ -20, 20 }};

    var both = try solve(opt);
    defer both.deinit(gpa);

    for (both.cross_section.?.data) |probability| try std.testing.expectApproxEqAbs(1, probability, TOTAL_TOLERANCE);
}

// Compares the probabilities of leaving the crossing of the first Tully model on each adiabatic state with numbers from a separate Python program, which solves the stationary Schrödinger equation at every energy by integrating the coupled equations through the crossing. The energy is the kinetic energy of the incoming particle, whose lower state lies 0.01 Eh below zero. The two methods have nothing in common, neither time nor a packet. The reflected part is negligible at these energies, so the two probabilities must also add up to one.
test "State-Resolved Transmission of the First Tully Model Matches Stationary Scattering Theory" {
    var res = try solve(tully);
    defer res.deinit(gpa);

    const reference = [_][2]f64{
        .{ 0.50679010639172, 0.49320988382984 },
        .{ 0.38751509234454, 0.61248490598952 },
        .{ 0.31230907634693, 0.68769092316224 },
    };

    for (reference, 0..) |expected, i| {
        for (expected, 0..) |probability, state| {
            try std.testing.expectApproxEqAbs(probability, res.cross_section.?.at(i, state), PROBABILITY_TOLERANCE);
        }
    }
}

// Compares the norm of a very heavy packet inside an absorbing boundary with the integral of its density times exp(-2 W t) for the strength W = exp(0.5 d) - 1 at the distance d behind the start of the boundary. The packet does not move, so its density at every point decays on its own and the result is known for any time.
test "Absorbing Boundary Removes a Resting Packet with the Rate Given by Its Strength" {
    var opt = free;

    opt.initial_conditions, opt.mass = .{ .{ .position = &.{3}, .momentum = &.{0}, .gamma = &.{1} }, &.{1e12} };

    opt.grid, opt.absorbing_potential = .{ .{ .bounds = &.{.{ -8, 8 }}, .npoint = 64 }, .{ .bounds = &.{.{ -8, 2 }}, .exponent = 0.5 } };

    opt.flux_analysis, opt.iterations = .{ null, 10 };

    var res = try solve(opt);
    defer res.deinit(gpa);

    var expected: f64 = 0;

    for (0..64) |i| {
        const x = -8 + 0.25 * @as(f64, @floatFromInt(i));

        const strength = @exp(0.5 * @max(0, x - 2)) - 1;

        expected += 0.25 / @sqrt(std.math.pi) * @exp(-(x - 3) * (x - 3) - 2 * strength * 10 * opt.time_step);
    }

    try std.testing.expectApproxEqAbs(expected, res.observables.items[0].norm.?, DECAY_TOLERANCE);
}

// Compares the populations of the first Tully model on a grid with absorbing boundaries with those on a grid so large that the packet never reaches its end. The packet is almost completely absorbed, but the absorbed parts are added to the populations of their states, so the populations must agree with the large grid and their sum must stay one exactly.
test "Absorbed Populations of the First Tully Model Equal the Populations on a Large Grid" {
    var opt = tully;

    opt.flux_analysis, opt.initial_conditions.gamma = .{ null, &.{2} };

    var absorbed = try solve(opt);
    defer absorbed.deinit(gpa);

    opt.absorbing_potential, opt.grid = .{ null, .{ .bounds = &.{.{ -96, 96 }}, .npoint = 2048 } };

    var complete = try solve(opt);
    defer complete.deinit(gpa);

    const actual, const expected = .{ absorbed.observables.items[0], complete.observables.items[0] };

    try std.testing.expect(actual.norm.? < 0.1);

    try std.testing.expectApproxEqAbs(1, actual.pop.?.at(0) + actual.pop.?.at(1), TOLERANCE);

    for (0..2) |i| try std.testing.expectApproxEqAbs(expected.pop.?.at(i), actual.pop.?.at(i), ABSORPTION_TOLERANCE);
}

// Stops a propagation when the absorbing boundaries have removed 99 percent of the packet. The autocorrelation function has one value for every step, so it must be shorter than for the complete propagation and equal to its beginning, and the remaining norm must be just below the limit.
test "Propagation Stops When the Norm Falls Below the Limit" {
    var opt = free;

    opt.flux_analysis, opt.spectrum = .{ null, .{} };

    var complete = try solve(opt);
    defer complete.deinit(gpa);

    opt.absorbing_potential.?.stop_norm = 0.01;

    var stopped = try solve(opt);
    defer stopped.deinit(gpa);

    const norm = stopped.observables.items[0].norm.?;

    try std.testing.expect(norm < 0.01 and norm > 0.0095);

    try std.testing.expect(stopped.acf.?.length() < complete.acf.?.length());

    for (stopped.acf.?.data, complete.acf.?.data[0..stopped.acf.?.length()]) |a, b| {
        try std.testing.expectApproxEqAbs(b.re, a.re, TOLERANCE);
        try std.testing.expectApproxEqAbs(b.im, a.im, TOLERANCE);
    }
}

// Calculates the cross section of free particles with a Gaussian profile perpendicular to the motion. All particles pass, so the cross section is the inverse of the density in the center of the profile, sqrt(pi/gamma) for one perpendicular coordinate and pi/gamma for the radial coordinate of a cylindrical one. The narrow energy distribution of the slow perpendicular motion is the only approximation.
test "Cross Section of Free Particles Is the Inverse Transverse Density in Planar and Cylindrical Coordinates" {
    var opt = free;

    opt.potential, opt.mass = .{ .{ .harmonic = .{ .k = &.{ 0, 0 } } }, &.{ 1, 50 } };

    opt.initial_conditions = .{ .position = &.{ -12, 0 }, .momentum = &.{ 3, 0 }, .gamma = &.{ 0.3, 0.5 } };

    opt.absorbing_potential = .{ .bounds = &.{ .{ -22, 22 }, .{ -15, 15 } }, .exponent = 0.08 };

    opt.flux_analysis.?.flux_bounds = &.{ .{ -39, 18 }, .{ -14, 14 } };

    opt.flux_analysis.?.npoint = 3;

    for ([_]bool{ false, true }, [_]f64{ @sqrt(2.0 * std.math.pi), 2 * std.math.pi }) |cylindrical, area| {
        opt.grid = .{ .bounds = &.{ .{ -40, 40 }, .{ -16, 16 } }, .npoint = 128, .cylindrical = cylindrical };

        var res = try solve(opt);
        defer res.deinit(gpa);

        for (res.cross_section.?.data) |sigma| try std.testing.expectApproxEqAbs(1, sigma / area, AREA_TOLERANCE);
    }
}

// Compares the cross section summed over partial waves with the formula pi/k^2 sum (2J+1) P_J evaluated here from separate calculations for every angular momentum. Every particle returns from the repulsive center in one of the two states, so the probabilities of every separate calculation must also add up to one, except at the lowest energy, where the slow particles have not all returned yet. With a step of two, only every second partial wave is calculated and the sum is replaced by the trapezoidal rule, whose weights 1.5, 2, and 1.5 for the five partial waves are applied here too. Several threads are used, so no partial wave may be lost or counted twice.
test "Partial-Wave Cross Section Equals the Weighted Sum of Separate Angular Momenta" {
    const waves = [_][]const u32{ &.{ 0, 1, 2, 3, 4 }, &.{ 0, 2, 4 } };

    for (waves, [_][]const f64{ &.{ 1, 1, 1, 1, 1 }, &.{ 1.5, 2, 1.5 } }, [_]u32{ 1, 2 }) |momenta, weights, step| {
        var opt = radial;

        var expected: [3][2]f64 = @splat(.{ 0, 0 });

        for (momenta, weights) |j, weight| {
            opt.j_quantum_number = j;

            var res = try solve(opt);
            defer res.deinit(gpa);

            for (1..3) |i| {
                try std.testing.expectApproxEqAbs(1, res.cross_section.?.at(i, 0) + res.cross_section.?.at(i, 1), RADIAL_TOLERANCE);
            }

            for (&expected, 0..) |*row, i| for (row, 0..) |*sigma, state| {
                const energy = opt.flux_analysis.?.e_min * std.math.pow(f64, 2, @floatFromInt(i));

                sigma.* += weight * std.math.pi / (2 * energy) * @as(f64, @floatFromInt(2 * j + 1)) * res.cross_section.?.at(i, state);
            };
        }

        opt.partial_waves = .{ .max = 4, .step = step, .threads = 2 };

        var total = try solve(opt);
        defer total.deinit(gpa);

        for (expected, 0..) |row, i| for (row, 0..) |sigma, state| {
            try std.testing.expectApproxEqAbs(sigma, total.cross_section.?.at(i, state), TOLERANCE);
        };
    }
}

// Compares the cross section of the transition with the largest angular momentum found automatically with the one calculated with the fixed limit of 60, far above the automatic one of 42. The coupling acts only at small distances, which particles with a large angular momentum cannot reach, so the sum over partial waves converges and the automatic number must be sufficient.
test "Automatic Number of Partial Waves Converges the Cross Section of a Short-Range Transition" {
    var opt = radial;

    opt.partial_waves = .{ .max = 60, .threads = 2 };

    var complete = try solve(opt);
    defer complete.deinit(gpa);

    opt.partial_waves.?.max = null;

    var automatic = try solve(opt);
    defer automatic.deinit(gpa);

    for (0..3) |i| {
        const sigma = complete.cross_section.?.at(i, 1);

        try std.testing.expect(sigma > 1e-2);

        try std.testing.expectApproxEqAbs(1, automatic.cross_section.?.at(i, 1) / sigma, TOLERANCE);
    }
}

/// Runs the quantum dynamics of the input.
fn solve(opt: zinq.quantum_dynamics.Options) !zinq.quantum_dynamics.Result(f64) {
    return try zinq.quantum_dynamics.run(f64, std.testing.io, opt, false, gpa);
}
