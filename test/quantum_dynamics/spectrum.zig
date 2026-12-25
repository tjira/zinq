//! Tests of the autocorrelation function and its spectrum for wavepackets with analytic solutions.

const std = @import("std");
const zinq = @import("zinq");

const Complex = std.math.Complex;

const gpa = std.testing.allocator;

/// Largest accepted deviation of quantities that are equal in exact arithmetic.
const TOLERANCE = 1e-13;

/// Largest accepted deviation from analytic results, given by the splitting error of the time step.
const TIME_STEP_TOLERANCE = 6e-6;

/// Largest accepted deviation of the autocorrelation function per unit of time, given by the phase error of the time step.
const PHASE_TOLERANCE = 2e-6;

/// Displacement of the packet from the minimum of the oscillator in Bohr.
const DISPLACEMENT = 1.2;

/// Initial momentum of the packet in atomic units.
const MOMENTUM = 0.7;

/// Average number of vibrational quanta in the packet, (x^2 + p^2) / 2.
const QUANTA = 0.5 * (DISPLACEMENT * DISPLACEMENT + MOMENTUM * MOMENTUM);

/// Coherent state of a harmonic oscillator with unit mass and frequency, propagated for ten periods.
const reference = zinq.quantum_dynamics.Options{
    .potential = .{ .harmonic = .{} },
    .grid = .{ .bounds = &.{.{ -10, 10 }}, .npoint = 64 },
    .initial_conditions = .{ .position = &.{DISPLACEMENT}, .momentum = &.{MOMENTUM}, .gamma = &.{1} },
    .spectrum = .{ .padding = 20000 },
    .mass = &.{1},
    .iterations = 12567,
    .time_step = 0.005,
};

// Compares the autocorrelation function of a displaced ground state of the harmonic oscillator with its analytic form exp(-it/2 - s(1 - exp(-it))) with s = (x^2 + p^2)/2 at every time. The function starts at one and returns to the same absolute value after every period, and its phase contains the zero-point energy. The complex values are compared and the initial packet has a momentum, so an overlap without the complex conjugation would be noticed.
test "Autocorrelation Function of a Coherent State Matches the Analytic Formula" {
    var res = try solve(reference);
    defer res.deinit(gpa);

    try std.testing.expectEqual(reference.iterations + 1, res.acf.?.length());

    try std.testing.expectApproxEqAbs(1, res.acf.?.at(0).re, TOLERANCE);

    for (res.acf.?.data, 0..) |value, i| {
        const t = reference.time_step * @as(f64, @floatFromInt(i));

        const expected = std.math.complex.exp(Complex(f64).init(-QUANTA * (1 - @cos(t)), -0.5 * t - QUANTA * @sin(t)));

        try std.testing.expectApproxEqAbs(expected.re, value.re, PHASE_TOLERANCE * @max(1, t));
        try std.testing.expectApproxEqAbs(expected.im, value.im, PHASE_TOLERANCE * @max(1, t));
    }
}

// Integrates every line of the spectrum of the same coherent state. The lines lie at the energies n + 1/2 of the oscillator, and the integral of a line is the population of its eigenstate in the packet. In a coherent state the populations follow the Poisson distribution with the mean (x^2 + p^2)/2. The integral of the whole spectrum must be one, the norm of the packet, and the center of gravity of every line is compared with the exact energy, which confirms the energy axis.
test "Spectrum of a Coherent State Has Lines at n + 1/2 with Poisson-Distributed Intensities" {
    var res = try solve(reference);
    defer res.deinit(gpa);

    const spectrum = res.spectrum.?;

    const step = 2 * std.math.pi / (reference.time_step * @as(f64, @floatFromInt(spectrum.length())));

    var total: f64, var lines: [5][2]f64 = .{ 0, @splat(.{ 0, 0 }) };

    for (spectrum.data, 0..) |intensity, i| {
        const energy = -std.math.pi / reference.time_step + step * @as(f64, @floatFromInt(i));

        total += intensity * step;

        if (energy <= 0 or energy >= lines.len) continue;

        lines[@intFromFloat(energy)][0] += intensity * step;

        lines[@intFromFloat(energy)][1] += intensity * step * energy;
    }

    try std.testing.expectApproxEqAbs(1, total, TOLERANCE);

    var population: f64 = @exp(-QUANTA);

    for (lines, 0..) |line, n| {
        try std.testing.expectApproxEqAbs(population, line[0], TIME_STEP_TOLERANCE);

        try std.testing.expectApproxEqAbs(@as(f64, @floatFromInt(n)) + 0.5, line[1] / line[0], TIME_STEP_TOLERANCE);

        population *= QUANTA / @as(f64, @floatFromInt(n + 1));
    }
}

/// Runs the quantum dynamics of the input.
fn solve(opt: zinq.quantum_dynamics.Options) !zinq.quantum_dynamics.Result(f64) {
    return try zinq.quantum_dynamics.run(f64, std.testing.io, opt, false, gpa);
}
