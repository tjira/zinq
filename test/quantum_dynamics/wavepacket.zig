//! Tests of real-time wavepackets on one surface: exact free and harmonic motion, conservation laws, and separable dimensions.

const std = @import("std");
const zinq = @import("zinq");

const Complex = std.math.Complex;

const gpa = std.testing.allocator;

const Files = @import("../support.zig").Files;
const changed = @import("../support.zig").changed;
const solve = @import("../support.zig").solve;

/// Largest accepted deviation in atomic units of quantities that are equal in exact arithmetic.
const TOLERANCE = 1e-13;

/// Largest accepted deviation of the ratio of the energy errors of two time steps from the ratio of a second-order method.
const ORDER_TOLERANCE = 2e-3;

/// Displaced packet with a momentum in an anisotropic two-dimensional oscillator with two different masses.
const oscillator = zinq.quantum_dynamics.Options{
    .potential = .{ .harmonic = .{ .k = &.{ 1, 0.3 } } },
    .grid = .{ .bounds = &.{ .{ -10, 10 }, .{ -12, 12 } }, .npoint = 64 },
    .initial_conditions = .{ .position = &.{ 1.2, -0.7 }, .momentum = &.{ -0.5, 0.9 }, .gamma = &.{ 1.5, 0.8 } },
    .mass = &.{ 1, 2 },
    .iterations = 40,
    .time_step = 0.1,
};

/// Packet displaced from the minimum of a strongly anharmonic Morse oscillator.
const morse = zinq.quantum_dynamics.Options{
    .potential = .{ .morse = .{ .D = 10, .a = 0.3 } },
    .grid = .{ .bounds = &.{.{ -6, 14 }}, .npoint = 128 },
    .initial_conditions = .{ .position = &.{1}, .momentum = &.{0.5}, .gamma = &.{1.3} },
    .mass = &.{1},
    .iterations = 50,
    .time_step = 0.04,
};

// The finite widths add gamma/4m to the kinetic and k/4 gamma to the potential energy of a classical particle.
test "Expectation Values of a Gaussian Packet in a Two-Dimensional Oscillator Match the Analytic Formulas" {
    const opt = changed(oscillator, .{ .iterations = 0 });

    var res = try solve(opt);
    defer res.deinit(gpa);

    const obs, const ic = .{ res.observables.items[0], opt.initial_conditions };

    var ekin: f64, var epot: f64 = .{ 0, 0 };

    for (ic.position, ic.momentum, ic.gamma, opt.mass, opt.potential.harmonic.k, 0..) |x, p, gamma, m, k, i| {
        try std.testing.expectApproxEqAbs(x, obs.pos.?.at(i), TOLERANCE);
        try std.testing.expectApproxEqAbs(p, obs.mom.?.at(i), TOLERANCE);

        ekin += p * p / (2 * m) + gamma / (4 * m);

        epot += k * x * x / 2 + k / (4 * gamma);
    }

    try std.testing.expectApproxEqAbs(ekin, obs.ekin.?, TOLERANCE);
    try std.testing.expectApproxEqAbs(epot, obs.epot.?, TOLERANCE);

    try std.testing.expectApproxEqAbs(1, obs.norm.?, TOLERANCE);
}

// The kinetic propagator is exact without a potential for a step of any length.
test "Free Gaussian Packet Matches the Analytic Moving and Spreading Wavefunction" {
    const opt = zinq.quantum_dynamics.Options{
        .potential = .{ .harmonic = .{ .k = &.{0} } },
        .grid = .{ .bounds = &.{.{ -30, 40 }}, .npoint = 256 },
        .initial_conditions = .{ .position = &.{-3}, .momentum = &.{2}, .gamma = &.{0.8} },
        .mass = &.{1.5},
        .iterations = 3,
        .time_step = 1.5,
    };

    var res = try solve(opt);
    defer res.deinit(gpa);

    for (res.wavefunctions.items[0].rowSlice(0), 0..) |amplitude, i| {
        const expected = freeGaussian(-30 + 70 * @as(f64, @floatFromInt(i)) / 256, opt);

        try std.testing.expectApproxEqAbs(expected.re, amplitude.re, TOLERANCE);
        try std.testing.expectApproxEqAbs(expected.im, amplitude.im, TOLERANCE);
    }
}

// The potential half steps and the kinetic step act on the center of the packet like the kicks and the drift of the Verlet integrator.
test "Center of a Packet in a Two-Dimensional Oscillator Follows the Classical Verlet Trajectory" {
    var quantum = try solve(oscillator);
    defer quantum.deinit(gpa);

    const trajectory = zinq.classical_dynamics.Options{
        .potential = oscillator.potential,
        .initial_conditions = .{
            .position = oscillator.initial_conditions.position,
            .momentum = oscillator.initial_conditions.momentum,
        },
        .mass = oscillator.mass,
        .iterations = oscillator.iterations,
        .time_step = oscillator.time_step,
        .trajectories = 1,
    };

    var classical = try solve(trajectory);
    defer classical.deinit(gpa);

    for (0..2) |i| {
        try std.testing.expectApproxEqAbs(classical.position.at(0, i), quantum.observables.items[0].pos.?.at(i), TOLERANCE);
        try std.testing.expectApproxEqAbs(classical.momentum.at(0, i), quantum.observables.items[0].mom.?.at(i), TOLERANCE);
    }
}

// Every step is unitary, and the symmetric splitting is a second-order method.
test "Norm Is Conserved and the Energy Error of a Morse Packet Falls with the Square of the Time Step" {
    var opt = changed(morse, .{ .iterations = 0 });

    const exact = try totalEnergy(opt);

    var errors: [3]f64 = undefined;

    for (&errors, [_]u32{ 1, 2, 4 }) |*err, factor| {
        opt.iterations, opt.time_step = .{ factor * morse.iterations, morse.time_step / @as(f64, @floatFromInt(factor)) };

        err.* = try totalEnergy(opt) - exact;
    }

    try std.testing.expect(@abs(errors[0]) > 1e-6);

    try std.testing.expectApproxEqAbs(4, errors[0] / errors[1], ORDER_TOLERANCE);
    try std.testing.expectApproxEqAbs(4, errors[1] / errors[2], ORDER_TOLERANCE);
}

// Without a coupling the wavefunction stays a product.
test "Packet in a Separable Two-Dimensional Potential Equals the Product of One-Dimensional Packets" {
    const forms = [_][]const u8{ "10*(1-exp(-0.3*r1))^2", "0.1*r1^4" };

    const bounds, const mass = .{ [_][2]f64{ .{ -6, 14 }, .{ -7, 7 } }, [_]f64{ 1, 2.5 } };

    const position, const momentum, const gamma = .{ [_]f64{ 1, -0.8 }, [_]f64{ 0.5, 0.7 }, [_]f64{ 1.3, 0.9 } };

    var opt = changed(morse, .{ .grid = .{ .bounds = &bounds, .npoint = 64 }, .mass = &mass });

    opt.initial_conditions = .{ .position = &position, .momentum = &momentum, .gamma = &gamma };

    opt.potential = .{ .custom = .{ .matrix = &.{&.{"10*(1-exp(-0.3*r1))^2+0.1*r2^4"}}, .ndim = 2 } };

    var plane = try solve(opt);
    defer plane.deinit(gpa);

    var lines: [2]zinq.quantum_dynamics.Result(f64) = undefined;

    for (&lines, 0..) |*line, i| {
        opt.grid.bounds, opt.mass = .{ bounds[i..][0..1], mass[i..][0..1] };

        opt.initial_conditions = .{ .position = position[i..][0..1], .momentum = momentum[i..][0..1], .gamma = gamma[i..][0..1] };

        opt.potential = .{ .custom = .{ .matrix = &.{&.{forms[i]}}, .ndim = 1 } };

        line.* = try solve(opt);
    }

    defer for (&lines) |*line| line.deinit(gpa);

    for (plane.wavefunctions.items[0].rowSlice(0), 0..) |amplitude, i| {
        const product = lines[0].wavefunctions.items[0].at(0, i / 64).mul(lines[1].wavefunctions.items[0].at(0, i % 64));

        try std.testing.expectApproxEqAbs(product.re, amplitude.re, TOLERANCE);
        try std.testing.expectApproxEqAbs(product.im, amplitude.im, TOLERANCE);
    }
}

// The options only trade memory for time. The common sign of an adiabatic state is arbitrary.
test "Propagation without Stored Grids, Potentials, and Propagators Gives the Same Wavefunction" {
    var opt = morse;

    opt.potential = .{ .custom = .{
        .matrix = &.{ &.{ "0.5*r1^2+0.2*t", "0.3*r1" }, &.{ "0.3*r1", "0.4*r1^2+1" } },
        .ndim = 1,
        .time_dependent = true,
    } };

    opt.absorbing_potential, opt.initial_conditions.adiabatic = .{ .{ .bounds = &.{.{ -1, 2 }}, .exponent = 0.2 }, true };

    var stored = try solve(opt);
    defer stored.deinit(gpa);

    for ([_][3]bool{ .{ false, true, true }, .{ true, false, true }, .{ true, true, false }, .{ false, false, false } }) |memory| {
        opt.memory = .{ .grid = memory[0], .potential = memory[1], .propagator = memory[2] };

        var recalculated = try solve(opt);
        defer recalculated.deinit(gpa);

        const pairs = .{ stored.wavefunctions.items[0].data, recalculated.wavefunctions.items[0].data };

        var overlap: f64 = 0;

        for (pairs[0], pairs[1]) |a, b| overlap += a.re * b.re + a.im * b.im;

        for (pairs[0], pairs[1]) |expected, actual| {
            try std.testing.expectApproxEqAbs(expected.re, std.math.sign(overlap) * actual.re, TOLERANCE);
            try std.testing.expectApproxEqAbs(expected.im, std.math.sign(overlap) * actual.im, TOLERANCE);
        }
    }
}

// The files have the time in the first column and one row for every step including the initial one.
test "Written Time Series Start with the Initial Conditions and End with the Returned Observables" {
    var files = Files.init();
    defer files.deinit();

    var opt, var series: [5]zinq.tensor.Matrix(f64) = .{ oscillator, undefined };

    const names = .{ "position", "momentum", "kinetic_energy", "potential_energy", "total_energy" };

    inline for (names) |name| @field(opt.write, name) = try files.path(name);

    var res = try solve(opt);
    defer res.deinit(gpa);

    inline for (names, &series) |name, *matrix| matrix.* = try files.read(@field(opt.write, name).?);

    const obs, const last = .{ res.observables.items[0], opt.iterations };

    for (0..2) |i| {
        try std.testing.expectApproxEqAbs(opt.initial_conditions.position[i], series[0].at(0, i + 1), TOLERANCE);
        try std.testing.expectApproxEqAbs(opt.initial_conditions.momentum[i], series[1].at(0, i + 1), TOLERANCE);

        try std.testing.expectApproxEqAbs(obs.pos.?.at(i), series[0].at(last, i + 1), TOLERANCE);
        try std.testing.expectApproxEqAbs(obs.mom.?.at(i), series[1].at(last, i + 1), TOLERANCE);
    }

    for (0..last + 1) |i| {
        try std.testing.expectApproxEqAbs(opt.time_step * @as(f64, @floatFromInt(i)), series[4].at(i, 0), TOLERANCE);

        try std.testing.expectApproxEqAbs(series[2].at(i, 1) + series[3].at(i, 1), series[4].at(i, 1), TOLERANCE);
    }

    try std.testing.expectApproxEqAbs(obs.etot.?, series[4].at(last, 1), TOLERANCE);
}

/// Returns the analytic wavefunction at x of a free Gaussian packet at the end of the propagation.
fn freeGaussian(x: f64, opt: zinq.quantum_dynamics.Options) Complex(f64) {
    const m, const gamma, const p = .{ opt.mass[0], opt.initial_conditions.gamma[0], opt.initial_conditions.momentum[0] };

    const t, const dx = .{ opt.time_step * @as(f64, @floatFromInt(opt.iterations)), x - opt.initial_conditions.position[0] };

    const spread = Complex(f64).init(1, gamma * t / m);

    const envelope = Complex(f64).init(-0.5 * gamma * (dx - p * t / m) * (dx - p * t / m), 0).div(spread);

    const exponential = std.math.complex.exp(envelope.add(Complex(f64).init(0, p * dx - p * p * t / (2 * m))));

    return exponential.div(std.math.complex.sqrt(spread)).mul(Complex(f64).init(std.math.pow(f64, gamma / std.math.pi, 0.25), 0));
}

/// Returns the final total energy after checking that the norm of the packet is still one.
fn totalEnergy(opt: zinq.quantum_dynamics.Options) !f64 {
    var res = try solve(opt);
    defer res.deinit(gpa);

    try std.testing.expectApproxEqAbs(1, res.observables.items[0].norm.?, TOLERANCE);

    return res.observables.items[0].etot.?;
}
