//! Tests of real-time wavepackets on one surface: exact free and harmonic motion, conservation laws, and separable dimensions.

const std = @import("std");
const zinq = @import("zinq");

const Complex = std.math.Complex;

const gpa = std.testing.allocator;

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

// Compares the expectation values of the initial Gaussian packet with their analytic formulas. The mean position and momentum are the input values, the norm is one, and the finite widths of the packet add gamma/4m to the kinetic and k/4 gamma to the potential energy of a classical particle in every dimension. This confirms the meaning of the width parameter and the units of the momentum grid.
test "Expectation Values of a Gaussian Packet in a Two-Dimensional Oscillator Match the Analytic Formulas" {
    var opt = oscillator;

    opt.iterations = 0;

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

// Compares every amplitude of a packet without any potential with the analytic solution of the Schrödinger equation. The packet moves with the constant velocity p/m, spreads, and gains a position-dependent phase. The kinetic propagator is exact without a potential for a step of any length, so the complex wavefunction must match after a few long steps up to round-off.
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

// Compares the mean position and momentum of a packet in an anisotropic oscillator with a classical trajectory started from the same values. By the Ehrenfest theorem the center of a packet in a harmonic potential moves exactly like a classical particle, for any width of the packet. The potential half steps and the kinetic step of the quantum propagator act on the center like the half kicks and the drift of the velocity Verlet integrator, so both must agree to round-off even for a finite time step.
test "Center of a Packet in a Two-Dimensional Oscillator Follows the Classical Verlet Trajectory" {
    var quantum = try solve(oscillator);
    defer quantum.deinit(gpa);

    var classical = try zinq.classical_dynamics.run(f64, std.testing.io, .{
        .potential = oscillator.potential,
        .initial_conditions = .{ .position = &.{ 1.2, -0.7 }, .momentum = &.{ -0.5, 0.9 } },
        .mass = oscillator.mass,
        .iterations = oscillator.iterations,
        .time_step = oscillator.time_step,
        .trajectories = 1,
    }, false, gpa);

    defer classical.deinit(gpa);

    for (0..2) |i| {
        try std.testing.expectApproxEqAbs(classical.position.at(0, i), quantum.observables.items[0].pos.?.at(i), TOLERANCE);
        try std.testing.expectApproxEqAbs(classical.momentum.at(0, i), quantum.observables.items[0].mom.?.at(i), TOLERANCE);
    }
}

// Propagates a packet in an anharmonic Morse potential for the same time with three time steps, each half of the previous one. Every step is unitary, so the norm must stay one to round-off. The energy is conserved only up to the error of the splitting, which must fall by a factor of four when the step is halved, because the symmetric splitting is a second-order method. An asymmetric splitting would give a factor of two.
test "Norm Is Conserved and the Energy Error of a Morse Packet Falls with the Square of the Time Step" {
    var opt = morse;

    opt.iterations = 0;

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

// Propagates a packet in a two-dimensional potential that is a sum of a Morse and a quartic oscillator, each acting on one coordinate, and both one-dimensional packets on their own. Without a coupling the wavefunction stays a product, so the two-dimensional result must equal the product of the one-dimensional ones at every grid point. The dimensions have different masses, widths, and grids, so a mixed-up axis would be noticed.
test "Packet in a Separable Two-Dimensional Potential Equals the Product of One-Dimensional Packets" {
    const forms = [_][]const u8{ "10*(1-exp(-0.3*r1))^2", "0.1*r1^4" };

    const bounds, const mass = .{ [_][2]f64{ .{ -6, 14 }, .{ -7, 7 } }, [_]f64{ 1, 2.5 } };

    const position, const momentum, const gamma = .{ [_]f64{ 1, -0.8 }, [_]f64{ 0.5, 0.7 }, [_]f64{ 1.3, 0.9 } };

    var opt = morse;

    opt.grid, opt.mass = .{ .{ .bounds = &bounds, .npoint = 64 }, &mass };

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

// Repeats a propagation with the grid, the potential, and the propagator recalculated at every point instead of stored in memory, one at a time and all together. These options only trade memory for time, so the wavefunctions must be equal up to a common sign, which is arbitrary for an adiabatic state. Two coupled states, an initial packet on an adiabatic state, a potential with an explicit time dependence, and an absorbing boundary are included, because each has its own code in both variants.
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

// Writes the time series of a propagation to files and reads them back. The files hold the time in the first column and one row for every step including the initial one, so the first row must contain the input values and the last row the returned final values. The total energy must be the sum of the kinetic and potential energies in every row.
test "Written Time Series Start with the Initial Conditions and End with the Returned Observables" {
    var tmp = std.testing.tmpDir(.{});
    defer tmp.cleanup();

    var arena = std.heap.ArenaAllocator.init(gpa);
    defer arena.deinit();

    var opt, var series: [5]zinq.tensor.Matrix(f64) = .{ oscillator, undefined };

    const names = .{ "position", "momentum", "kinetic_energy", "potential_energy", "total_energy" };

    inline for (names) |name| {
        @field(opt.write, name) = try std.fmt.allocPrint(arena.allocator(), ".zig-cache/tmp/{s}/{s}.mat", .{ tmp.sub_path, name });
    }

    var res = try solve(opt);
    defer res.deinit(gpa);

    inline for (names, &series) |name, *matrix| {
        matrix.* = try zinq.read_write.readMatrix(f64, std.testing.io, @field(opt.write, name).?, arena.allocator());
    }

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

    try std.testing.expectApproxEqAbs(obs.ekin.? + obs.epot.?, series[4].at(last, 1), TOLERANCE);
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

/// Runs the quantum dynamics of the input.
fn solve(opt: zinq.quantum_dynamics.Options) !zinq.quantum_dynamics.Result(f64) {
    return try zinq.quantum_dynamics.run(f64, std.testing.io, opt, false, gpa);
}

/// Returns the final total energy after checking that the norm of the packet is still one.
fn totalEnergy(opt: zinq.quantum_dynamics.Options) !f64 {
    var res = try solve(opt);
    defer res.deinit(gpa);

    try std.testing.expectApproxEqAbs(1, res.observables.items[0].norm.?, TOLERANCE);

    return res.observables.items[0].ekin.? + res.observables.items[0].epot.?;
}
