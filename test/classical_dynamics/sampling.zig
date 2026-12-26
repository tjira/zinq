//! Tests of the initial conditions of trajectories: widths of thermal and Wigner distributions, rigid motion of molecules, and seeds.

const std = @import("std");
const zinq = @import("zinq");

const gpa = std.testing.allocator;

const changed = @import("../support.zig").changed;
const expectNoRigidMotion = @import("../support.zig").expectNoRigidMotion;
const solve = @import("../support.zig").solve;
const water = @import("../molecules.zig").minimum_water;

/// Largest accepted deviation in atomic units of quantities that are equal in exact arithmetic.
const TOLERANCE = 1e-13;

/// Largest accepted deviation of a sampled quantity from its expectation value in units of its standard error.
const STANDARD_ERRORS = 3;

/// Number of sampled trajectories in model potentials.
const TRAJECTORIES = 100000;

/// Initial conditions of many trajectories in two dimensions without any propagation.
const model = zinq.classical_dynamics.Options{
    .potential = .{ .harmonic = .{ .k = &.{ 1, 1 } } },
    .initial_conditions = .{ .position = &.{ 0.8, -0.5 }, .momentum = &.{ 0.3, 0.6 } },
    .mass = &.{ 1, 50 },
    .iterations = 0,
    .time_step = 1,
    .trajectories = TRAJECTORIES,
};

/// Hartree-Fock calculation of water with analytic gradients.
const hartree_fock = zinq.hartree_fock.Options{
    .system = .{ .atoms = &water },
    .basis = "builtin:sto-3g",
    .gradient = .{ .analytic = .{} },
};

/// Initial conditions of water molecules on the Hartree-Fock surface without any propagation.
const molecular = zinq.classical_dynamics.Options{
    .potential = .{ .ab_initio = .{ .hartree_fock = hartree_fock } },
    .iterations = 0,
    .time_step = 1,
    .trajectories = 1,
};

// The variances 1/2 gamma and gamma/2 are those of the packet with the same gamma in the quantum dynamics.
test "Wigner Samples of a Gaussian Packet Have the Mean Values and Widths of the Packet" {
    const opt = changed(model, .{ .initial_conditions = .{ .distribution = .{ .wigner = .{ .gamma = &.{ 2, 7 } } } } });

    var res = try solve(opt);
    defer res.deinit(gpa);

    for ([_]f64{ 2, 7 }, 0..) |gamma, i| {
        try expectSample(res.position, i, opt.initial_conditions.position.?[i], 1 / (2 * gamma));

        try expectSample(res.momentum, i, opt.initial_conditions.momentum.?[i], gamma / 2);
    }
}

// Two different masses are used, and the positions are not thermal.
test "Maxwell-Boltzmann Samples Have the Momentum Variance m kT and a Fixed Position" {
    const opt = changed(model, .{ .initial_conditions = .{ .distribution = .{ .maxwell_boltzmann = .{ .temperature = 500 } } } });

    var res = try solve(opt);
    defer res.deinit(gpa);

    for (opt.mass.?, 0..) |m, i| {
        try expectSample(res.momentum, i, opt.initial_conditions.momentum.?[i], m * 500 / zinq.constants.AU2K);

        for (0..TRAJECTORIES) |k| try std.testing.expectEqual(opt.initial_conditions.position.?[i], res.position.at(k, i));
    }
}

// The momenta are scaled to the requested temperature, so each vibration has exactly the average energy kT/2.
test "Thermal Molecules Have No Rigid Motion and Exactly the Requested Average Temperature (STO-3G)" {
    const h2 = [_]zinq.molecular_system.Atom{
        .{ .element = "H", .coordinates = .{ 0, 0.0, 0.00 } },
        .{ .element = "H", .coordinates = .{ 0, 0.3, 0.68 } },
    };

    for ([_][]const zinq.molecular_system.Atom{ &water, &h2 }, [_]f64{ 3, 1 }) |atoms, vibrations| {
        var opt = changed(molecular, .{ .potential = .{ .ab_initio = .{ .hartree_fock = .{ .system = .{ .atoms = atoms } } } } });

        opt.initial_conditions.distribution, opt.trajectories = .{ .{ .maxwell_boltzmann = .{ .temperature = 400 } }, 5 };

        var res = try solve(opt);
        defer res.deinit(gpa);

        for (0..opt.trajectories) |k| try expectNoRigidMotion(res.position.rowSlice(k), res.momentum.rowSlice(k), TOLERANCE);

        try std.testing.expectApproxEqAbs(0.5 * vibrations * 400 / zinq.constants.AU2K, res.observables.ekin.?, TOLERANCE);
    }
}

// A vibration w has the kinetic energy (w/4) coth(w/2kT) and squared displacement coth(w/2kT)/2w. The variances are twice their squares.
test "Wigner Samples of Water Have the Quantum Kinetic Energy and Displacement of Its Vibrations (STO-3G)" {
    const hf = changed(hartree_fock, .{ .gradient = null, .hessian = .{ .seminumeric = .{} }, .frequency = .{} });

    var reference = try solve(hf);
    defer reference.deinit(gpa);

    for ([_]f64{ 0, 3000 }) |temperature| {
        var opt = molecular;

        opt.initial_conditions.distribution, opt.trajectories = .{ .{ .wigner = .{ .temperature = temperature } }, 200 };

        var res = try solve(opt);
        defer res.deinit(gpa);

        var averages: [2]f64, var variances: [2]f64 = .{ .{ 0, 0 }, .{ 0, 0 } };

        for (reference.freqs[0].data) |freq| if (zinq.constants.AU2CM * freq > 100) {
            const w = zinq.constants.AU2CM * freq * zinq.constants.CM2AU;

            const coth = if (temperature == 0) 1 else 1 / std.math.tanh(0.5 * w * zinq.constants.AU2K / temperature);

            for (&averages, &variances, [_]f64{ 0.25 * w * coth, 0.5 * coth / w }) |*average, *variance, value| {
                average.* += value;

                variance.* += 2 * value * value;
            }
        };

        const n: f64 = @floatFromInt(opt.trajectories);

        const displacement = meanSquaredDisplacement(res.position);

        try std.testing.expectApproxEqAbs(averages[0], res.observables.ekin.?, STANDARD_ERRORS * @sqrt(variances[0] / n));

        try std.testing.expectApproxEqAbs(averages[1], displacement, STANDARD_ERRORS * @sqrt(variances[1] / n));

        try expectNoRigidMotion(res.position.rowSlice(0), res.momentum.rowSlice(0), TOLERANCE);
    }
}

// A seed of zero stands for a random seed.
test "Equal Seeds Repeat the Samples and Different or Zero Seeds Change Them" {
    var opt = model;

    opt.initial_conditions.distribution, opt.trajectories = .{ .{ .wigner = .{ .gamma = &.{ 2, 7 } } }, 3 };

    for ([_]u64{ 1, 1, 0, 0 }, [_]u64{ 1, 2, 0, 1 }, [_]bool{ true, false, false, false }) |first, second, equal| {
        opt.initial_conditions.seed = first;

        var a = try solve(opt);
        defer a.deinit(gpa);

        opt.initial_conditions.seed = second;

        var b = try solve(opt);
        defer b.deinit(gpa);

        try std.testing.expectEqual(equal, std.mem.eql(f64, a.position.data, b.position.data));
        try std.testing.expectEqual(equal, std.mem.eql(f64, a.momentum.data, b.momentum.data));
    }
}

/// Expects the mean and variance of one sampled coordinate to match within the standard errors of a normal distribution.
fn expectSample(samples: zinq.tensor.Matrix(f64), column: usize, mean: f64, variance: f64) !void {
    var sums: [2]f64, const n = .{ .{ 0, 0 }, @as(f64, @floatFromInt(samples.nrow())) };

    for (0..samples.nrow()) |k| {
        const deviation = samples.at(k, column) - mean;

        sums[0] += deviation;

        sums[1] += deviation * deviation;
    }

    try std.testing.expectApproxEqAbs(0, sums[0] / n, STANDARD_ERRORS * @sqrt(variance / n));

    try std.testing.expectApproxEqAbs(variance, sums[1] / n, STANDARD_ERRORS * variance * @sqrt(2 / n));
}

/// Returns the average squared displacement of water molecules from the minimum in mass-weighted coordinates and atomic units.
fn meanSquaredDisplacement(position: zinq.tensor.Matrix(f64)) f64 {
    var sum: f64 = 0;

    for (0..position.nrow()) |k| for (water, [_]f64{ 15.994915, 1.007825, 1.007825 }, 0..) |atom, mass, i| {
        for (atom.coordinates, 0..) |x, c| {
            const deviation = position.at(k, 3 * i + c) - x * zinq.constants.A2BOHR;

            sum += mass * zinq.constants.AMU2AU * deviation * deviation;
        }
    };

    return sum / @as(f64, @floatFromInt(position.nrow()));
}
