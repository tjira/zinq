//! Tests of trajectories on ab initio surfaces: energy and momentum conservation for every method and nonadiabatic coupling.

const std = @import("std");
const zinq = @import("zinq");

const gpa = std.testing.allocator;

const changed = @import("../support.zig").changed;
const energyOf = @import("../support.zig").energyOf;
const expectNoRigidMotion = @import("../support.zig").expectNoRigidMotion;
const solve = @import("../support.zig").solve;
const water = @import("../molecules.zig").centered_water;

/// Largest accepted deviation in atomic units of quantities that are equal in exact arithmetic.
const TOLERANCE = 1e-11;

/// Largest accepted change in Eh of the total energy during a trajectory, given by the error of the time step.
const ENERGY_TOLERANCE = 3e-6;

/// Largest accepted deviation in Eh of the total energy in nonadiabatic dynamics with strongly coupled states.
const HOP_TOLERANCE = 2.5e-5;

/// Momentum in atomic units that shortens both bonds of water and mixes its excited states.
const stretch = [_]f64{ 0, 0, 0, -8, -1, -5, 3, -8.5, 2 };

/// Tightly converged Hartree-Fock calculation of water with analytic gradients.
const hartree_fock = zinq.hartree_fock.Options{ .system = .{ .atoms = &water }, .basis = "builtin:sto-3g", .threshold = 1e-12 };

/// Active space of four electrons in four orbitals with a penalty that keeps triplets away from the lowest states.
const casci: @FieldType(zinq.configuration_interaction.Options, "space") = .{ .cas = .{
    .active_electrons = 4,
    .active_orbitals = 4,
    .spin_penalty = 2,
} };

/// Tightly converged CASSCF calculation of water averaged over the two lowest singlets.
const casscf = zinq.casscf.Options{
    .hartree_fock = hartree_fock,
    .active_electrons = 4,
    .active_orbitals = 4,
    .nstate = 2,
    .spin_penalty = 2,
    .threshold = 1e-12,
    .orbital_threshold = 1e-8,
    .gradient = .{ .analytic = .{} },
};

/// Thermal trajectory of water on the Hartree-Fock surface.
const reference = zinq.classical_dynamics.Options{
    .potential = .{ .ab_initio = .{ .hartree_fock = withGradient(hartree_fock) } },
    .initial_conditions = .{ .distribution = .{ .maxwell_boltzmann = .{ .temperature = 300 } } },
    .iterations = 50,
    .time_step = 0.5,
    .trajectories = 1,
};

/// Trajectory of water starting on the third CASCI singlet, which is strongly coupled to the second one.
const coupled = zinq.classical_dynamics.Options{
    .potential = .{ .ab_initio = .{ .configuration_interaction = .{
        .hartree_fock = hartree_fock,
        .space = casci,
        .nstate = 3,
        .gradient = .{ .analytic = .{} },
        .nacv = .{ .numeric = .{} },
    } } },
    .initial_conditions = .{ .momentum = &stretch, .state = 2 },
    .iterations = 30,
    .time_step = 0.5,
    .trajectories = 1,
};

// The energy is conserved only if the forces of every method are the derivatives of its energy and all units fit together.
test "Trajectories of Water on Hartree-Fock, MP2, CASCI, and CASSCF Surfaces Conserve the Energy (STO-3G)" {
    const mp2 = zinq.moller_plesset.Options{
        .hartree_fock = hartree_fock,
        .order = 2,
        .gradient = .{ .analytic = .{} },
    };

    const ci = zinq.configuration_interaction.Options{
        .hartree_fock = hartree_fock,
        .space = casci,
        .nstate = 2,
        .gradient = .{ .analytic = .{} },
    };

    const surfaces = [_]zinq.potential.AbInitioOptions{
        .{ .hartree_fock = withGradient(hartree_fock) },
        .{ .moller_plesset = mp2 },
        .{ .configuration_interaction = ci },
        .{ .casscf = casscf },
    };

    for (surfaces, [_]u32{ 0, 0, 1, 1 }) |surface, state| {
        const opt = changed(reference, .{ .potential = .{ .ab_initio = surface }, .initial_conditions = .{ .state = state } });

        try expectConservedEnergy(opt);
    }
}

// Each step starts the SCF from the density of the previous one, which must not change the converged energy.
test "Potential Energy of a Trajectory Equals a Separate Calculation at Its Final Geometry (STO-3G)" {
    var res = try solve(reference);
    defer res.deinit(gpa);

    var atoms, var hf = .{ water, hartree_fock };

    for (&atoms, 0..) |*atom, i| for (&atom.coordinates, 0..) |*x, j| {
        x.* = res.position.at(0, 3 * i + j) / zinq.constants.A2BOHR;
    };

    hf.system = .{ .atoms = &atoms };

    try std.testing.expectApproxEqAbs(try energyOf(hf), res.observables.epot.?, TOLERANCE);
}

// The forces between the atoms cannot move or turn an isolated molecule, and the random kicks of the thermostat must not either.
test "Water Does Not Start to Move or Rotate as a Whole with or without a Thermostat (STO-3G)" {
    for ([_]?zinq.thermostat.Options{ null, .{ .langevin = .{ .gamma = 0.01, .temperature = 300 } } }) |thermostat| {
        var res = try solve(changed(reference, .{ .thermostat = thermostat }));
        defer res.deinit(gpa);

        try expectNoRigidMotion(res.position.rowSlice(0), res.momentum.rowSlice(0), TOLERANCE);
    }
}

// The force contains the gradients and couplings of all states. The coupling at discrete positions gives a first-order error.
test "Ehrenfest Dynamics of Water with Ab Initio Couplings Conserves the Energy in the Limit of Small Steps (STO-3G)" {
    var opt = changed(coupled, .{ .nonadiabatic = .{ .ehrenfest = .{ .coupling = .{ .nacv = .{} } } } });

    var errors: [2]f64 = undefined;

    for (&errors, [_]u32{ 15, 30 }) |*err, iterations| {
        opt.iterations, opt.time_step = .{ iterations, 15 / @as(f64, @floatFromInt(iterations)) };

        const energy, const population = try energyChangeAndPopulation(opt);

        try std.testing.expect(population > 0.1 and population < 0.9);

        err.* = energy;
    }

    try std.testing.expectApproxEqAbs(0, 2 * errors[1] - errors[0], HOP_TOLERANCE);
}

// After the hop the velocity must be scaled and the gradient of the new state used.
test "Surface Hopping of Water with Ab Initio Couplings Conserves the Energy Across a Hop (STO-3G)" {
    var opt = coupled;

    opt.nonadiabatic = .{ .surface_hopping = .{ .fewest_switches = .{ .coupling = .{ .nacv = .{} }, .seed = 3 } } };

    const energy, const population = try energyChangeAndPopulation(opt);

    try std.testing.expectEqual(1, population);

    try std.testing.expectApproxEqAbs(0, energy, HOP_TOLERANCE);
}

/// Returns the change of the total energy during the trajectory and the final population of the second state.
fn energyChangeAndPopulation(opt: zinq.classical_dynamics.Options) !struct { f64, f64 } {
    var initial = try solve(changed(opt, .{ .iterations = 0 }));
    defer initial.deinit(gpa);

    var final = try solve(opt);
    defer final.deinit(gpa);

    const a, const b = .{ initial.observables, final.observables };

    return .{ b.etot.? - a.etot.?, b.pop.?.at(1) };
}

/// Expects the total energy at the end of the trajectory to equal the initial one while the potential energy changes.
fn expectConservedEnergy(opt: zinq.classical_dynamics.Options) !void {
    var initial = try solve(changed(opt, .{ .iterations = 0 }));
    defer initial.deinit(gpa);

    var final = try solve(opt);
    defer final.deinit(gpa);

    const a, const b = .{ initial.observables, final.observables };

    try std.testing.expect(@abs(a.epot.? - b.epot.?) > 100 * ENERGY_TOLERANCE);

    try std.testing.expectApproxEqAbs(a.etot.?, b.etot.?, ENERGY_TOLERANCE);
}

/// Returns the Hartree-Fock input with analytic gradients.
fn withGradient(opt: zinq.hartree_fock.Options) zinq.hartree_fock.Options {
    return changed(opt, .{ .gradient = .{ .analytic = .{} } });
}
