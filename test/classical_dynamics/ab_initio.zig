//! Tests of trajectories on ab initio surfaces: energy and momentum conservation for every method and nonadiabatic coupling.

const std = @import("std");
const zinq = @import("zinq");

const gpa = std.testing.allocator;

/// Largest accepted deviation in atomic units of quantities that are equal in exact arithmetic.
const TOLERANCE = 1e-11;

/// Largest accepted change in Eh of the total energy during a trajectory, given by the error of the time step.
const ENERGY_TOLERANCE = 3e-6;

/// Largest accepted deviation in Eh of the total energy in nonadiabatic dynamics with strongly coupled states.
const HOP_TOLERANCE = 2.5e-5;

/// Water with unequal bonds in a general orientation in angstrom.
const water = [_]zinq.molecular_system.Atom{
    // zig fmt: off
    .{ .element = "O", .coordinates = .{ 0.00,  0.00, 0.00 } },
    .{ .element = "H", .coordinates = .{ 0.80,  0.10, 0.50 } },
    .{ .element = "H", .coordinates = .{ 0.30, -0.85, 0.20 } },
    // zig fmt: on
};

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

// Propagates water on the surfaces of Hartree-Fock, MP2, CASCI, and CASSCF, the last two on the first excited singlet. The total energy must stay constant although the potential energy changes by much more than the accepted error, which confirms that the forces of every method are the derivatives of its energy and that the units of the masses, the time, and the positions fit together.
test "Trajectories of Water on Hartree-Fock, MP2, CASCI, and CASSCF Surfaces Conserve the Energy (STO-3G)" {
    const surfaces = [_]zinq.potential.MethodOptions{
        .{ .hartree_fock = withGradient(hartree_fock) },

        .{ .moller_plesset = .{ .hartree_fock = hartree_fock, .order = 2, .gradient = .{ .analytic = .{} } } },

        .{ .configuration_interaction = .{ .hartree_fock = hartree_fock, .space = casci, .nstate = 2, .gradient = .{ .analytic = .{} } } },

        .{ .casscf = casscf },
    };

    for (surfaces, [_]u32{ 0, 0, 1, 1 }) |surface, state| {
        var opt = reference;

        opt.potential, opt.initial_conditions.state = .{ .{ .ab_initio = surface }, state };

        try expectConservedEnergy(opt);
    }
}

// Compares the final potential energy of a trajectory with a separate Hartree-Fock calculation at its final geometry, which uses the positions converted from Bohr to angstrom. Each step of the trajectory starts the SCF from the density of the previous step, which must not change the converged energy.
test "Potential Energy of a Trajectory Equals a Separate Calculation at Its Final Geometry (STO-3G)" {
    var res = try solve(reference);
    defer res.deinit(gpa);

    var atoms, var hf = .{ water, hartree_fock };

    for (&atoms, 0..) |*atom, i| for (&atom.coordinates, 0..) |*x, j| {
        x.* = res.position.at(0, 3 * i + j) / zinq.constants.A2BOHR;
    };

    hf.system = .{ .atoms = &atoms };

    var single = try zinq.electronic_structure.run(f64, std.testing.io, hf, false, gpa);
    defer single.deinit(gpa);

    try std.testing.expectApproxEqAbs(single.energy[0], res.observables.epot.?, TOLERANCE);
}

// Checks that the momentum and the angular momentum of water stay zero during a trajectory. The initial thermal momenta have no rigid motion, and the forces between the atoms of an isolated molecule cannot create one, because the energy does not change when the whole molecule is moved or turned. The Langevin thermostat kicks every atom separately, so the rigid motion must be removed from its kicks.
test "Water Does Not Start to Move or Rotate as a Whole with or without a Thermostat (STO-3G)" {
    for ([_]?zinq.thermostat.Options{ null, .{ .langevin = .{ .gamma = 0.01, .temperature = 300 } } }) |thermostat| {
        var opt = reference;

        opt.thermostat = thermostat;

        var res = try solve(opt);
        defer res.deinit(gpa);

        for (0..3) |c| {
            const a, const b = .{ (c + 1) % 3, (c + 2) % 3 };

            var momentum: f64, var angular: f64 = .{ 0, 0 };

            for (0..3) |k| {
                const r, const p = .{ res.position.rowSlice(0)[3 * k ..][0..3], res.momentum.rowSlice(0)[3 * k ..][0..3] };

                momentum += p[c];

                angular += r[a] * p[b] - r[b] * p[a];
            }

            try std.testing.expectApproxEqAbs(0, momentum, TOLERANCE);

            try std.testing.expectApproxEqAbs(0, angular, TOLERANCE);
        }
    }
}

// Propagates water by Ehrenfest dynamics from the higher of two strongly coupled excited singlets. The force contains the gradients of all states and the coupling vectors, so the energy is conserved only if all of them are consistent with each other. The coupling at the discrete positions leaves an error proportional to the time step, so it must be halved with the step, and nothing may remain in the limit of a zero step. Much more population than the round-off must be transferred, or the coupling would not be tested.
test "Ehrenfest Dynamics of Water with Ab Initio Couplings Conserves the Energy in the Limit of Small Steps (STO-3G)" {
    var opt = coupled;

    opt.nonadiabatic = .{ .ehrenfest = .{ .coupling = .{ .nacv = .{} } } };

    var errors: [2]f64 = undefined;

    for (&errors, [_]u32{ 15, 30 }) |*err, iterations| {
        opt.iterations, opt.time_step = .{ iterations, 15 / @as(f64, @floatFromInt(iterations)) };

        const energy, const population = try energyChangeAndPopulation(opt);

        try std.testing.expect(population > 0.1 and population < 0.9);

        err.* = energy;
    }

    try std.testing.expectApproxEqAbs(0, 2 * errors[1] - errors[0], HOP_TOLERANCE);
}

// Propagates water by surface hopping from the same excited state until it has changed its state. The energies, gradients, and couplings come from the electronic structure, and the velocity has to be scaled and the gradient of the new state used after the hop, so the energy must be conserved across it.
test "Surface Hopping of Water with Ab Initio Couplings Conserves the Energy Across a Hop (STO-3G)" {
    var opt = coupled;

    opt.nonadiabatic = .{ .surface_hopping = .{ .fewest_switches = .{ .coupling = .{ .nacv = .{} }, .seed = 2 } } };

    const energy, const population = try energyChangeAndPopulation(opt);

    try std.testing.expectEqual(1, population);

    try std.testing.expectApproxEqAbs(0, energy, HOP_TOLERANCE);
}

/// Returns the change of the total energy during the trajectory and the final population of the second state.
fn energyChangeAndPopulation(opt: zinq.classical_dynamics.Options) !struct { f64, f64 } {
    var start = opt;

    start.iterations = 0;

    var initial = try solve(start);
    defer initial.deinit(gpa);

    var final = try solve(opt);
    defer final.deinit(gpa);

    const a, const b = .{ initial.observables, final.observables };

    return .{ b.ekin.? + b.epot.? - a.ekin.? - a.epot.?, b.pop.?.at(1) };
}

/// Expects the total energy at the end of the trajectory to equal the initial one while the potential energy changes.
fn expectConservedEnergy(opt: zinq.classical_dynamics.Options) !void {
    var start = opt;

    start.iterations = 0;

    var initial = try solve(start);
    defer initial.deinit(gpa);

    var final = try solve(opt);
    defer final.deinit(gpa);

    const a, const b = .{ initial.observables, final.observables };

    try std.testing.expect(@abs(a.epot.? - b.epot.?) > 100 * ENERGY_TOLERANCE);

    try std.testing.expectApproxEqAbs(a.ekin.? + a.epot.?, b.ekin.? + b.epot.?, ENERGY_TOLERANCE);
}

/// Returns the Hartree-Fock input with analytic gradients.
fn withGradient(opt: zinq.hartree_fock.Options) zinq.hartree_fock.Options {
    var result = opt;

    result.gradient = .{ .analytic = .{} };

    return result;
}

/// Runs the classical dynamics of the input.
fn solve(opt: zinq.classical_dynamics.Options) !zinq.classical_dynamics.Result(f64) {
    return try zinq.classical_dynamics.run(f64, std.testing.io, opt, false, gpa);
}
