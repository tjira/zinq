//! Tests of the CASSCF energies: reference values, limiting active spaces, dissociation, state averaging, and invariance.

const std = @import("std");
const zinq = @import("zinq");

const gpa = std.testing.allocator;

/// Largest accepted deviation in Eh of energies that are equal in exact arithmetic.
const TOLERANCE = 1e-11;

/// Largest accepted deviation in Eh of a single state in an average, whose energy is not stationary and depends on the orbital convergence.
const STATE_TOLERANCE = 1e-10;

/// Largest accepted error in Eh of the density-fitted energies.
const FITTING_TOLERANCE = 5e-5;

/// Water at the HF/STO-3G minimum in angstrom.
const water = [_]zinq.molecular_system.Atom{
    // zig fmt: off
    .{ .element = "O", .coordinates = .{ -0.04258450997111, -0.01476388998998, -0.01697828998848 } },
    .{ .element = "H", .coordinates = .{  0.65343267955670, -0.51640034964967,  0.47581993967720 } },
    .{ .element = "H", .coordinates = .{  0.38535181973857,  0.87626423940553, -0.06024164995913 } },
    // zig fmt: on
};

/// Tightly converged CASSCF calculation of the ground state of water with four electrons in four active orbitals.
const reference = zinq.casscf.Options{
    .hartree_fock = .{ .system = .{ .atoms = &water }, .basis = "builtin:6-31g", .threshold = 1e-12 },
    .active_electrons = 4,
    .active_orbitals = 4,
    .orbital_threshold = 1e-10,
    .spin_penalty = 2,
    .threshold = 1e-12,
};

// Compares the energies of the ground state and of the lowest triplet with numbers from a separate program. That program has its own integral code, builds the active Hamiltonian from spin-free generators, and minimizes the energy by a general quasi-Newton method with finite differences instead of the second-order algorithm of Zinq. Both start from the Hartree-Fock orbitals and reach the same minimum, whose energy does not depend on the way to it, so the numbers must agree.
test "CASSCF(4,4) Energies of the Ground State and the Triplet of Water Match Independent Reference Values (6-31G)" {
    try std.testing.expectApproxEqAbs(-76.03656877959766, try energyOf(reference), TOLERANCE);

    var triplet = reference;

    triplet.multiplicity = 3;

    try std.testing.expectApproxEqAbs(-75.75300940234004, try energyOf(triplet), TOLERANCE);
}

// Compares the energies of two singlets optimized together with numbers from the separate program. Only the average is stationary with respect to the orbitals, so it is compared strictly, while the energy of each state changes linearly with the small remaining error of the orbitals and has a looser tolerance.
test "State-Averaged CASSCF(4,4) Energies of Two Singlets of Water Match Independent Reference Values (6-31G)" {
    var res = try solve(averaged(reference));
    defer res.deinit(gpa);

    const expected = [_]f64{ -75.99745260841941, -75.71385896441504 };

    for (expected, res.energy[0..2]) |e, a| try std.testing.expectApproxEqAbs(e, a, STATE_TOLERANCE);

    try std.testing.expectApproxEqAbs(0.5 * (expected[0] + expected[1]), 0.5 * (res.energy[0] + res.energy[1]), TOLERANCE);
}

// Fills all active orbitals with electrons, so that only the Hartree-Fock determinant exists. The best orbitals for a single closed-shell determinant are those of Hartree-Fock, so the energy must be the reference energy for every division of the electrons into the core and the active space.
test "CASSCF with Completely Filled Active Orbitals Equals the Hartree-Fock Energy of Water (6-31G)" {
    for ([_]u32{ 1, 3, 5 }) |orbitals| {
        var opt = reference;

        opt.active_electrons, opt.active_orbitals = .{ 2 * orbitals, orbitals };

        var res = try solve(opt);
        defer res.deinit(gpa);

        try std.testing.expectApproxEqAbs(res.hartree_fock.energy[0], res.energy[0], TOLERANCE);
    }
}

// Puts all electrons and all orbitals into the active space. The wavefunction is then the full CI one, which does not depend on the orbitals, so nothing is left to optimize and the energy must equal the full CI energy obtained by excitations from the reference.
test "CASSCF with All Electrons and Orbitals Active Equals the Full CI Energy of Water (STO-3G)" {
    var opt = reference;

    opt.hartree_fock.basis, opt.active_electrons, opt.active_orbitals = .{ "builtin:sto-3g", 10, 7 };

    const ci = zinq.configuration_interaction.Options{
        .hartree_fock = opt.hartree_fock,
        .space = .{ .excitations = .{ .levels = &.{ 1, 2, 3, 4 } } },
    };

    var res = try zinq.electronic_structure.run(f64, std.testing.io, ci, false, gpa);
    defer res.deinit(gpa);

    try std.testing.expectApproxEqAbs(res.energy[0], try energyOf(opt), TOLERANCE);
}

// Compares the energy with the CI energy in the same active space of Hartree-Fock orbitals and with larger active spaces. Optimizing the orbitals can only lower the energy, and so can an active space that contains the smaller one, because the variational principle holds for the orbitals and for the CI coefficients. The improvement must be visible, otherwise the orbitals would not be optimized at all.
test "Optimized Orbitals and Larger Active Spaces Lower the Energy of Water (6-31G)" {
    var previous: f64 = std.math.inf(f64);

    for ([_][2]u32{ .{ 2, 2 }, .{ 4, 4 }, .{ 6, 5 } }) |space| {
        var opt = reference;

        opt.active_electrons, opt.active_orbitals = space;

        const ci = zinq.configuration_interaction.Options{
            .hartree_fock = opt.hartree_fock,
            .space = .{ .cas = .{ .active_electrons = space[0], .active_orbitals = space[1], .spin_penalty = 2 } },
        };

        var res = try zinq.electronic_structure.run(f64, std.testing.io, ci, false, gpa);
        defer res.deinit(gpa);

        const energy = try energyOf(opt);

        try std.testing.expect(energy < res.energy[0] - 1e-3);

        try std.testing.expect(energy < previous - 1e-3);

        previous = energy;
    }
}

// Stretches H2 until it consists of two hydrogen atoms. Two electrons in the bonding and the antibonding orbital are the smallest active space that describes two neutral atoms, so the energies of the singlet and of the triplet must equal two isolated atoms. Restricted Hartree-Fock keeps half of the wavefunction on two ions and is far too high, the well-known failure that this method corrects.
test "CASSCF(2,2) Singlet and Triplet of H2 Stretched to 8 Angstrom Equal Two Hydrogen Atoms (6-31G)" {
    const h2 = [_]zinq.molecular_system.Atom{
        // zig fmt: off
        .{ .element = "H", .coordinates = .{ 0.00, 0.00, 0.00 } },
        .{ .element = "H", .coordinates = .{ 0.00, 0.00, 8.00 } },
        // zig fmt: on
    };

    var atom = reference.hartree_fock;

    atom.system, atom.generalized, atom.multiplicity = .{ .{ .atoms = h2[0..1] }, .{}, 2 };

    var res_atom = try zinq.electronic_structure.run(f64, std.testing.io, atom, false, gpa);
    defer res_atom.deinit(gpa);

    for ([_]u32{ 1, 3 }) |multiplicity| {
        var opt = reference;

        opt.hartree_fock.system, opt.multiplicity = .{ .{ .atoms = &h2 }, multiplicity };

        opt.active_electrons, opt.active_orbitals = .{ 2, 2 };

        var res = try solve(opt);
        defer res.deinit(gpa);

        try std.testing.expectApproxEqAbs(2 * res_atom.energy[0], res.energy[0], TOLERANCE);

        try std.testing.expect(res.hartree_fock.energy[0] > res.energy[0] + 0.1);
    }
}

// Compares triplet H2 near its equilibrium with a generalized Hartree-Fock calculation of the same triplet. Two electrons of equal spin in two active orbitals form a single determinant, and optimizing its orbitals is exactly what Hartree-Fock does. The starting orbitals come from the singlet and are far from the solution, so the whole optimization is tested against a different algorithm.
test "CASSCF(2,2) Triplet of H2 Equals the Generalized Hartree-Fock Triplet (cc-pVDZ)" {
    var opt = reference;

    opt.hartree_fock.system = .{ .atoms = &.{
        .{ .element = "H", .coordinates = .{ 0.00, 0.00, 0.00 } },
        .{ .element = "H", .coordinates = .{ 0.00, 0.00, 0.74 } },
    } };

    opt.hartree_fock.basis, opt.multiplicity, opt.active_electrons, opt.active_orbitals = .{ "builtin:cc-pvdz", 3, 2, 2 };

    var hf = opt.hartree_fock;

    hf.generalized, hf.multiplicity = .{ .{}, 3 };

    var res = try zinq.electronic_structure.run(f64, std.testing.io, hf, false, gpa);
    defer res.deinit(gpa);

    try std.testing.expectApproxEqAbs(res.energy[0], try energyOf(opt), TOLERANCE);
}

// Averages two singlets with different weights. Only the ratio of the weights matters, so weights that are not normalized must give the same energies as the default equal weights. The whole weight on the ground state must reproduce the calculation of this state alone, and more weight on it must lower its energy at the cost of the excited state.
test "State Weights Are Normalized and Shift the Optimization Toward the State with the Larger Weight for Water (STO-3G)" {
    const weights = [_][]const f64{ &.{ 3, 3 }, &.{ 3, 1 }, &.{ 1, 0 } };

    var average = averaged(reference);

    average.hartree_fock.basis = "builtin:sto-3g";

    var equal = try solve(average);
    defer equal.deinit(gpa);

    var energies: [3][2]f64 = undefined;

    for (weights, &energies) |w, *energy| {
        var opt = average;

        opt.weights = w;

        var res = try solve(opt);
        defer res.deinit(gpa);

        energy.* = res.energy[0..2].*;
    }

    for (equal.energy[0..2], energies[0]) |e, a| try std.testing.expectApproxEqAbs(e, a, STATE_TOLERANCE);

    try std.testing.expect(energies[1][0] < energies[0][0] - 1e-4 and energies[1][1] > energies[0][1] + 1e-4);

    average.nstate = 1;

    try std.testing.expectApproxEqAbs(try energyOf(average), energies[2][0], TOLERANCE);
}

// Compares the energies with fitted and with exact integrals. The fitted integrals are used in the CI, in the orbital gradient, and in the orbital Hessian by algorithms different from those of the four-center integrals, and the error of the fit is small. The integrals held by the result prove that the fitted ones were really used.
test "Density-Fitted CASSCF(4,4) Energy of Water Is Close to the Exact Energy (6-31G)" {
    var fitted = reference;

    fitted.aux_basis = "builtin:def2-universal-jkfit";

    for ([_]bool{ false, true }) |fitted_reference| {
        if (fitted_reference) fitted.hartree_fock.aux_basis = fitted.aux_basis;

        var res = try solve(fitted);
        defer res.deinit(gpa);

        const ints = res.hartree_fock.ints;

        try std.testing.expectEqual([2]bool{ !fitted_reference, true }, [2]bool{ ints.g != null, ints.B != null });

        try std.testing.expectApproxEqAbs(try energyOf(reference), res.energy[0], FITTING_TOLERANCE);
    }
}

// Moves water by a rotation about two axes and a translation, lists its atoms in a different order, and uses three threads instead of one. None of this changes the Hamiltonian, and the optimization starts from the same orbitals, so it must find the same minimum.
test "CASSCF(4,4) Energy of Water Does Not Depend on Its Orientation, the Order of Its Atoms, or the Number of Threads (6-31G)" {
    var moved = [_]zinq.molecular_system.Atom{ water[2], water[0], water[1] };

    for (&moved) |*atom| {
        const x, const y, const z = atom.coordinates;

        const u, const v = .{ @cos(0.7) * x - @sin(0.7) * y, @sin(0.7) * x + @cos(0.7) * y };

        atom.coordinates = .{ u + 1.5, @cos(1.1) * v - @sin(1.1) * z - 2.5, @sin(1.1) * v + @cos(1.1) * z + 0.5 };
    }

    var single, var parallel = .{ reference, reference };

    single.nthreads, single.hartree_fock.nthreads = .{ 1, 1 };

    parallel.nthreads, parallel.hartree_fock.nthreads, parallel.hartree_fock.system = .{ 3, 3, .{ .atoms = &moved } };

    try std.testing.expectApproxEqAbs(try energyOf(single), try energyOf(parallel), TOLERANCE);
}

/// Returns the input with the average of the two lowest states with equal weights.
fn averaged(opt: zinq.casscf.Options) zinq.casscf.Options {
    var average = opt;

    average.nstate = 2;

    return average;
}

/// Returns the ground state energy of the input in Eh.
fn energyOf(opt: zinq.casscf.Options) !f64 {
    var res = try solve(opt);
    defer res.deinit(gpa);

    return res.energy[0];
}

/// Runs the CASSCF calculation of the input.
fn solve(opt: zinq.casscf.Options) !zinq.casscf.Result(f64) {
    return try zinq.electronic_structure.run(f64, std.testing.io, opt, false, gpa);
}
