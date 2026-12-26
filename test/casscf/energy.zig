//! Tests of the CASSCF energies: reference values, limiting active spaces, dissociation, state averaging, and invariance.

const std = @import("std");
const zinq = @import("zinq");

const gpa = std.testing.allocator;

const changed = @import("../support.zig").changed;
const energyOf = @import("../support.zig").energyOf;
const expectClose = @import("../support.zig").expectClose;
const h2 = @import("../molecules.zig").h2;
const minimum_water = @import("../molecules.zig").minimum_water;
const moved = @import("../molecules.zig").moved;
const reordered_water = @import("../molecules.zig").reordered_water;
const solve = @import("../support.zig").solve;
const stretched_h2 = @import("../molecules.zig").stretched_h2;

/// Largest accepted deviation in Eh of energies that are equal in exact arithmetic.
const TOLERANCE = 1e-11;

/// Largest accepted deviation in Eh of a single state in an average, whose energy is not stationary and depends on the orbital convergence.
const STATE_TOLERANCE = 1e-10;

/// Largest accepted error in Eh of the density-fitted energies.
const FITTING_TOLERANCE = 5e-5;

/// Tightly converged CASSCF calculation of the ground state of water with four electrons in four active orbitals.
const reference = zinq.casscf.Options{
    .hartree_fock = .{ .system = .{ .atoms = &minimum_water }, .basis = "builtin:6-31g", .threshold = 1e-12 },
    .active_electrons = 4,
    .active_orbitals = 4,
    .orbital_threshold = 1e-10,
    .spin_penalty = 2,
    .threshold = 1e-12,
};

// The separate program has its own integral code and minimizes the energy by a quasi-Newton method with finite differences.
test "CASSCF(4,4) Energies of the Ground State and the Triplet of Water Match Independent Reference Values (6-31G)" {
    try std.testing.expectApproxEqAbs(-76.03656877959766, try energyOf(reference), TOLERANCE);

    try std.testing.expectApproxEqAbs(-75.75300940234004, try energyOf(changed(reference, .{ .multiplicity = 3 })), TOLERANCE);
}

// Only the average is stationary with respect to the orbitals, so the energies of the single states have a looser tolerance.
test "State-Averaged CASSCF(4,4) Energies of Two Singlets of Water Match Independent Reference Values (6-31G)" {
    var res = try solve(changed(reference, .{ .nstate = 2 }));
    defer res.deinit(gpa);

    const expected = [_]f64{ -75.99745260841941, -75.71385896441504 };

    try expectClose(&expected, res.energy[0..2], STATE_TOLERANCE);

    try std.testing.expectApproxEqAbs(0.5 * (expected[0] + expected[1]), 0.5 * (res.energy[0] + res.energy[1]), TOLERANCE);
}

// Only the Hartree-Fock determinant exists, and its best orbitals are those of Hartree-Fock.
test "CASSCF with Completely Filled Active Orbitals Equals the Hartree-Fock Energy of Water (6-31G)" {
    for ([_]u32{ 1, 3, 5 }) |orbitals| {
        var res = try solve(changed(reference, .{ .active_electrons = 2 * orbitals, .active_orbitals = orbitals }));
        defer res.deinit(gpa);

        try std.testing.expectApproxEqAbs(res.hartree_fock.energy[0], res.energy[0], TOLERANCE);
    }
}

// The wavefunction is the full CI one, which does not depend on the orbitals.
test "CASSCF with All Electrons and Orbitals Active Equals the Full CI Energy of Water (STO-3G)" {
    const opt = changed(reference, .{ .hartree_fock = .{ .basis = "builtin:sto-3g" }, .active_electrons = 10, .active_orbitals = 7 });

    const full_ci = zinq.configuration_interaction.Options{
        .hartree_fock = opt.hartree_fock,
        .space = .{ .excitations = .{ .levels = &.{ 1, 2, 3, 4 } } },
    };

    const energy = try energyOf(full_ci);

    try std.testing.expectApproxEqAbs(energy, try energyOf(opt), TOLERANCE);
}

// By the variational principle, optimized orbitals and a larger space containing the smaller one can only lower the energy.
test "Optimized Orbitals and Larger Active Spaces Lower the Energy of Water (6-31G)" {
    var previous: f64 = std.math.inf(f64);

    for ([_][2]u32{ .{ 2, 2 }, .{ 4, 4 }, .{ 6, 5 } }) |space| {
        var opt = reference;

        opt.active_electrons, opt.active_orbitals = space;

        const casci = zinq.configuration_interaction.Options{
            .hartree_fock = opt.hartree_fock,
            .space = .{ .cas = .{ .active_electrons = space[0], .active_orbitals = space[1], .spin_penalty = 2 } },
        };

        const unoptimized = try energyOf(casci);

        const energy = try energyOf(opt);

        try std.testing.expect(energy < unoptimized - 1e-3 and energy < previous - 1e-3);

        previous = energy;
    }
}

// Two electrons in the two orbitals describe two neutral atoms, while restricted Hartree-Fock keeps ionic terms and is too high.
test "CASSCF(2,2) Singlet and Triplet of H2 Stretched to 8 Angstrom Equal Two Hydrogen Atoms (6-31G)" {
    var atom = reference.hartree_fock;

    atom.system, atom.generalized, atom.multiplicity = .{ .{ .atoms = stretched_h2[0..1] }, .{}, 2 };

    const separated = 2 * try energyOf(atom);

    for ([_]u32{ 1, 3 }) |multiplicity| {
        var opt = reference;

        opt.hartree_fock.system, opt.multiplicity = .{ .{ .atoms = &stretched_h2 }, multiplicity };

        opt.active_electrons, opt.active_orbitals = .{ 2, 2 };

        var res = try solve(opt);
        defer res.deinit(gpa);

        try std.testing.expectApproxEqAbs(separated, res.energy[0], TOLERANCE);

        try std.testing.expect(res.hartree_fock.energy[0] > res.energy[0] + 0.1);
    }
}

// Two electrons of equal spin in two orbitals form a single determinant, whose orbitals Hartree-Fock optimizes by a different algorithm.
test "CASSCF(2,2) Triplet of H2 Equals the Generalized Hartree-Fock Triplet (cc-pVDZ)" {
    var opt = changed(reference, .{ .hartree_fock = .{ .system = .{ .atoms = &h2 } } });

    opt.hartree_fock.basis, opt.multiplicity, opt.active_electrons, opt.active_orbitals = .{ "builtin:cc-pvdz", 3, 2, 2 };

    const triplet = changed(opt.hartree_fock, .{ .generalized = .{}, .multiplicity = 3 });

    try std.testing.expectApproxEqAbs(try energyOf(triplet), try energyOf(opt), TOLERANCE);
}

// Only the ratio of the weights matters, and more weight on the ground state lowers its energy at the cost of the excited one.
test "State Weights Are Normalized and Shift the Optimization Toward the State with the Larger Weight for Water (STO-3G)" {
    const weights = [_][]const f64{ &.{ 3, 3 }, &.{ 3, 1 }, &.{ 1, 0 } };

    const average = changed(reference, .{ .nstate = 2, .hartree_fock = .{ .basis = "builtin:sto-3g" } });

    var equal = try solve(average);
    defer equal.deinit(gpa);

    var energies: [3][2]f64 = undefined;

    for (weights, &energies) |w, *energy| {
        var res = try solve(changed(average, .{ .weights = w }));
        defer res.deinit(gpa);

        energy.* = res.energy[0..2].*;
    }

    try expectClose(equal.energy[0..2], &energies[0], STATE_TOLERANCE);

    try std.testing.expect(energies[1][0] < energies[0][0] - 1e-4 and energies[1][1] > energies[0][1] + 1e-4);

    try std.testing.expectApproxEqAbs(try energyOf(changed(average, .{ .nstate = 1 })), energies[2][0], TOLERANCE);
}

// The fitted integrals enter the CI and the orbital derivatives, and the stored integrals prove that they were used.
test "Density-Fitted CASSCF(4,4) Energy of Water Is Close to the Exact Energy (6-31G)" {
    var fitted = changed(reference, .{ .aux_basis = "builtin:def2-universal-jkfit" });

    for ([_]bool{ false, true }) |fitted_reference| {
        if (fitted_reference) fitted.hartree_fock.aux_basis = fitted.aux_basis;

        var res = try solve(fitted);
        defer res.deinit(gpa);

        const ints = res.hartree_fock.ints;

        try std.testing.expectEqual([2]bool{ !fitted_reference, true }, [2]bool{ ints.g != null, ints.B != null });

        try std.testing.expectApproxEqAbs(try energyOf(reference), res.energy[0], FITTING_TOLERANCE);
    }
}

// None of these changes affects the Hamiltonian or the orbitals from which the optimization starts.
test "CASSCF(4,4) Energy of Water Does Not Depend on Its Orientation, the Order of Its Atoms, or the Number of Threads (6-31G)" {
    const atoms = moved(reordered_water);

    var single, var parallel = .{ reference, reference };

    single.nthreads, single.hartree_fock.nthreads = .{ 1, 1 };

    parallel.nthreads, parallel.hartree_fock.nthreads, parallel.hartree_fock.system = .{ 3, 3, .{ .atoms = &atoms } };

    try std.testing.expectApproxEqAbs(try energyOf(single), try energyOf(parallel), TOLERANCE);
}
