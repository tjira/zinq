//! Tests of the second-order Møller-Plesset energy: reference values, equivalent algorithms, and invariance to the molecular description.

const std = @import("std");
const zinq = @import("zinq");

const gpa = std.testing.allocator;

/// Largest accepted deviation in Eh of energies that are equal in exact arithmetic.
const TOLERANCE = 1e-11;

/// Largest accepted error in Eh of the energies with density fitting and with the COSX reference.
const FITTING_TOLERANCE = 1e-4;

/// Water at the HF/STO-3G minimum in angstrom.
const water = [_]zinq.molecular_system.Atom{
    // zig fmt: off
    .{ .element = "O", .coordinates = .{ -0.04258450997111, -0.01476388998998, -0.01697828998848 } },
    .{ .element = "H", .coordinates = .{  0.65343267955670, -0.51640034964967,  0.47581993967720 } },
    .{ .element = "H", .coordinates = .{  0.38535181973857,  0.87626423940553, -0.06024164995913 } },
    // zig fmt: on
};

/// Tightly converged closed-shell MP2 calculation of water from which the tested inputs are derived.
const reference = zinq.moller_plesset.Options{
    .hartree_fock = .{ .system = .{ .atoms = &water }, .basis = "builtin:sto-3g", .threshold = 1e-12 },
};

// Compares the total energies of water in a minimal basis and in a basis with d functions with numbers stored from Zinq, which a separate program with its own integral code reproduced by the spin-orbital formula. The second-order energy is a unique number for a given geometry and basis when all electrons are correlated, so any deviation means that the reference, the integral transformation, or the sum over the electron pairs changed.
test "Restricted MP2 Energy of Water in STO-3G and cc-pVDZ Matches Stored Reference Values" {
    try std.testing.expectApproxEqAbs(-75.00485505690857, try energyOf(reference), TOLERANCE);

    var opt = reference;

    opt.hartree_fock.basis = "builtin:cc-pvdz";

    try std.testing.expectApproxEqAbs(-76.22985468171946, try energyOf(opt), TOLERANCE);
}

// Solves closed-shell water with spin orbitals and with doubly occupied spatial orbitals. The restricted formula results from the general one by summing over the spins of every electron pair, so both must give the same energy although they use different numerators, and an error in the weights of the pairs with equal and opposite spins would separate them.
test "Generalized MP2 Energy of Closed-Shell Water Equals the Restricted Energy (6-31G)" {
    var restricted = reference;

    restricted.hartree_fock.basis = "builtin:6-31g";

    var generalized = restricted;

    generalized.hartree_fock.generalized = .{};

    try expectSameEnergy(restricted, generalized, TOLERANCE);
}

// Compares the energy with integrals expanded in auxiliary basis sets with the energy with exact four-center integrals. The fit is applied either to the correlation energy only or also to the reference, for which a different auxiliary basis is used because each of them is designed for its own type of integrals. The fitting errors are only tens of microhartrees per atom, so the deviation must stay below the looser tolerance.
test "Density-Fitted MP2 Energy of Water Is Close to the Exact Energy for RHF and GHF (cc-pVDZ)" {
    for ([_]bool{ false, true }) |generalized| {
        var exact = reference;

        exact.hartree_fock.basis, exact.hartree_fock.generalized = .{ "builtin:cc-pvdz", if (generalized) .{} else null };

        var fitted = exact;

        fitted.aux_basis = "builtin:cc-pvdz-rifit";

        try expectSameEnergy(exact, fitted, FITTING_TOLERANCE);

        fitted.hartree_fock.aux_basis = "builtin:def2-universal-jkfit";

        try expectSameEnergy(exact, fitted, FITTING_TOLERANCE);
    }
}

// Checks which integrals the result holds without fitting, with a fitted correlation energy, and with a fitted reference. The energies are nearly equal by design, so an ignored auxiliary basis would pass the comparison of energies unnoticed. The exact reference needs the four-center integrals, and the fitted correlation energy needs the three-center ones, so their presence proves which algorithm was really used.
test "Fitted Integrals Are Stored Only with an Auxiliary Basis and Four-Center Ones Only for an Exact Reference (STO-3G)" {
    var correlation = reference;

    correlation.aux_basis = "builtin:def2-universal-jkfit";

    var both = correlation;

    both.hartree_fock.aux_basis = correlation.aux_basis;

    const expected = [_][2]bool{ .{ true, false }, .{ true, true }, .{ false, true } };

    for ([_]zinq.moller_plesset.Options{ reference, correlation, both }, expected) |opt, stored| {
        var res = try zinq.electronic_structure.run(f64, std.testing.io, opt, false, gpa);
        defer res.deinit(gpa);

        const ints = res.hartree_fock.ints;

        try std.testing.expectEqual(stored, [2]bool{ ints.g != null, ints.B != null });
    }
}

// Compares the energy on a reference with numerically integrated exchange with the exact energy. The grid changes the orbitals and their energies only slightly, and the correlation energy depends on them smoothly, so the total energy must stay close to the exact one.
test "MP2 Energy of Water on a COSX Reference Is Close to the Exact Energy (STO-3G)" {
    var opt = reference;

    opt.hartree_fock.cosx = .{ .grid = .{ .radial = 50, .angular = 110 } };

    try expectSameEnergy(reference, opt, FITTING_TOLERANCE);
}

// Calculates systems without any electron pair or without any empty orbital. The correlation energy describes the simultaneous excitation of two electrons, which needs two electrons and two empty spin orbitals, so it must be exactly zero for the hydrogen atom in any basis and for the helium atom in a minimal basis, where both spin orbitals are occupied. The empty sums must be handled without an error.
test "MP2 Correlation Energy Vanishes for One Electron and Without Empty Orbitals" {
    var hydrogen, var helium = .{ reference, reference };

    hydrogen.hartree_fock.system = .{ .atoms = &.{.{ .element = "H", .coordinates = .{ 0, 0, 0 } }} };

    hydrogen.hartree_fock.basis, hydrogen.hartree_fock.generalized = .{ "builtin:cc-pvdz", .{} };

    hydrogen.hartree_fock.multiplicity = 2;

    helium.hartree_fock.system = .{ .atoms = &.{.{ .element = "He", .coordinates = .{ 0, 0, 0 } }} };

    for ([_]zinq.moller_plesset.Options{ hydrogen, helium }) |opt| {
        var res = try zinq.electronic_structure.run(f64, std.testing.io, opt, false, gpa);
        defer res.deinit(gpa);

        try std.testing.expectApproxEqAbs(res.hartree_fock.energy[0], res.energy[0], TOLERANCE);
    }
}

// Computes the energy with one and with three threads. The threads only divide the same operations among themselves, so a difference would reveal a race condition or contributions that are lost or counted twice.
test "MP2 and Density-Fitted MP2 Energies of Water Are the Same with One and Three Threads (6-31G)" {
    for ([_]?[]const u8{ null, "builtin:def2-universal-jkfit" }) |aux_basis| {
        var single = reference;

        single.hartree_fock.basis, single.aux_basis = .{ "builtin:6-31g", aux_basis };

        single.nthreads, single.hartree_fock.nthreads = .{ 1, 1 };

        var parallel = single;

        parallel.nthreads, parallel.hartree_fock.nthreads = .{ 3, 3 };

        try expectSameEnergy(single, parallel, TOLERANCE);
    }
}

// Moves water by a rotation about two axes and a translation. The Hamiltonian contains only distances between particles, and complete shells of basis functions span the same space after a rotation, so neither the reference nor the correlation energy can change. The empty orbitals contain much of the d functions, which the reference energy hardly notices.
test "MP2 Energy of Water Does Not Change When the Molecule Is Rotated and Translated (cc-pVDZ)" {
    var moved = water;

    for (&moved, water) |*atom, original| {
        const x, const y, const z = original.coordinates;

        const u, const v = .{ @cos(0.7) * x - @sin(0.7) * y, @sin(0.7) * x + @cos(0.7) * y };

        atom.coordinates = .{ u + 1.5, @cos(1.1) * v - @sin(1.1) * z - 2.5, @sin(1.1) * v + @cos(1.1) * z + 0.5 };
    }

    var original = reference;

    original.hartree_fock.basis = "builtin:cc-pvdz";

    var opt = original;

    opt.hartree_fock.system = .{ .atoms = &moved };

    try expectSameEnergy(original, opt, TOLERANCE);
}

// Lists the same atoms in a different order. The order only permutes the basis functions, over which the integral transformation sums, so the energy cannot change.
test "MP2 Energy of Water Does Not Change When Its Atoms Are Reordered (STO-3G)" {
    var opt = reference;

    opt.hartree_fock.system = .{ .atoms = &.{ water[2], water[0], water[1] } };

    try expectSameEnergy(reference, opt, TOLERANCE);
}

/// Returns the total Møller-Plesset energy of the input in Eh.
fn energyOf(opt: zinq.moller_plesset.Options) !f64 {
    var res = try zinq.electronic_structure.run(f64, std.testing.io, opt, false, gpa);
    defer res.deinit(gpa);

    return res.energy[0];
}

/// Expects two inputs to give the same total energy within the tolerance in Eh.
fn expectSameEnergy(expected: zinq.moller_plesset.Options, actual: zinq.moller_plesset.Options, tolerance: f64) !void {
    try std.testing.expectApproxEqAbs(try energyOf(expected), try energyOf(actual), tolerance);
}
