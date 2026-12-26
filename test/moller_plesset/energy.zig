//! Tests of the second-order Møller-Plesset energy: reference values, equivalent algorithms, and invariance to the molecular description.

const std = @import("std");
const zinq = @import("zinq");

const gpa = std.testing.allocator;

const changed = @import("../support.zig").changed;
const energyOf = @import("../support.zig").energyOf;
const expectSameEnergy = @import("../support.zig").expectSameEnergy;
const h2 = @import("../molecules.zig").h2;
const helium_pair = @import("../molecules.zig").helium_pair;
const minimum_water = @import("../molecules.zig").minimum_water;
const moved = @import("../molecules.zig").moved;
const references = @import("../support.zig").references;
const reordered_water = @import("../molecules.zig").reordered_water;
const solve = @import("../support.zig").solve;

/// Largest accepted deviation in Eh of energies that are equal in exact arithmetic.
const TOLERANCE = 1e-11;

/// Largest accepted error in Eh of the energies with density fitting and with the COSX reference.
const FITTING_TOLERANCE = 1e-4;

/// Tightly converged closed-shell MP2 calculation of water from which the tested inputs are derived.
const reference = zinq.moller_plesset.Options{
    .hartree_fock = .{ .system = .{ .atoms = &minimum_water }, .basis = "builtin:sto-3g", .threshold = 1e-12 },
};

// The numbers are stored from Zinq and were reproduced by a separate program with its own integral code.
test "Restricted MP2 Energy of Water in STO-3G and cc-pVDZ Matches Stored Reference Values" {
    try std.testing.expectApproxEqAbs(-75.00485505690857, try energyOf(reference), TOLERANCE);

    const opt = changed(reference, .{ .hartree_fock = .{ .basis = "builtin:cc-pvdz" } });

    try std.testing.expectApproxEqAbs(-76.22985468171946, try energyOf(opt), TOLERANCE);
}

// The restricted formula follows from the general one by summing over the spins of every electron pair.
test "Generalized MP2 Energy of Closed-Shell Water Equals the Restricted Energy (6-31G)" {
    const restricted = changed(reference, .{ .hartree_fock = .{ .basis = "builtin:6-31g" } });

    try expectSameEnergy(restricted, changed(restricted, .{ .hartree_fock = .{ .generalized = .{} } }), TOLERANCE);
}

// The fit is applied to the correlation energy only or also to the reference, each with its own auxiliary basis.
test "Density-Fitted MP2 Energy of Water Is Close to the Exact Energy for RHF and GHF (cc-pVDZ)" {
    for (references) |generalized| {
        const exact = changed(reference, .{ .hartree_fock = .{ .basis = "builtin:cc-pvdz", .generalized = generalized } });

        var fitted = changed(exact, .{ .aux_basis = "builtin:cc-pvdz-rifit" });

        try expectSameEnergy(exact, fitted, FITTING_TOLERANCE);

        fitted.hartree_fock.aux_basis = "builtin:def2-universal-jkfit";

        try expectSameEnergy(exact, fitted, FITTING_TOLERANCE);
    }
}

// The energies are nearly equal by design, so only the stored integrals prove which algorithm was used.
test "Fitted Integrals Are Stored Only with an Auxiliary Basis and Four-Center Ones Only for an Exact Reference (STO-3G)" {
    const correlation = changed(reference, .{ .aux_basis = "builtin:def2-universal-jkfit" });

    const both = changed(correlation, .{ .hartree_fock = .{ .aux_basis = correlation.aux_basis } });

    const expected = [_][2]bool{ .{ true, false }, .{ true, true }, .{ false, true } };

    for ([_]zinq.moller_plesset.Options{ reference, correlation, both }, expected) |opt, stored| {
        var res = try solve(opt);
        defer res.deinit(gpa);

        const ints = res.hartree_fock.ints;

        try std.testing.expectEqual(stored, [2]bool{ ints.g != null, ints.B != null });
    }
}

// The grid changes the orbitals and their energies only slightly.
test "MP2 Energy of Water on a COSX Reference Is Close to the Exact Energy (STO-3G)" {
    const opt = changed(reference, .{ .hartree_fock = .{ .cosx = .{ .grid = .{ .radial = 50, .angular = 110 } } } });

    try expectSameEnergy(reference, opt, FITTING_TOLERANCE);
}

// A double excitation needs two electrons and two empty spin orbitals.
test "MP2 Correlation Energy Vanishes for One Electron and Without Empty Orbitals" {
    const helium = changed(reference, .{ .hartree_fock = .{ .system = .{ .atoms = helium_pair[0..1] } } });

    var hydrogen = changed(reference, .{ .hartree_fock = .{ .system = .{ .atoms = h2[0..1] } } });

    hydrogen.hartree_fock.basis, hydrogen.hartree_fock.generalized = .{ "builtin:cc-pvdz", .{} };

    hydrogen.hartree_fock.multiplicity = 2;

    for ([_]zinq.moller_plesset.Options{ hydrogen, helium }) |opt| {
        var res = try solve(opt);
        defer res.deinit(gpa);

        try std.testing.expectApproxEqAbs(res.hartree_fock.energy[0], res.energy[0], TOLERANCE);
    }
}

// A difference would reveal a race condition or contributions that are lost or counted twice.
test "MP2 and Density-Fitted MP2 Energies of Water Are the Same with One and Three Threads (6-31G)" {
    for ([_]?[]const u8{ null, "builtin:def2-universal-jkfit" }) |aux_basis| {
        var single = changed(reference, .{ .hartree_fock = .{ .basis = "builtin:6-31g" }, .aux_basis = aux_basis });

        single.nthreads, single.hartree_fock.nthreads = .{ 1, 1 };

        try expectSameEnergy(single, changed(single, .{ .nthreads = 3, .hartree_fock = .{ .nthreads = 3 } }), TOLERANCE);
    }
}

// The Hamiltonian contains only distances, and complete shells span the same space after a rotation.
test "MP2 Energy of Water Does Not Change When the Molecule Is Rotated and Translated (cc-pVDZ)" {
    const atoms = moved(minimum_water);

    const original = changed(reference, .{ .hartree_fock = .{ .basis = "builtin:cc-pvdz" } });

    try expectSameEnergy(original, changed(original, .{ .hartree_fock = .{ .system = .{ .atoms = &atoms } } }), TOLERANCE);
}

// The order of the atoms only permutes the basis functions.
test "MP2 Energy of Water Does Not Change When Its Atoms Are Reordered (STO-3G)" {
    const opt = changed(reference, .{ .hartree_fock = .{ .system = .{ .atoms = &reordered_water } } });

    try expectSameEnergy(reference, opt, TOLERANCE);
}
