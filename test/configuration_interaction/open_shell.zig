//! Tests of CI with open-shell references: reference values, one electron, dissociation, and invariance to the choice of the spin axes.

const std = @import("std");
const zinq = @import("zinq");

const gpa = std.testing.allocator;

const changed = @import("../support.zig").changed;
const energyOf = @import("../support.zig").energyOf;
const expectClose = @import("../support.zig").expectClose;
const hydroxyl = @import("../molecules.zig").hydroxyl;
const rotateSpins = @import("../support.zig").rotateSpins;
const solve = @import("../support.zig").solve;
const stretched_h2 = @import("../molecules.zig").stretched_h2;

/// Largest accepted deviation in Eh of energies that are equal in exact arithmetic.
const TOLERANCE = 1e-11;

/// Tightly converged CISD calculation of four states of the hydroxyl radical on its doublet reference.
const reference = zinq.configuration_interaction.Options{
    .hartree_fock = .{
        .system = .{ .atoms = &hydroxyl },
        .basis = "builtin:sto-3g",
        .generalized = .{},
        .multiplicity = 2,
        .threshold = 1e-12,
    },
    .nstate = 4,
};

// Exchanged spins cannot stay hidden in an open shell. In full CI all four components of the ground state are degenerate.
test "CISD and Full CI Energies of the OH Doublet Match Independent Reference Values (STO-3G)" {
    var cisd = try solve(reference);
    defer cisd.deinit(gpa);

    var full = try solve(changed(reference, .{ .space = .{ .excitations = .{ .levels = &.{ 1, 2, 3 } } } }));
    defer full.deinit(gpa);

    const expected = [_]f64{ -74.38718443158041, -74.36491359871872, -74.36416065914716 };

    try expectClose(&expected, cisd.energy[0..3], TOLERANCE);

    for (full.energy[0..4]) |energy| try std.testing.expectApproxEqAbs(-74.38718477149359, energy, TOLERANCE);
}

// A single electron has nothing to correlate with, and every level appears for both directions of its spin.
test "CI States of the Hydrogen Atom Are Spin-Degenerate and Start with the Hartree-Fock Energy (cc-pVDZ)" {
    var opt = changed(reference, .{ .hartree_fock = .{ .system = .{ .atoms = hydroxyl[1..2] } } });

    opt.hartree_fock.basis, opt.nstate, opt.space = .{ "builtin:cc-pvdz", 10, .{ .excitations = .{ .levels = &.{1} } } };

    var res = try solve(opt);
    defer res.deinit(gpa);

    try std.testing.expectApproxEqAbs(res.hartree_fock.energy[0], res.energy[0], TOLERANCE);

    for (0..5) |k| try std.testing.expectApproxEqAbs(res.energy[2 * k], res.energy[2 * k + 1], TOLERANCE);
}

// The singlet and the triplet of two separated atoms are degenerate, although the restricted reference is half ionic.
test "Four Lowest Full CI States of H2 Stretched to 8 Angstrom Equal Two Hydrogen Atoms (6-31G)" {
    const atom = changed(reference.hartree_fock, .{ .system = .{ .atoms = stretched_h2[0..1] }, .basis = "builtin:6-31g" });

    const separated = 2 * try energyOf(atom);

    for ([_]u32{ 1, 3 }) |multiplicity| {
        var opt = reference;

        opt.hartree_fock.system, opt.hartree_fock.basis = .{ .{ .atoms = &stretched_h2 }, "builtin:6-31g" };

        opt.hartree_fock.generalized, opt.hartree_fock.multiplicity = .{ if (multiplicity == 1) null else .{}, multiplicity };

        var res = try solve(opt);
        defer res.deinit(gpa);

        for (res.energy[0..4]) |energy| try std.testing.expectApproxEqAbs(separated, energy, TOLERANCE);
    }
}

// The Hamiltonian does not contain spin. The rotated orbitals mix alpha and beta, which tests all matrix elements between them.
test "CISD Energies of the OH Doublet Do Not Change When Its Spins Are Rotated (STO-3G)" {
    var hf = try solve(reference.hartree_fock);

    rotateSpins(&hf.C_mo);

    var rotated = try zinq.configuration_interaction.solve(f64, std.testing.io, reference, hf, null, false, gpa);
    defer rotated.deinit(gpa);

    var res = try solve(reference);
    defer res.deinit(gpa);

    try expectClose(res.energy[0..4], rotated.energy[0..4], TOLERANCE);
}
