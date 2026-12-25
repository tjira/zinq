//! Tests of Møller-Plesset perturbation theory for open shells: reference values, the full CI limit, dissociation, and spin rotations.

const std = @import("std");
const zinq = @import("zinq");

const gpa = std.testing.allocator;

/// Largest accepted deviation in Eh of energies that are equal in exact arithmetic.
const TOLERANCE = 1e-11;

/// Hydroxyl radical in angstrom.
const hydroxyl = [_]zinq.molecular_system.Atom{
    // zig fmt: off
    .{ .element = "O", .coordinates = .{ 0.00, 0.00, 0.00 } },
    .{ .element = "H", .coordinates = .{ 0.00, 0.00, 0.97 } },
    // zig fmt: on
};

/// Tightly converged doublet reference of the hydroxyl radical from which the tested inputs are derived.
const reference = zinq.hartree_fock.Options{
    .system = .{ .atoms = &hydroxyl },
    .basis = "builtin:sto-3g",
    .generalized = .{},
    .multiplicity = 2,
    .threshold = 1e-12,
};

// Compares the total energies of a radical up to the sixth order with numbers stored from Zinq, which a separate program with its own integral code reproduced. The alpha and beta orbitals differ in an open shell, so unlike in closed-shell molecules an exchange of the two spins or a wrong weight of one of them cannot stay hidden.
test "MP2 to MP6 Energies of the OH Doublet Match Stored Reference Values (STO-3G)" {
    const expected = [_]f64{ -74.37848006485116, -74.38390110176230, -74.38588485056921, -74.38663500015153, -74.38692900918775 };

    for (expected, 2..) |energy, order| try std.testing.expectApproxEqAbs(energy, try energyOf(reference, @intCast(order)), TOLERANCE);
}

// Compares a very high order of the series of a radical with the full CI energy. The converged series is the exact energy in the given basis whatever the spin of the reference, and the spin contamination of the reference must disappear with increasing order because the exact wavefunction is a pure doublet.
test "MP60 Energy of the OH Doublet Converges to the Full CI Energy (STO-3G)" {
    const levels = [_]u32{ 1, 2, 3 };

    const ci = zinq.configuration_interaction.Options{ .hartree_fock = reference, .space = .{ .excitations = .{ .levels = &levels } } };

    var res = try zinq.electronic_structure.run(f64, std.testing.io, ci, false, gpa);
    defer res.deinit(gpa);

    try std.testing.expectApproxEqAbs(res.energy[0], try energyOf(reference, 60), TOLERANCE);
}

// Compares triplet H2 with a very long bond with two hydrogen atoms. Each atom has a single electron, which has no partner to correlate with, and the interaction of the distant atoms vanishes, so the molecule must have the energy of the two atoms in every order.
test "MP2 and MP3 Energies of Triplet H2 Stretched to 50 Angstrom Equal Two Hydrogen Atoms (6-31G)" {
    const h2 = [_]zinq.molecular_system.Atom{
        // zig fmt: off
        .{ .element = "H", .coordinates = .{ 0.00, 0.00,  0.00 } },
        .{ .element = "H", .coordinates = .{ 0.00, 0.00, 50.00 } },
        // zig fmt: on
    };

    var atom, var molecule = .{ reference, reference };

    atom.system, molecule.system = .{ .{ .atoms = h2[0..1] }, .{ .atoms = &h2 } };

    atom.basis, molecule.basis, molecule.multiplicity = .{ "builtin:6-31g", "builtin:6-31g", 3 };

    for ([_]u32{ 2, 3 }) |order| {
        try std.testing.expectApproxEqAbs(2 * try energyOf(atom, order), try energyOf(molecule, order), TOLERANCE);
    }
}

// Places a helium atom far from the radical. Fragments that do not interact must have additive energies in every order also when one of them is an open shell, whose electrons are correlated with different numbers of alpha and beta partners.
test "MP2 and MP3 Energies of the OH Doublet and a Helium Atom 50 Angstrom Away Are Additive (6-31G)" {
    const helium = zinq.molecular_system.Atom{ .element = "He", .coordinates = .{ 0, 0, 50 } };

    var radical, var atom, var both = .{ reference, reference, reference };

    radical.basis, atom.basis, both.basis = .{ "builtin:6-31g", "builtin:6-31g", "builtin:6-31g" };

    atom.system, both.system, atom.multiplicity = .{ .{ .atoms = &.{helium} }, .{ .atoms = &(hydroxyl ++ .{helium}) }, 1 };

    for ([_]u32{ 2, 3 }) |order| {
        const sum = try energyOf(radical, order) + try energyOf(atom, order);

        try std.testing.expectApproxEqAbs(sum, try energyOf(both, order), TOLERANCE);
    }
}

// Rotates the spins of all orbitals of a converged radical by the same angle and calculates the correlation energy again. The Hamiltonian does not contain spin, so the choice of the spin axes cannot change any order. The rotated orbitals mix alpha and beta and have no definite spin along the usual axis, by which the excitations are otherwise selected, so all of them must be generated, which the usual orbitals never require.
test "MP2 to MP4 Energies of the OH Doublet Do Not Change When Its Spins Are Rotated (STO-3G)" {
    for ([_]u32{ 2, 3, 4 }) |order| {
        const opt = zinq.moller_plesset.Options{ .hartree_fock = reference, .order = order };

        var hf = try zinq.electronic_structure.run(f64, std.testing.io, reference, false, gpa);

        const n, const cos, const sin = .{ hf.ints.sys.nbf, @cos(0.4), @sin(0.4) };

        for (0..n) |mu| for (0..2 * n) |p| {
            const a, const b = .{ hf.C_mo.at(mu, p), hf.C_mo.at(n + mu, p) };

            hf.C_mo.ptr(mu, p).*, hf.C_mo.ptr(n + mu, p).* = .{ cos * a - sin * b, sin * a + cos * b };
        };

        var res = try zinq.moller_plesset.solve(f64, std.testing.io, opt, hf, false, gpa);
        defer res.deinit(gpa);

        try std.testing.expectApproxEqAbs(try energyOf(reference, order), res.energy[0], TOLERANCE);
    }
}

/// Returns the total Møller-Plesset energy of the order in Eh on the Hartree-Fock reference.
fn energyOf(hf: zinq.hartree_fock.Options, order: u32) !f64 {
    const opt = zinq.moller_plesset.Options{ .hartree_fock = hf, .order = order };

    var res = try zinq.electronic_structure.run(f64, std.testing.io, opt, false, gpa);
    defer res.deinit(gpa);

    return res.energy[0];
}
