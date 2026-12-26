//! Tests of Møller-Plesset perturbation theory for open shells: reference values, the full CI limit, dissociation, and spin rotations.

const std = @import("std");
const zinq = @import("zinq");

const gpa = std.testing.allocator;

const changed = @import("../support.zig").changed;
const energyOf = @import("../support.zig").energyOf;
const energyOfOrder = @import("../support.zig").energyOfOrder;
const hydroxyl = @import("../molecules.zig").hydroxyl;
const rotateSpins = @import("../support.zig").rotateSpins;
const solve = @import("../support.zig").solve;

/// Largest accepted deviation in Eh of energies that are equal in exact arithmetic.
const TOLERANCE = 1e-11;

/// Tightly converged doublet reference of the hydroxyl radical from which the tested inputs are derived.
const reference = zinq.hartree_fock.Options{
    .system = .{ .atoms = &hydroxyl },
    .basis = "builtin:sto-3g",
    .generalized = .{},
    .multiplicity = 2,
    .threshold = 1e-12,
};

// The numbers are stored from Zinq and were reproduced by a separate program. Exchanged spins cannot stay hidden in an open shell.
test "MP2 to MP6 Energies of the OH Doublet Match Stored Reference Values (STO-3G)" {
    const expected = [_]f64{ -74.37848006485116, -74.38390110176230, -74.38588485056921, -74.38663500015153, -74.38692900918775 };

    for (expected, 2..) |energy, order| {
        try std.testing.expectApproxEqAbs(energy, try energyOfOrder(reference, @intCast(order)), TOLERANCE);
    }
}

// The spin contamination of the reference must disappear with increasing order.
test "MP60 Energy of the OH Doublet Converges to the Full CI Energy (STO-3G)" {
    const space = @FieldType(zinq.configuration_interaction.Options, "space"){ .excitations = .{ .levels = &.{ 1, 2, 3 } } };

    const energy = try energyOf(zinq.configuration_interaction.Options{ .hartree_fock = reference, .space = space });

    try std.testing.expectApproxEqAbs(energy, try energyOfOrder(reference, 60), TOLERANCE);
}

// The single electron of each atom has no partner to correlate with.
test "MP2 and MP3 Energies of Triplet H2 Stretched to 50 Angstrom Equal Two Hydrogen Atoms (6-31G)" {
    const h2 = [_]zinq.molecular_system.Atom{
        // zig fmt: off
        .{ .element = "H", .coordinates = .{ 0.00, 0.00,  0.00 } },
        .{ .element = "H", .coordinates = .{ 0.00, 0.00, 50.00 } },
        // zig fmt: on
    };

    const atom = changed(reference, .{ .system = .{ .atoms = h2[0..1] }, .basis = "builtin:6-31g" });

    const molecule = changed(reference, .{ .system = .{ .atoms = &h2 }, .basis = "builtin:6-31g", .multiplicity = 3 });

    for ([_]u32{ 2, 3 }) |order| {
        const separated = 2 * try energyOfOrder(atom, order);

        try std.testing.expectApproxEqAbs(separated, try energyOfOrder(molecule, order), TOLERANCE);
    }
}

// Fragments that do not interact have additive energies in every order.
test "MP2 and MP3 Energies of the OH Doublet and a Helium Atom 50 Angstrom Away Are Additive (6-31G)" {
    const helium = zinq.molecular_system.Atom{ .element = "He", .coordinates = .{ 0, 0, 50 } };

    const radical = changed(reference, .{ .basis = "builtin:6-31g" });

    const atom = changed(reference, .{ .basis = "builtin:6-31g", .system = .{ .atoms = &.{helium} }, .multiplicity = 1 });

    const both = changed(reference, .{ .basis = "builtin:6-31g", .system = .{ .atoms = &(hydroxyl ++ .{helium}) } });

    for ([_]u32{ 2, 3 }) |order| {
        const sum = try energyOfOrder(radical, order) + try energyOfOrder(atom, order);

        try std.testing.expectApproxEqAbs(sum, try energyOfOrder(both, order), TOLERANCE);
    }
}

// The rotated orbitals have no definite spin, by which the excitations are otherwise selected, so all of them must be generated.
test "MP2 to MP4 Energies of the OH Doublet Do Not Change When Its Spins Are Rotated (STO-3G)" {
    for ([_]u32{ 2, 3, 4 }) |order| {
        const opt = zinq.moller_plesset.Options{ .hartree_fock = reference, .order = order };

        var hf = try solve(reference);

        rotateSpins(&hf.C_mo);

        var res = try zinq.moller_plesset.solve(f64, std.testing.io, opt, hf, false, gpa);
        defer res.deinit(gpa);

        try std.testing.expectApproxEqAbs(try energyOfOrder(reference, order), res.energy[0], TOLERANCE);
    }
}
