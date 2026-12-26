//! Tests of the Møller-Plesset series above second order: reference values, an exactly solvable model, and the full CI limit.

const std = @import("std");
const zinq = @import("zinq");

const gpa = std.testing.allocator;

const changed = @import("../support.zig").changed;
const energyOf = @import("../support.zig").energyOf;
const energyOfOrder = @import("../support.zig").energyOfOrder;
const h2 = @import("../molecules.zig").h2;
const helium_pair = @import("../molecules.zig").helium_pair;
const references = @import("../support.zig").references;
const solve = @import("../support.zig").solve;
const water = @import("../molecules.zig").minimum_water;
const withFitting = @import("../support.zig").withFitting;

/// Largest accepted deviation in Eh of energies that are equal in exact arithmetic.
const TOLERANCE = 1e-11;

/// Largest accepted error in Eh of the density-fitted energies.
const FITTING_TOLERANCE = 1e-4;

/// Highest order of the series compared with the exactly solvable model.
const MODEL_ORDER = 9;

/// Tightly converged closed-shell reference of water from which the tested inputs are derived.
const reference = zinq.hartree_fock.Options{
    .system = .{ .atoms = &water },
    .basis = "builtin:sto-3g",
    .threshold = 1e-12,
};

// The numbers are stored from Zinq and were reproduced by a separate program that uses creation and annihilation operators.
test "Restricted MP3 to MP6 Energies of Water Match Stored Reference Values (STO-3G)" {
    const expected = [_]f64{ -75.01545551195017, -75.01870398906357, -75.01978763539283, -75.02017545884165 };

    for (expected, 3..) |energy, order| {
        try std.testing.expectApproxEqAbs(energy, try energyOfOrder(reference, @intCast(order)), TOLERANCE);
    }
}

// The second order comes from the general recursion here, while MP2 alone uses the closed formula over electron pairs.
test "MP5 Corrections of Water Start with the MP2 Correlation Energy and Sum to the Total Energy (STO-3G)" {
    const opt = zinq.moller_plesset.Options{ .hartree_fock = reference, .order = 5 };

    var res = try solve(opt);
    defer res.deinit(gpa);

    try std.testing.expectEqual(4, res.corrections.len);

    var total = res.hartree_fock.energy[0];

    for (res.corrections, 2..) |correction, order| {
        total += correction;

        try std.testing.expectApproxEqAbs(try energyOfOrder(reference, @intCast(order)), total, TOLERANCE);
    }

    try std.testing.expectApproxEqAbs(res.energy[0], total, TOLERANCE);
}

// By symmetry the ground state mixes only with the doubly excited determinant, for which a closed recursion gives every order.
test "MP2 to MP9 Energies of H2 Equal the Exact Series of a Two-State Model (STO-3G)" {
    const opt = changed(reference, .{ .system = .{ .atoms = &h2 } });

    const ci = zinq.configuration_interaction.Options{
        .hartree_fock = opt,
        .nstate = 2,
        .space = .{ .excitations = .{ .levels = &.{2} } },
    };

    var res = try solve(ci);
    defer res.deinit(gpa);

    const e_hf, const e_mo = .{ res.hartree_fock.energy[0], res.hartree_fock.e_mo };

    const excited = res.energy[0] + res.energy[1] - e_hf;

    const gap = 2 * (e_mo.at(0) - e_mo.at(1));

    const coupling_squared = e_hf * excited - res.energy[0] * res.energy[1];

    const shift = excited - e_hf + gap;

    var E: [MODEL_ORDER + 1]f64, var c: [MODEL_ORDER + 1]f64 = .{ @splat(0), @splat(0) };

    E[2], c[1] = .{ coupling_squared / gap, 1 / gap };

    var total = e_hf + E[2];

    for (2..MODEL_ORDER + 1) |m| {
        try std.testing.expectApproxEqAbs(total, try energyOfOrder(opt, @intCast(m)), TOLERANCE);

        if (m == MODEL_ORDER) break;

        c[m] = shift * c[m - 1];

        for (2..m) |j| c[m] -= E[j] * c[m - j];

        c[m] /= gap;

        E[m + 1] = coupling_squared * c[m];

        total += E[m + 1];
    }
}

// The series converges for water, and its corrections fall below the tolerance only after about 20 orders.
test "MP40 Energy of Water Converges to the Full CI Energy (STO-3G)" {
    const space = @FieldType(zinq.configuration_interaction.Options, "space"){ .excitations = .{ .levels = &.{ 1, 2, 3, 4 } } };

    const energy = try energyOf(zinq.configuration_interaction.Options{ .hartree_fock = reference, .space = space });

    try std.testing.expectApproxEqAbs(energy, try energyOfOrder(reference, 40), TOLERANCE);
}

// Both references describe the same determinants of the same spin orbitals.
test "Generalized MP3 and MP4 Energies of Closed-Shell Water Equal the Restricted Energies (STO-3G)" {
    const opt = changed(reference, .{ .generalized = .{} });

    for ([_]u32{ 3, 4 }) |order| {
        try std.testing.expectApproxEqAbs(try energyOfOrder(reference, order), try energyOfOrder(opt, order), TOLERANCE);
    }
}

// From the fourth order on the simultaneous excitations of both atoms must cancel the products of lower orders.
test "MP2 to MP5 Energies of Two Helium Atoms 50 Angstrom Apart Equal Twice the Energy of One Atom (6-31G)" {
    const pair = changed(reference, .{ .system = .{ .atoms = &helium_pair }, .basis = "builtin:6-31g" });

    const single = changed(pair, .{ .system = .{ .atoms = helium_pair[0..1] } });

    for ([_]u32{ 2, 3, 4, 5 }) |order| {
        try std.testing.expectApproxEqAbs(2 * try energyOfOrder(single, order), try energyOfOrder(pair, order), TOLERANCE);
    }
}

// Above second order all types of integrals are fitted.
test "Density-Fitted MP3 Energy of Water Is Close to the Exact Energy for RHF and GHF (STO-3G)" {
    const exact = try energyOfOrder(reference, 3);

    for (references) |generalized| {
        const opt = withFitting(changed(reference, .{ .generalized = generalized }));

        try std.testing.expectApproxEqAbs(exact, try energyOfOrder(opt, 3), FITTING_TOLERANCE);
    }
}

// The space of excited determinants contains no coupled determinant.
test "MP3 Correlation Energy Vanishes for One Electron and Without Empty Orbitals" {
    const helium = changed(reference, .{ .system = .{ .atoms = helium_pair[0..1] } });

    var hydrogen = changed(reference, .{ .system = .{ .atoms = h2[0..1] } });

    hydrogen.basis, hydrogen.generalized, hydrogen.multiplicity = .{ "builtin:cc-pvdz", .{}, 2 };

    for ([_]zinq.hartree_fock.Options{ hydrogen, helium }) |opt| {
        try std.testing.expectApproxEqAbs(try energyOf(opt), try energyOfOrder(opt, 3), TOLERANCE);
    }
}
