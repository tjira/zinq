//! Tests of the Møller-Plesset series above second order: reference values, an exactly solvable model, and the full CI limit.

const std = @import("std");
const zinq = @import("zinq");

const gpa = std.testing.allocator;

/// Largest accepted deviation in Eh of energies that are equal in exact arithmetic.
const TOLERANCE = 1e-11;

/// Largest accepted error in Eh of the density-fitted energies.
const FITTING_TOLERANCE = 1e-4;

/// Highest order of the series compared with the exactly solvable model.
const MODEL_ORDER = 9;

/// Hydrogen molecule in angstrom.
const h2 = [_]zinq.molecular_system.Atom{
    // zig fmt: off
    .{ .element = "H", .coordinates = .{ 0.00, 0.00, 0.00 } },
    .{ .element = "H", .coordinates = .{ 0.00, 0.00, 0.74 } },
    // zig fmt: on
};

/// Water at the HF/STO-3G minimum in angstrom.
const water = [_]zinq.molecular_system.Atom{
    // zig fmt: off
    .{ .element = "O", .coordinates = .{ -0.04258450997111, -0.01476388998998, -0.01697828998848 } },
    .{ .element = "H", .coordinates = .{  0.65343267955670, -0.51640034964967,  0.47581993967720 } },
    .{ .element = "H", .coordinates = .{  0.38535181973857,  0.87626423940553, -0.06024164995913 } },
    // zig fmt: on
};

/// Tightly converged closed-shell reference of water from which the tested inputs are derived.
const reference = zinq.hartree_fock.Options{ .system = .{ .atoms = &water }, .basis = "builtin:sto-3g", .threshold = 1e-12 };

// Compares the total energies of water up to the sixth order with numbers stored from Zinq, which a separate program with its own integral code reproduced by perturbation theory with a Hamiltonian matrix built from creation and annihilation operators, and at third order also by the spin-orbital formula. Even and odd orders of the 2n+1 rule and wavefunctions up to third order are all covered.
test "Restricted MP3 to MP6 Energies of Water Match Stored Reference Values (STO-3G)" {
    const expected = [_]f64{ -75.01545551195017, -75.01870398906357, -75.01978763539283, -75.02017545884165 };

    for (expected, 3..) |energy, order| {
        try std.testing.expectApproxEqAbs(energy, try energyOf(reference, @intCast(order)), TOLERANCE);
    }
}

// Compares the corrections returned for every order with the total energies. The second-order correction of a calculation of fifth order comes from the general recursion over determinants, while MP2 alone uses the closed formula over electron pairs, so their agreement connects the two implementations. The total energy must be the energy of the reference plus all corrections.
test "MP5 Corrections of Water Start with the MP2 Correlation Energy and Sum to the Total Energy (STO-3G)" {
    const opt = zinq.moller_plesset.Options{ .hartree_fock = reference, .order = 5 };

    var res = try zinq.electronic_structure.run(f64, std.testing.io, opt, false, gpa);
    defer res.deinit(gpa);

    try std.testing.expectEqual(4, res.corrections.len);

    var total = res.hartree_fock.energy[0];

    for (res.corrections, 2..) |correction, order| {
        total += correction;

        try std.testing.expectApproxEqAbs(try energyOf(reference, @intCast(order)), total, TOLERANCE);
    }

    try std.testing.expectApproxEqAbs(res.energy[0], total, TOLERANCE);
}

// Compares the series of H2 in a minimal basis with perturbation theory in two dimensions. By symmetry the ground state mixes only with the doubly excited determinant, so the Hamiltonian is a 2 x 2 matrix, whose elements follow from the reference energy and from the sum and the product of its two eigenvalues, taken from a CI calculation. With the gap of the orbital energies this gives every order in a closed recursion that shares no code with the tested one.
test "MP2 to MP9 Energies of H2 Equal the Exact Series of a Two-State Model (STO-3G)" {
    var opt = reference;

    opt.system = .{ .atoms = &h2 };

    const ci = zinq.configuration_interaction.Options{
        .hartree_fock = opt,
        .nstate = 2,
        .space = .{ .excitations = .{ .levels = &.{2} } },
    };

    var res = try zinq.electronic_structure.run(f64, std.testing.io, ci, false, gpa);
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
        try std.testing.expectApproxEqAbs(total, try energyOf(opt, @intCast(m)), TOLERANCE);

        if (m == MODEL_ORDER) break;

        c[m] = shift * c[m - 1];

        for (2..m) |j| c[m] -= E[j] * c[m - j];

        c[m] /= gap;

        E[m + 1] = coupling_squared * c[m];

        total += E[m + 1];
    }
}

// Compares a very high order of the series with the full CI energy. The perturbation series is the expansion of the exact energy in the given basis, and it converges for water near its equilibrium, where the reference dominates the wavefunction, so its sum must be the lowest eigenvalue of the Hamiltonian in the space of all determinants. The corrections fall below the tolerance only after about 20 orders, so an error in any order up to there would remain visible.
test "MP40 Energy of Water Converges to the Full CI Energy (STO-3G)" {
    const levels = [_]u32{ 1, 2, 3, 4 };

    const ci = zinq.configuration_interaction.Options{ .hartree_fock = reference, .space = .{ .excitations = .{ .levels = &levels } } };

    var res = try zinq.electronic_structure.run(f64, std.testing.io, ci, false, gpa);
    defer res.deinit(gpa);

    try std.testing.expectApproxEqAbs(res.energy[0], try energyOf(reference, 40), TOLERANCE);
}

// Solves closed-shell water with spin orbitals and with doubly occupied spatial orbitals. Both describe the same determinants of the same spin orbitals, so the energies must be equal in every order.
test "Generalized MP3 and MP4 Energies of Closed-Shell Water Equal the Restricted Energies (STO-3G)" {
    var opt = reference;

    opt.generalized = .{};

    for ([_]u32{ 3, 4 }) |order| {
        try std.testing.expectApproxEqAbs(try energyOf(reference, order), try energyOf(opt, order), TOLERANCE);
    }
}

// Compares two distant helium atoms with one atom for several orders. The energy of two systems that do not interact must be the sum of their energies, which holds for perturbation theory in every order separately. From the fourth order on it requires that the simultaneous excitations of both atoms cancel the products of lower orders, so the test checks the quadruple excitations and the renormalization terms.
test "MP2 to MP5 Energies of Two Helium Atoms 50 Angstrom Apart Equal Twice the Energy of One Atom (6-31G)" {
    const helium = [_]zinq.molecular_system.Atom{
        // zig fmt: off
        .{ .element = "He", .coordinates = .{ 0.00, 0.00,  0.00 } },
        .{ .element = "He", .coordinates = .{ 0.00, 0.00, 50.00 } },
        // zig fmt: on
    };

    var single, var pair = .{ reference, reference };

    single.system, pair.system = .{ .{ .atoms = helium[0..1] }, .{ .atoms = &helium } };

    single.basis, pair.basis = .{ "builtin:6-31g", "builtin:6-31g" };

    for ([_]u32{ 2, 3, 4, 5 }) |order| {
        try std.testing.expectApproxEqAbs(2 * try energyOf(single, order), try energyOf(pair, order), TOLERANCE);
    }
}

// Compares the third-order energy with integrals expanded in an auxiliary basis with the energy with exact ones. Above second order all types of integrals are fitted, not only those that excite electrons, and the error must remain as small as that of the reference.
test "Density-Fitted MP3 Energy of Water Is Close to the Exact Energy for RHF and GHF (STO-3G)" {
    const exact = try energyOf(reference, 3);

    for ([_]bool{ false, true }) |generalized| {
        var opt = reference;

        opt.aux_basis, opt.generalized = .{ "builtin:def2-universal-jkfit", if (generalized) .{} else null };

        try std.testing.expectApproxEqAbs(exact, try energyOf(opt, 3), FITTING_TOLERANCE);
    }
}

// Requests the third order for a hydrogen atom and for a helium atom in a minimal basis. The space of excited determinants is limited by the numbers of electrons and of empty orbitals and contains no coupled determinant here, so the energy must stay that of the reference.
test "MP3 Correlation Energy Vanishes for One Electron and Without Empty Orbitals" {
    var hydrogen, var helium = .{ reference, reference };

    hydrogen.system = .{ .atoms = h2[0..1] };

    hydrogen.basis, hydrogen.generalized, hydrogen.multiplicity = .{ "builtin:cc-pvdz", .{}, 2 };

    helium.system = .{ .atoms = &.{.{ .element = "He", .coordinates = .{ 0, 0, 0 } }} };

    for ([_]zinq.hartree_fock.Options{ hydrogen, helium }) |opt| {
        var res = try zinq.electronic_structure.run(f64, std.testing.io, opt, false, gpa);
        defer res.deinit(gpa);

        try std.testing.expectApproxEqAbs(res.energy[0], try energyOf(opt, 3), TOLERANCE);
    }
}

/// Returns the total Møller-Plesset energy of the order in Eh on the Hartree-Fock reference, with the same auxiliary basis for both.
fn energyOf(hf: zinq.hartree_fock.Options, order: u32) !f64 {
    const opt = zinq.moller_plesset.Options{ .hartree_fock = hf, .aux_basis = hf.aux_basis, .order = order };

    var res = try zinq.electronic_structure.run(f64, std.testing.io, opt, false, gpa);
    defer res.deinit(gpa);

    return res.energy[0];
}
