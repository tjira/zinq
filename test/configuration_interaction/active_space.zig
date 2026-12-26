//! Tests of CI in a complete active space (CASCI): reference values, limiting spaces, and invariance to the choice of active orbitals.

const std = @import("std");
const zinq = @import("zinq");

const gpa = std.testing.allocator;

const changed = @import("../support.zig").changed;
const energyOf = @import("../support.zig").energyOf;
const expectClose = @import("../support.zig").expectClose;
const rotateOrbitals = @import("../support.zig").rotateOrbitals;
const solve = @import("../support.zig").solve;
const water = @import("../molecules.zig").minimum_water;
const withFitting = @import("../support.zig").withFitting;

/// Largest accepted deviation in Eh of energies that are equal in exact arithmetic.
const TOLERANCE = 1e-11;

/// Largest accepted error in Eh of the density-fitted energies.
const FITTING_TOLERANCE = 5e-5;

/// Tightly converged calculation of two states of water with four electrons in four active orbitals.
const reference = zinq.configuration_interaction.Options{
    .hartree_fock = .{ .system = .{ .atoms = &water }, .basis = "builtin:sto-3g", .threshold = 1e-12 },
    .nstate = 2,
    .space = .{ .cas = .{ .active_electrons = 4, .active_orbitals = 4 } },
};

// The separate program builds the Hamiltonian from spin-free generators and an effective core operator, which full CI never tests.
test "CASCI(4,4) Energies of Two Singlets and a Triplet of Water Match Independent Reference Values" {
    const basis = [_][]const u8{ "builtin:sto-3g", "builtin:6-31g", "builtin:cc-pvdz" };

    const expected = [_][3]f64{
        .{ -74.97464094007472, -74.52113915790996, -74.59671694148099 },
        .{ -75.98128485517780, -75.63977998247853, -75.66600869517721 },
        .{ -76.02386450540406, -75.68398251965982, -75.70709600070374 },
    };

    for (basis, expected) |name, energies| {
        const singlet = changed(reference, .{ .hartree_fock = .{ .basis = name }, .space = .{ .cas = .{ .spin_penalty = 2 } } });

        var res_singlet = try solve(singlet);
        defer res_singlet.deinit(gpa);

        try expectClose(energies[0..2], res_singlet.energy[0..2], TOLERANCE);

        const triplet = try energyOf(changed(singlet, .{ .space = .{ .cas = .{ .multiplicity = 3 } } }));

        try std.testing.expectApproxEqAbs(energies[2], triplet, TOLERANCE);
    }
}

// Both spaces contain every determinant with zero spin projection but are generated in different ways.
test "CASCI with All Electrons and Orbitals Active Equals Full CI for Water (STO-3G)" {
    var res_cas = try solve(withActiveSpace(10, 7));
    defer res_cas.deinit(gpa);

    var res_full = try solve(changed(reference, .{ .space = .{ .excitations = .{ .levels = &.{ 1, 2, 3, 4 } } } }));
    defer res_full.deinit(gpa);

    try std.testing.expectEqual(441, res_cas.dets.items.len);

    try expectClose(res_full.energy[0..2], res_cas.energy[0..2], TOLERANCE);
}

// Only the Hartree-Fock determinant exists for every division of the electrons into the core and the active space.
test "CASCI with Completely Filled Active Orbitals Equals the Hartree-Fock Energy of Water (6-31G)" {
    for ([_]u32{ 1, 3, 5 }) |orbitals| {
        const opt = changed(withActiveSpace(2 * orbitals, orbitals), .{ .hartree_fock = .{ .basis = "builtin:6-31g" }, .nstate = 1 });

        var res = try solve(opt);
        defer res.deinit(gpa);

        try std.testing.expectEqual(1, res.dets.items.len);

        try std.testing.expectApproxEqAbs(res.hartree_fock.energy[0], res.energy[0], TOLERANCE);
    }
}

// Every space contains the previous one, so the variational principle holds for both states.
test "CASCI Energies of Water Do Not Rise When the Active Space Grows and Stay Between Hartree-Fock and Full CI (STO-3G)" {
    var previous = [_]f64{ std.math.inf(f64), std.math.inf(f64) };

    for ([_][2]u32{ .{ 2, 2 }, .{ 4, 3 }, .{ 4, 4 }, .{ 6, 5 }, .{ 8, 6 }, .{ 10, 7 } }) |space| {
        var res = try solve(withActiveSpace(space[0], space[1]));
        defer res.deinit(gpa);

        for (&previous, res.energy[0..2]) |*p, energy| {
            try std.testing.expect(energy < p.* + TOLERANCE);

            p.* = energy;
        }

        try std.testing.expect(res.energy[0] < res.hartree_fock.energy[0] + TOLERANCE);
    }
}

// A rotation within a space expresses it in other determinants, while one between the core and the active space changes it.
test "CASCI Energies of Water Are Invariant to Rotations Within the Core and the Active Space Only (STO-3G)" {
    var res = try solve(reference);
    defer res.deinit(gpa);

    for ([_][2]usize{ .{ 0, 2 }, .{ 3, 4 }, .{ 4, 5 }, .{ 2, 3 } }, [_]bool{ true, true, true, false }) |pair, invariant| {
        var hf = try solve(reference.hartree_fock);

        rotateOrbitals(&hf.C_mo, pair, 0.4);

        var rotated = try zinq.configuration_interaction.solve(f64, std.testing.io, reference, hf, null, false, gpa);
        defer rotated.deinit(gpa);

        for (res.energy[0..2], rotated.energy[0..2]) |e, a| {
            if (invariant) try std.testing.expectApproxEqAbs(e, a, TOLERANCE);

            if (!invariant) try std.testing.expect(@abs(e - a) > 1e-4);
        }
    }
}

// The fitted integrals enter the core operator and the repulsion of the active electrons.
test "Density-Fitted CASCI(4,4) Energies of Water Are Close to the Exact Energies (cc-pVDZ)" {
    const exact = changed(reference, .{ .hartree_fock = .{ .basis = "builtin:cc-pvdz" } });

    var res_exact = try solve(exact);
    defer res_exact.deinit(gpa);

    var res_fitted = try solve(withFitting(exact));
    defer res_fitted.deinit(gpa);

    try std.testing.expect(res_fitted.hartree_fock.ints.B != null);

    try expectClose(res_exact.energy[0..2], res_fitted.energy[0..2], FITTING_TOLERANCE);
}

/// Returns the reference input with another number of active electrons and orbitals.
fn withActiveSpace(electrons: u32, orbitals: u32) zinq.configuration_interaction.Options {
    return changed(reference, .{ .space = .{ .cas = .{ .active_electrons = electrons, .active_orbitals = orbitals } } });
}
