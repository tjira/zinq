//! Tests of the nonadiabatic coupling vectors between CASSCF states: the full CI limit, an exact model, symmetry, and rejected spins.

const std = @import("std");
const zinq = @import("zinq");

const gpa = std.testing.allocator;

const changed = @import("../support.zig").changed;
const expectAntisymmetricCoupling = @import("../support.zig").expectAntisymmetricCoupling;
const expectFailure = @import("../support.zig").expectFailure;
const expectMixingCoupling = @import("../support.zig").expectMixingCoupling;
const expectRotatedCoupling = @import("../support.zig").expectRotatedCoupling;
const hydrogenAt = @import("../molecules.zig").hydrogen;
const solve = @import("../support.zig").solve;
const water = @import("../molecules.zig").distorted_water;

/// Largest accepted deviation in 1/Bohr of couplings that differ only by the errors of the finite differences.
const TOLERANCE = 5e-8;

/// Tightly converged calculation of the coupling between the two lowest singlets of water in averaged orbitals.
const reference = zinq.casscf.Options{
    .hartree_fock = .{ .system = .{ .atoms = &water }, .basis = "builtin:sto-3g", .threshold = 1e-12 },
    .active_electrons = 4,
    .active_orbitals = 4,
    .nacv = .{ .numeric = .{ .step = 2e-5, .threshold = 1e-12 } },
    .nstate = 2,
    .orbital_threshold = 1e-9,
    .spin_penalty = 2,
    .threshold = 1e-12,
};

/// Calculation of three averaged singlets of the hydrogen molecule.
const hydrogen = changed(reference, .{ .active_electrons = 2, .active_orbitals = 2, .nstate = 3 });

/// Hydrogen molecule with a stretched bond of 2 Bohr.
const h2 = hydrogenAt(2);

// Both wavefunctions are the full CI ones. The signs of the states are arbitrary, so only absolute values are compared.
test "CASSCF Coupling of H2 with All Orbitals Active Equals the Full CI Coupling (STO-3G)" {
    var opt = changed(hydrogen, .{ .hartree_fock = .{ .system = .{ .atoms = &h2 } } });

    opt.nacv.?.numeric.pairs = &.{.{ 0, 2 }};

    var res = try solve(opt);
    defer res.deinit(gpa);

    const full_ci = zinq.configuration_interaction.Options{
        .hartree_fock = opt.hartree_fock,
        .nacv = opt.nacv,
        .nstate = 3,
        .space = .{ .cas = .{ .active_electrons = 2, .active_orbitals = 2, .spin_penalty = 2 } },
    };

    var res_ci = try solve(full_ci);
    defer res_ci.deinit(gpa);

    try std.testing.expect(res_ci.nacv[0].maxAbs() > 0.05);

    for (res_ci.nacv[0].data, res.nacv[0].data) |e, a| try std.testing.expectApproxEqAbs(@abs(e), @abs(a), TOLERANCE);
}

// By symmetry both states mix only the two closed-shell determinants, so their coupling is the derivative of a single angle.
test "CASSCF(2,2) Coupling of Two Singlets of H2 Equals the Derivative of Their Mixing Angle (6-31G)" {
    try expectMixingCoupling(changed(hydrogen, .{ .hartree_fock = .{ .basis = "builtin:6-31g" } }), TOLERANCE);
}

// The states are orthogonal at every geometry, so the derivative of their overlap vanishes.
test "CASSCF Coupling of Water Changes Its Sign When the States Are Exchanged (STO-3G)" {
    try expectAntisymmetricCoupling(reference, TOLERANCE);
}

// The coupling is a vector on every atom, whose common sign is arbitrary in each calculation.
test "CASSCF Coupling Vector of Rotated Water Equals the Rotated Vector up to a Common Sign (STO-3G)" {
    try expectRotatedCoupling(reference, water, TOLERANCE);
}

// The nuclear derivative does not act on the spin, so states of different spin never couple.
test "Coupling Between a Singlet and a Triplet CASSCF State of H2 Is Rejected (STO-3G)" {
    const opt = changed(hydrogen, .{ .hartree_fock = .{ .system = .{ .atoms = &h2 } }, .spin_penalty = null });

    try expectFailure(opt, "NONADIABATIC COUPLING REQUIRES MATCHING SPIN (<S^2> = 0.00 VS 2.00) ACROSS STATE PAIRS");
}
