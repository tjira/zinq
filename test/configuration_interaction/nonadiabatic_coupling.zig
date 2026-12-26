//! Tests of the nonadiabatic coupling vectors between CI states: a reference value, an exact model, and symmetry.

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

/// Tightly converged calculation of the coupling between the two lowest singlets of water in an active space.
const reference = zinq.configuration_interaction.Options{
    .hartree_fock = .{ .system = .{ .atoms = &water }, .basis = "builtin:sto-3g", .threshold = 1e-12 },
    .nacv = .{ .numeric = .{ .step = 2e-5, .threshold = 1e-12 } },
    .nstate = 2,
    .space = .{ .cas = .{ .active_electrons = 4, .active_orbitals = 4, .spin_penalty = 2 } },
};

/// Calculation of three singlets of the hydrogen molecule in its complete active space.
const hydrogen = changed(reference, .{ .nstate = 3, .space = .{ .cas = .{ .active_electrons = 2, .active_orbitals = 2 } } });

// The separate program uses the changes of the CI coefficients and of the orbitals instead of overlaps at displaced geometries.
test "Length of the CASCI(4,4) Coupling Vector of Water Matches an Independent Reference Value (STO-3G)" {
    var res = try solve(reference);
    defer res.deinit(gpa);

    var square: f64 = 0;

    for (res.nacv[0].data) |d| square += d * d;

    try std.testing.expectApproxEqAbs(0.4762588649, @sqrt(square), TOLERANCE);
}

// By symmetry both states mix only the two closed-shell determinants, so their coupling is the derivative of a single angle.
test "Full CI Coupling of Two Singlets of H2 Equals the Derivative of Their Mixing Angle (STO-3G)" {
    try expectMixingCoupling(hydrogen, TOLERANCE);
}

// The states are orthogonal at every geometry, so the derivative of their overlap vanishes.
test "CISD Coupling of Water Changes Its Sign When the States Are Exchanged (STO-3G)" {
    const opt = changed(reference, .{ .space = .{ .excitations = .{ .levels = &.{ 1, 2 }, .spin_penalty = 2 } } });

    try expectAntisymmetricCoupling(opt, TOLERANCE);
}

// The coupling is a vector on every atom, whose common sign is arbitrary in each calculation.
test "CASCI Coupling Vector of Rotated Water Equals the Rotated Vector up to a Common Sign (STO-3G)" {
    try expectRotatedCoupling(reference, water, TOLERANCE);
}

// The nuclear derivative does not act on the spin, so states of different spin never couple.
test "Coupling Between a Singlet and a Triplet of H2 Is Rejected (STO-3G)" {
    const change = .{
        .hartree_fock = .{ .system = .{ .atoms = &hydrogenAt(2) } },
        .space = .{ .cas = .{ .spin_penalty = null } },
    };

    const opt = changed(hydrogen, change);

    try expectFailure(opt, "NONADIABATIC COUPLING REQUIRES MATCHING SPIN (<S^2> = 0.00 VS 2.00) ACROSS STATE PAIRS");
}
