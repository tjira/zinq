//! Tests of the finite-difference nuclear Hessian: agreement of its variants, the energy curvature, and translational invariance.

const std = @import("std");
const zinq = @import("zinq");

const gpa = std.testing.allocator;

const expectBondCurvature = @import("../support.zig").expectBondCurvature;
const expectSameHessians = @import("../support.zig").expectSameHessians;
const expectTranslationInvariance = @import("../support.zig").expectTranslationInvariance;
const solve = @import("../support.zig").solve;
const water = @import("../molecules.zig").distorted_water;

/// Largest accepted deviation in Eh/Bohr^2 of Hessians calculated by the same finite differences of equal gradients.
const TOLERANCE = 1e-9;

/// Largest accepted deviation in Eh/Bohr^2 caused by the error of the finite differences.
const DIFFERENCE_TOLERANCE = 2e-6;

/// Largest accepted sum in Eh/Bohr^2 of a Hessian row, in which the errors of the finite differences partly cancel.
const TRANSLATION_TOLERANCE = 2e-7;

/// Closed-shell calculation of the Hessian of water from analytic gradients.
const reference = zinq.hartree_fock.Options{
    .system = .{ .atoms = &water },
    .basis = "builtin:sto-3g",
    .hessian = .{ .seminumeric = .{ .threshold = 1e-12 } },
    .threshold = 1e-12,
};

// Compares second derivatives obtained as central differences of analytic gradients with those obtained as second differences of energies. Both approximate the same second derivatives of the same energy surface by different formulas, and the second way does not use the gradient code at all, so they must agree up to the finite-difference errors, which the tolerance covers.
test "Hessian of Water from Analytic Gradients Matches the Hessian from Energies (STO-3G)" {
    var opt = reference;

    opt.hessian = .{ .numeric = .{ .threshold = 1e-12 } };

    try expectSameHessians(reference, opt, DIFFERENCE_TOLERANCE);
}

// Compares the Hessians of the restricted and the generalized method for closed-shell water. Both methods have the same energy not only at one geometry but at all nearby ones, because the ground state stays closed-shell, so all derivatives of their energies must be equal as well.
test "Generalized Hessian of Closed-Shell Water Equals the Restricted Hessian (STO-3G)" {
    var opt = reference;

    opt.generalized = .{};

    try expectSameHessians(reference, opt, TOLERANCE);
}

// Compares the Hessians with recomputed and with stored integrals. The energy surface does not depend on how the integrals are processed, so its curvature must be the same. Differences of gradients amplify the noise of insufficiently converged orbitals, which makes the Hessian a sensitive test of the screening of integrals.
test "Integral-Direct Hessian of Water Equals the In-Core Hessian (STO-3G)" {
    var opt = reference;

    opt.integral_direct = .{};

    try expectSameHessians(reference, opt, TOLERANCE);
}

// Sums every row of the Hessian over the atoms for each Cartesian direction. The gradient does not change when all atoms move together, and this sum is the change of one gradient component under such a common translation, so it must be zero at any geometry without any reference value.
test "Rows of the Hessian of Water Sum to Zero over Atoms for a Rigid Translation (STO-3G)" {
    var res = try solve(reference);
    defer res.deinit(gpa);

    try std.testing.expectEqual(1, res.hess.len);

    try expectTranslationInvariance(res.hess, water.len, TRANSLATION_TOLERANCE);
}

// Compares the Hessian elements along the bond of H2 with the second derivative of the energy as a function of the bond length, obtained from five energies by a formula of fourth order. Moving one atom along the axis changes the bond length by the same amount, so the diagonal element equals the curvature of the energy curve, and moving the other atom changes it in the opposite direction, so the off-diagonal element is the negative of it.
test "Hessian of H2 Along the Bond Equals the Second Derivative of the Energy Curve (STO-3G)" {
    try expectBondCurvature(reference, DIFFERENCE_TOLERANCE);
}
