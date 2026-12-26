//! Tests of the finite-difference nuclear Hessian: agreement of its variants, the energy curvature, and translational invariance.

const zinq = @import("zinq");

const changed = @import("../support.zig").changed;
const expectBondCurvature = @import("../support.zig").expectBondCurvature;
const expectSameHessians = @import("../support.zig").expectSameHessians;
const expectTranslationInvariance = @import("../support.zig").expectTranslationInvariance;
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

// The differences of energies do not use the gradient code.
test "Hessian of Water from Analytic Gradients Matches the Hessian from Energies (STO-3G)" {
    const opt = changed(reference, .{ .hessian = .{ .numeric = .{ .threshold = 1e-12 } } });

    try expectSameHessians(reference, opt, DIFFERENCE_TOLERANCE);
}

// Both energies are equal at all nearby geometries.
test "Generalized Hessian of Closed-Shell Water Equals the Restricted Hessian (STO-3G)" {
    try expectSameHessians(reference, changed(reference, .{ .generalized = .{} }), TOLERANCE);
}

// Differences of gradients amplify the noise of the screening of integrals.
test "Integral-Direct Hessian of Water Equals the In-Core Hessian (STO-3G)" {
    try expectSameHessians(reference, changed(reference, .{ .integral_direct = .{} }), TOLERANCE);
}

// A common translation of all atoms does not change the gradient.
test "Rows of the Hessian of Water Sum to Zero over Atoms for a Rigid Translation (STO-3G)" {
    try expectTranslationInvariance(reference, 1, TRANSLATION_TOLERANCE);
}

// Moving one atom along the axis changes the bond length by the same amount.
test "Hessian of H2 Along the Bond Equals the Second Derivative of the Energy Curve (STO-3G)" {
    try expectBondCurvature(reference, DIFFERENCE_TOLERANCE);
}
