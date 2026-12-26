//! Tests of the finite-difference CI Hessians of several states: their variants, the energy curvature, and the vibration of H2.

const zinq = @import("zinq");

const changed = @import("../support.zig").changed;
const expectBondCurvature = @import("../support.zig").expectBondCurvature;
const expectLoweredWavenumber = @import("../support.zig").expectLoweredWavenumber;
const expectSameHessians = @import("../support.zig").expectSameHessians;
const expectTranslationInvariance = @import("../support.zig").expectTranslationInvariance;
const water = @import("../molecules.zig").distorted_water;

/// Largest accepted deviation in Eh of energies that are equal in exact arithmetic.
const TOLERANCE = 1e-12;

/// Largest accepted deviation in Eh/Bohr^2 of the differences of gradients from exact symmetry and from the curvature of the energy.
const DIFFERENCE_TOLERANCE = 1e-6;

/// Largest accepted deviation in Eh/Bohr^2 of the differences of energies, which are divided by the square of the step and less accurate.
const ENERGY_DIFFERENCE_TOLERANCE = 3e-5;

/// Calculation of the CISD Hessians of the two lowest singlets of water from analytic gradients.
const reference = zinq.configuration_interaction.Options{
    .hartree_fock = .{
        .system = .{ .atoms = &water },
        .basis = "builtin:sto-3g",
        .response = .{ .threshold = 1e-12 },
        .threshold = 1e-12,
    },
    .hessian = .{ .seminumeric = .{ .states = &.{ 0, 1 }, .step = 1e-4, .threshold = 1e-12 } },
    .nstate = 2,
    .space = .{ .excitations = .{ .levels = &.{ 1, 2 }, .spin_penalty = 2 } },
};

/// Calculation of the full CI Hessian of the ground state of the hydrogen molecule.
const hydrogen = changed(reference, .{ .hessian = .{ .seminumeric = .{ .states = null } }, .nstate = 1 });

// The differences of energies do not use the gradient code.
test "CISD Hessians of Two Singlets of Water from Analytic Gradients Match the Hessians from Energies (STO-3G)" {
    const opt = changed(reference, .{ .hessian = .{ .numeric = .{ .states = &.{ 0, 1 }, .step = 5e-4, .threshold = 1e-12 } } });

    try expectSameHessians(reference, opt, ENERGY_DIFFERENCE_TOLERANCE);
}

// A common translation of all atoms does not change the gradient.
test "Rows of the CISD Hessians of Two Singlets of Water Sum to Zero over Atoms for a Rigid Translation (STO-3G)" {
    try expectTranslationInvariance(reference, 2, DIFFERENCE_TOLERANCE);
}

// Moving one atom along the axis changes the bond length by the same amount, which also confirms the units.
test "Full CI Hessian of H2 Along the Bond Equals the Second Derivative of the Energy Curve (STO-3G)" {
    try expectBondCurvature(hydrogen, DIFFERENCE_TOLERANCE);
}

// Correlation lets the bond dissociate into neutral atoms, which softens it.
test "Full CI Wavenumber of H2 Is Lower Than the Hartree-Fock One (STO-3G)" {
    try expectLoweredWavenumber(hydrogen, TOLERANCE);
}
