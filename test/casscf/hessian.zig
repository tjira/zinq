//! Tests of the finite-difference CASSCF Hessians of several states: their variants, the energy curvature, and the vibration of H2.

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

/// Calculation of the Hessians of the two lowest singlets of water in averaged orbitals from analytic gradients.
const reference = zinq.casscf.Options{
    .hartree_fock = .{ .system = .{ .atoms = &water }, .basis = "builtin:sto-3g", .threshold = 1e-12 },
    .active_electrons = 2,
    .active_orbitals = 2,
    .hessian = .{ .seminumeric = .{ .states = &.{ 0, 1 }, .step = 1e-4, .threshold = 1e-12 } },
    .nstate = 2,
    .orbital_threshold = 1e-9,
    .spin_penalty = 2,
    .threshold = 1e-12,
};

/// Options of the hydrogen molecule that differ from the reference calculation.
const hydrogen_options = .{
    .nstate = 1,
    .hartree_fock = .{ .basis = "builtin:6-31g" },
    .hessian = .{ .seminumeric = .{ .states = null } },
};

/// Calculation of the CASSCF(2,2) Hessian of the ground state of the hydrogen molecule.
const hydrogen = changed(reference, hydrogen_options);

// The differences of energies do not use the gradient code.
test "State-Averaged CASSCF Hessians of Two Singlets of Water from Analytic Gradients Match the Hessians from Energies (STO-3G)" {
    const opt = changed(reference, .{ .hessian = .{ .numeric = .{ .states = &.{ 0, 1 }, .step = 5e-4, .threshold = 1e-12 } } });

    try expectSameHessians(reference, opt, ENERGY_DIFFERENCE_TOLERANCE);
}

// A common translation of all atoms does not change the gradient.
test "Rows of the State-Averaged CASSCF Hessians of Two Singlets of Water Sum to Zero over Atoms for a Rigid Translation (STO-3G)" {
    try expectTranslationInvariance(reference, 2, DIFFERENCE_TOLERANCE);
}

// Moving one atom along the axis changes the bond length by the same amount, which also confirms the units.
test "CASSCF(2,2) Hessian of H2 Along the Bond Equals the Second Derivative of the Energy Curve (6-31G)" {
    try expectBondCurvature(hydrogen, DIFFERENCE_TOLERANCE);
}

// The second active orbital lets the bond dissociate into neutral atoms, which softens it.
test "CASSCF(2,2) Wavenumber of H2 Is Lower Than the Hartree-Fock One (6-31G)" {
    try expectLoweredWavenumber(hydrogen, TOLERANCE);
}
