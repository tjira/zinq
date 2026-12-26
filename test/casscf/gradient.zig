//! Tests of the analytic CASSCF gradients of single and averaged states against finite differences and their behavior under rigid motion.

const zinq = @import("zinq");

const changed = @import("../support.zig").changed;
const expectNoNetForce = @import("../support.zig").expectNoNetForce;
const expectNumericGradients = @import("../support.zig").expectNumericGradients;
const expectOrderedGradients = @import("../support.zig").expectOrderedGradients;
const expectReferenceGradient = @import("../support.zig").expectReferenceGradient;
const expectRotatedGradients = @import("../support.zig").expectRotatedGradients;
const water = @import("../molecules.zig").distorted_water;
const withFitting = @import("../support.zig").withFitting;

/// Largest accepted deviation in Eh/Bohr of gradients and forces that are equal in exact arithmetic but limited by the orbital convergence.
const TOLERANCE = 1e-9;

/// Largest accepted deviation in Eh/Bohr from finite differences, limited by the steep energy surfaces of the excited states.
const DIFFERENCE_TOLERANCE = 5e-8;

/// Largest accepted deviation in Eh/Bohr with density fitting, whose energies carry more round-off into the finite differences.
const FITTING_TOLERANCE = 1e-6;

/// Tightly converged calculation of the analytic gradients of the two lowest singlets of water in averaged orbitals.
const reference = zinq.casscf.Options{
    .hartree_fock = .{ .system = .{ .atoms = &water }, .basis = "builtin:sto-3g", .threshold = 1e-12 },
    .active_electrons = 4,
    .active_orbitals = 4,
    .gradient = .{ .analytic = .{ .states = &.{ 0, 1 } } },
    .nstate = 2,
    .orbital_threshold = 1e-9,
    .spin_penalty = 2,
    .threshold = 1e-12,
};

/// Calculation of the gradient of the ground state alone in its own optimized orbitals.
const single = changed(reference, .{ .nstate = 1, .gradient = .{ .analytic = .{ .states = null } } });

// Only the average is stationary, so the gradient of each state needs the response of the orbitals and of the CI coefficients.
test "Analytic State-Averaged CASSCF Gradients of Two Singlets of Water Match Finite Differences (STO-3G)" {
    try expectNumericGradients(reference, DIFFERENCE_TOLERANCE);
}

// The second and the third state have the same symmetry but different weights, so their mixing changes the average and enters the response.
test "Analytic CASSCF Gradients of Three Singlets of Water with Unequal Weights Match Finite Differences (STO-3G)" {
    var opt = reference;

    opt.nstate, opt.weights, opt.gradient = .{ 3, &.{ 0.5, 0.3, 0.2 }, .{ .analytic = .{ .states = &.{ 0, 1, 2 } } } };

    try expectNumericGradients(opt, DIFFERENCE_TOLERANCE);
}

// The energy of a single state is stationary, so its gradient needs no response and follows a different path through the code.
test "Analytic State-Specific CASSCF(2,2) Gradients of a Singlet and a Triplet of Water Match Finite Differences (6-31G)" {
    for ([_]u32{ 1, 3 }) |multiplicity| {
        var opt = changed(single, .{ .hartree_fock = .{ .basis = "builtin:6-31g" }, .multiplicity = multiplicity });

        opt.active_electrons, opt.active_orbitals = .{ 2, 2 };

        try expectNumericGradients(opt, DIFFERENCE_TOLERANCE);
    }
}

// A minimal basis never needs the derivatives of integrals over d functions.
test "Analytic CASSCF(2,2) Gradient of Water with d Functions Matches Finite Differences (cc-pVDZ)" {
    var opt = changed(single, .{ .hartree_fock = .{ .basis = "builtin:cc-pvdz" } });

    opt.active_electrons, opt.active_orbitals = .{ 2, 2 };

    try expectNumericGradients(opt, DIFFERENCE_TOLERANCE);
}

// The gradient must be the exact derivative of the fitted energy, including the three-center integrals and the auxiliary metric.
test "Analytic Density-Fitted CASSCF Gradients of Two Singlets of Water Match Finite Differences (STO-3G)" {
    try expectNumericGradients(withFitting(reference), FITTING_TOLERANCE);
}

// Only the Hartree-Fock determinant exists, so both energies are equal at every geometry.
test "CASSCF Gradient of Water with Completely Filled Active Orbitals Equals the Hartree-Fock Gradient (6-31G)" {
    const opt = changed(single, .{ .active_orbitals = 2, .hartree_fock = .{ .basis = "builtin:6-31g" } });

    try expectReferenceGradient(opt, TOLERANCE);
}

// Exchanged states would give wrong forces without any other sign.
test "CASSCF Gradients of Water Are Returned in the Order of the Requested States (STO-3G)" {
    try expectOrderedGradients(reference, TOLERANCE);
}

// The energy does not change under a rigid motion, so this holds at any geometry without a reference value.
test "Net Force and Torque on Water Vanish in the State-Averaged CASSCF Gradients of Two Singlets (STO-3G)" {
    try expectNoNetForce(reference, TOLERANCE);
}

// The energy is a scalar, so its gradient turns together with the molecule.
test "Analytic CASSCF Gradients of Rotated Water Equal the Rotated Gradients of Water (STO-3G)" {
    try expectRotatedGradients(reference, water, TOLERANCE);
}
