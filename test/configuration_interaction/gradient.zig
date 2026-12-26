//! Tests of the analytic CI gradients of several states against finite differences of the energies and their behavior under rigid motion.

const zinq = @import("zinq");

const changed = @import("../support.zig").changed;
const expectNoNetForce = @import("../support.zig").expectNoNetForce;
const expectNumericGradients = @import("../support.zig").expectNumericGradients;
const expectOrderedGradients = @import("../support.zig").expectOrderedGradients;
const expectReferenceGradient = @import("../support.zig").expectReferenceGradient;
const expectRotatedGradients = @import("../support.zig").expectRotatedGradients;
const expectSameGradients = @import("../support.zig").expectSameGradients;
const water = @import("../molecules.zig").distorted_water;
const withFitting = @import("../support.zig").withFitting;

/// Largest accepted deviation in Eh/Bohr of gradients and forces that are equal in exact arithmetic.
const TOLERANCE = 1e-11;

/// Largest accepted deviation in Eh/Bohr from finite differences, limited by the steep energy surfaces of the excited states.
const DIFFERENCE_TOLERANCE = 2e-8;

/// Largest accepted deviation in Eh/Bohr with density fitting, whose energies carry more round-off into the finite differences.
const FITTING_TOLERANCE = 1e-6;

/// Tightly converged calculation of the analytic CISD gradients of the two lowest singlets of water.
const reference = zinq.configuration_interaction.Options{
    .hartree_fock = .{
        .system = .{ .atoms = &water },
        .basis = "builtin:sto-3g",
        .response = .{ .threshold = 1e-12 },
        .threshold = 1e-12,
    },
    .gradient = .{ .analytic = .{ .states = &.{ 0, 1 } } },
    .nstate = 2,
    .space = .{ .excitations = .{ .levels = &.{ 1, 2 }, .spin_penalty = 2 } },
};

/// Calculation of the same gradients with four electrons in four active orbitals.
const active = changed(reference, .{ .space = .{ .cas = .{ .active_electrons = 4, .active_orbitals = 4, .spin_penalty = 2 } } });

// The CI energy is not stationary with respect to the orbitals, so its gradient contains their response.
test "Analytic CISD Gradients of Two Singlets of Water Match Finite Differences (STO-3G)" {
    try expectNumericGradients(reference, DIFFERENCE_TOLERANCE);
}

// The response must also describe rotations between the core and the active orbitals, and cc-pVDZ adds d functions.
test "Analytic CASCI(4,4) Gradients of Two Singlets of Water Match Finite Differences in STO-3G and cc-pVDZ" {
    for ([_][]const u8{ "builtin:sto-3g", "builtin:cc-pvdz" }) |basis| {
        try expectNumericGradients(changed(active, .{ .hartree_fock = .{ .basis = basis } }), DIFFERENCE_TOLERANCE);
    }
}

// The orbitals of both spins differ, so errors in one of them cannot stay hidden.
test "Analytic CISD Gradients of Both Spin Components of the Water Cation Doublet Match Finite Differences (STO-3G)" {
    var opt = reference;

    opt.hartree_fock.charge, opt.hartree_fock.multiplicity, opt.hartree_fock.generalized = .{ 1, 2, .{} };

    opt.space.excitations.spin_penalty = null;

    try expectNumericGradients(opt, DIFFERENCE_TOLERANCE);
}

// The gradient must be the exact derivative of the fitted energy, including the three-center integrals and the auxiliary metric.
test "Analytic Density-Fitted CISD and CASCI Gradients of Two Singlets of Water Match Finite Differences (STO-3G)" {
    try expectNumericGradients(withFitting(reference), FITTING_TOLERANCE);

    try expectNumericGradients(withFitting(active), FITTING_TOLERANCE);
}

// Both energies are equal at every geometry, although the numbers of determinants and rotations differ.
test "Generalized CISD Gradient of Closed-Shell Water Equals the Restricted Gradient (STO-3G)" {
    var opt = changed(reference, .{ .gradient = .{ .analytic = .{ .states = null } }, .nstate = 1 });

    opt.space.excitations.spin_penalty = null;

    try expectSameGradients(opt, changed(opt, .{ .hartree_fock = .{ .generalized = .{} } }), TOLERANCE);
}

// The ground state is the reference by the Brillouin theorem, so the orbital response must vanish by itself.
test "Ground State Gradient of Water with Single Excitations Only Equals the Hartree-Fock Gradient (6-31G)" {
    const change = .{
        .nstate = 1,
        .gradient = .{ .analytic = .{ .states = null } },
        .hartree_fock = .{ .basis = "builtin:6-31g" },
    };

    var opt = changed(reference, change);

    opt.space = .{ .excitations = .{ .levels = &.{1} } };

    try expectReferenceGradient(opt, TOLERANCE);
}

// Exchanged states would give wrong forces without any other sign.
test "CISD Gradients of Water Are Returned in the Order of the Requested States (STO-3G)" {
    try expectOrderedGradients(reference, TOLERANCE);
}

// The energy does not change under a rigid motion, so this holds at any geometry without a reference value.
test "Net Force and Torque on Water Vanish in the CISD and CASCI Gradients of Two Singlets (STO-3G)" {
    try expectNoNetForce(reference, TOLERANCE);

    try expectNoNetForce(active, TOLERANCE);
}

// The energy is a scalar, so its gradient turns together with the molecule.
test "Analytic CISD Gradients of Rotated Water Equal the Rotated Gradients of Water (STO-3G)" {
    try expectRotatedGradients(reference, water, TOLERANCE);
}
