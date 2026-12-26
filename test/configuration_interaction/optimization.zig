//! Tests that geometry optimizations on the CI energy surfaces of the ground and an excited state reach stationary points.

const zinq = @import("zinq");

const changed = @import("../support.zig").changed;
const expectFittedMinimum = @import("../support.zig").expectFittedMinimum;
const expectLongerBonds = @import("../support.zig").expectLongerBonds;
const expectLongerExcitedBond = @import("../support.zig").expectLongerExcitedBond;
const expectSameMinimum = @import("../support.zig").expectSameMinimum;
const expectSymmetricMinimum = @import("../support.zig").expectSymmetricMinimum;
const water = @import("../molecules.zig").distorted_water;
const withSteepestDescent = @import("../support.zig").withSteepestDescent;

/// Largest accepted deviation in atomic units of the bonds of the same minimum and of its vanishing gradient.
const TOLERANCE = 5e-8;

/// Largest accepted deviation in Eh of the energies of the same minimum, to which small errors of the bonds contribute only quadratically.
const ENERGY_TOLERANCE = 1e-11;

/// Largest accepted deviation in Bohr of the bonds optimized with density fitting.
const FITTING_TOLERANCE = 2e-5;

/// Optimization of the ground state of water at the CISD level by the default BFGS algorithm.
const reference = zinq.configuration_interaction.Options{
    .hartree_fock = .{
        .system = .{ .atoms = &water },
        .basis = "builtin:sto-3g",
        .response = .{ .threshold = 1e-12 },
        .threshold = 1e-12,
    },
    .gradient = .{ .analytic = .{} },
    .optimize = .{ .bfgs = .{ .convergence = .{ .gradient_max = 1e-8, .gradient_rms = 1e-8, .step_max = 1e-6, .step_rms = 1e-6 } } },
};

// The starting geometry has unequal bonds, and correlation weakens the bonds by moving electrons into antibonding orbitals.
test "Water Optimized with CISD Has a Vanishing Gradient and Two Equal O-H Bonds Longer Than with Hartree-Fock (STO-3G)" {
    try expectLongerBonds(reference.hartree_fock, try expectSymmetricMinimum(reference, TOLERANCE));
}

// The excitation moves an electron from a lone pair into the antibonding pi orbital of the C-O bond.
test "C-O Bond of Planar Formaldehyde Is Longer in the Optimized Excited State Than in the Ground State (STO-3G)" {
    const opt = changed(reference, .{ .space = .{ .cas = .{ .active_electrons = 4, .active_orbitals = 3, .spin_penalty = 2 } } });

    try expectLongerExcitedBond(opt, TOLERANCE);
}

// All methods stop only where the gradient of the same energy vanishes.
test "Steepest Descent and Numeric Gradients Find the Same CISD Minimum of Water as BFGS (STO-3G)" {
    const numeric = changed(reference, .{ .optimize = .{ .bfgs = .{ .gradient = .{ .numeric = .{ .threshold = 1e-12 } } } } });

    try expectSameMinimum(reference, &.{ withSteepestDescent(reference), numeric }, ENERGY_TOLERANCE, TOLERANCE);
}

// The gradient must vanish at the minimum of the fitted energy itself, which lies close to the exact one.
test "BFGS with Density Fitting Finds O-H Bonds of Water Close to the Exact CISD Ones (STO-3G)" {
    try expectFittedMinimum(reference, TOLERANCE, FITTING_TOLERANCE);
}
