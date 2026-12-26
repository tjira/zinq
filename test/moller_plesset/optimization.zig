//! Tests that geometry optimizations on the Møller-Plesset energy surface reach its minimum, at which the gradient vanishes.

const zinq = @import("zinq");

const changed = @import("../support.zig").changed;
const expectFittedMinimum = @import("../support.zig").expectFittedMinimum;
const expectLongerBonds = @import("../support.zig").expectLongerBonds;
const expectSameMinimum = @import("../support.zig").expectSameMinimum;
const expectSymmetricMinimum = @import("../support.zig").expectSymmetricMinimum;
const optimize = @import("../support.zig").optimize;
const water = @import("../molecules.zig").distorted_water;
const withSteepestDescent = @import("../support.zig").withSteepestDescent;

/// Largest accepted deviation in atomic units of the bonds of the same minimum and of its vanishing gradient.
const TOLERANCE = 5e-8;

/// Largest accepted deviation in Eh of the energies of the same minimum, to which small errors of the bonds contribute only quadratically.
const ENERGY_TOLERANCE = 1e-11;

/// Largest accepted deviation in Bohr of the bonds optimized with density fitting.
const FITTING_TOLERANCE = 5e-5;

/// Optimization of water at the MP2 level by the default BFGS algorithm.
const reference = zinq.moller_plesset.Options{
    .hartree_fock = .{
        .system = .{ .atoms = &water },
        .basis = "builtin:sto-3g",
        .response = .{ .threshold = 1e-12 },
        .threshold = 1e-12,
    },
    .gradient = .{ .analytic = .{} },
    .optimize = .{ .bfgs = .{ .convergence = .{ .gradient_max = 1e-8, .gradient_rms = 1e-8, .step_max = 1e-6, .step_rms = 1e-6 } } },
};

// The starting geometry has unequal bonds.
test "Water Optimized with MP2 and MP3 Has a Vanishing Gradient and Two Equal O-H Bonds (STO-3G)" {
    for ([_]u32{ 2, 3 }) |order| _ = try expectSymmetricMinimum(changed(reference, .{ .order = order }), TOLERANCE);
}

// Correlation weakens the bonds by moving electrons into antibonding orbitals.
test "MP2 Minimum of Water Has Longer O-H Bonds Than the Hartree-Fock Minimum (STO-3G)" {
    try expectLongerBonds(reference.hartree_fock, try optimize(reference));
}

// Both methods stop only where the gradient of the same energy vanishes.
test "Steepest Descent Finds the Same MP2 Minimum of Water as BFGS (STO-3G)" {
    try expectSameMinimum(reference, &.{withSteepestDescent(reference)}, ENERGY_TOLERANCE, TOLERANCE);
}

// Both gradients are derivatives of the same energy.
test "BFGS with Numeric Gradients Finds the Same MP2 Minimum of Water as with Analytic Gradients (STO-3G)" {
    const opt = changed(reference, .{ .optimize = .{ .bfgs = .{ .gradient = .{ .numeric = .{ .threshold = 1e-12 } } } } });

    try expectSameMinimum(reference, &.{opt}, ENERGY_TOLERANCE, TOLERANCE);
}

// Both references have the same energy at every geometry.
test "BFGS with a Generalized Reference Finds the Same MP2 Minimum of Water as with a Restricted One (STO-3G)" {
    const opt = changed(reference, .{ .hartree_fock = .{ .generalized = .{} } });

    try expectSameMinimum(reference, &.{opt}, ENERGY_TOLERANCE, TOLERANCE);
}

// The gradient must vanish at the minimum of the fitted energy itself, which lies close to the exact one.
test "BFGS with Density Fitting Finds O-H Bonds of Water Close to the Exact MP2 Ones (STO-3G)" {
    try expectFittedMinimum(reference, TOLERANCE, FITTING_TOLERANCE);
}
