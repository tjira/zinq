//! Tests that all geometry optimizers reach the same minimum, at which the gradient vanishes.

const std = @import("std");
const zinq = @import("zinq");

const changed = @import("../support.zig").changed;
const energyOf = @import("../support.zig").energyOf;
const expectError = @import("../support.zig").expectError;
const expectFittedMinimum = @import("../support.zig").expectFittedMinimum;
const expectSameMinimum = @import("../support.zig").expectSameMinimum;
const expectSymmetricMinimum = @import("../support.zig").expectSymmetricMinimum;
const hydrogen = @import("../molecules.zig").hydrogen;
const optimize = @import("../support.zig").optimize;
const solve = @import("../support.zig").solve;
const water = @import("../molecules.zig").distorted_water;
const withSteepestDescent = @import("../support.zig").withSteepestDescent;

/// Largest accepted deviation in atomic units of the bonds of the same minimum and of its vanishing gradient.
const TOLERANCE = 5e-8;

/// Largest accepted deviation in Eh of the energies of the same minimum, to which small errors of the bonds contribute only quadratically.
const ENERGY_TOLERANCE = 1e-11;

/// Largest accepted deviation in Bohr of the bonds optimized with density fitting.
const FITTING_TOLERANCE = 5e-5;

/// Stretched hydrogen molecule with a bond of 1.7 Bohr.
const stretched = hydrogen(1.7);

/// Optimization of water by the default BFGS algorithm.
const reference = zinq.hartree_fock.Options{
    .system = .{ .atoms = &water },
    .basis = "builtin:sto-3g",
    .gradient = .{ .analytic = .{} },
    .optimize = .{ .bfgs = .{ .convergence = .{ .gradient_max = 1e-8, .gradient_rms = 1e-8, .step_max = 1e-6, .step_rms = 1e-6 } } },
    .threshold = 1e-12,
};

// The energy must rise on both sides of the optimized bond.
test "BFGS and Steepest Descent Find the Same H2 Bond Length, Which Is an Energy Minimum (STO-3G)" {
    const opt = changed(reference, .{ .system = .{ .atoms = &stretched } });

    try expectSameMinimum(opt, &.{withSteepestDescent(opt)}, ENERGY_TOLERANCE, TOLERANCE);

    const minimum = try optimize(opt);

    for ([_]f64{ -0.05, 0.05 }) |stretch| {
        const atoms = hydrogen(minimum.bonds[0] + stretch);

        const displaced = changed(opt, .{ .system = .{ .atoms = &atoms }, .optimize = null });

        try std.testing.expect(try energyOf(displaced) > minimum.energy);
    }
}

// The starting geometry has unequal bonds.
test "Optimized Water Has a Vanishing Gradient and Two Equal O-H Bonds (STO-3G)" {
    _ = try expectSymmetricMinimum(reference, TOLERANCE);
}

// The coordinates influence only the efficiency of the steps.
test "BFGS in Cartesian Coordinates Finds the Same Water Minimum as in Internal Coordinates (STO-3G)" {
    const opt = changed(reference, .{ .optimize = .{ .bfgs = .{ .coordinates = .cartesian } } });

    try expectSameMinimum(reference, &.{opt}, ENERGY_TOLERANCE, TOLERANCE);
}

// The initial Hessian shapes only the first steps.
test "BFGS from the Identity Hessian Finds the Same Water Minimum as from the Lindh Hessian (STO-3G)" {
    const opt = changed(reference, .{ .optimize = .{ .bfgs = .{ .hessian = .identity } } });

    try expectSameMinimum(reference, &.{opt}, ENERGY_TOLERANCE, TOLERANCE);
}

// Both methods stop only where the gradient vanishes.
test "Steepest Descent Finds the Same Water Minimum as BFGS (STO-3G)" {
    try expectSameMinimum(reference, &.{withSteepestDescent(reference)}, ENERGY_TOLERANCE, TOLERANCE);
}

// Both gradients are derivatives of the same energy.
test "BFGS with Numeric Gradients Finds the Same Water Minimum as with Analytic Gradients (STO-3G)" {
    const opt = changed(reference, .{ .optimize = .{ .bfgs = .{ .gradient = .{ .numeric = .{ .threshold = 1e-12 } } } } });

    try expectSameMinimum(reference, &.{opt}, ENERGY_TOLERANCE, TOLERANCE);
}

// Both methods have the same energy at every geometry.
test "BFGS with Generalized Hartree-Fock Finds the Same Water Minimum as with Restricted (STO-3G)" {
    const opt = changed(reference, .{ .generalized = .{} });

    try expectSameMinimum(reference, &.{opt}, ENERGY_TOLERANCE, TOLERANCE);
}

// The gradient must vanish at the minimum of the fitted energy itself, which lies close to the exact one.
test "BFGS with Density Fitting Finds O-H Bonds of Water Close to the Exact Ones (STO-3G)" {
    try expectFittedMinimum(reference, TOLERANCE, FITTING_TOLERANCE);
}

// A geometry that is not optimized must not be returned as a result.
test "Optimization Stopped After 1 Iteration Returns the Convergence Error with Its Message" {
    const opt = changed(reference, .{ .optimize = .{ .bfgs = .{ .iterations = 1 } } });

    const message = "GEOMETRY OPTIMIZATION DID NOT CONVERGE WITHIN 1 ITERATIONS";

    try expectError(error.OptimizationDidNotConverge, message, solve, .{opt});
}
