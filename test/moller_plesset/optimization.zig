//! Tests that geometry optimizations on the Møller-Plesset energy surface reach its minimum, at which the gradient vanishes.

const std = @import("std");
const zinq = @import("zinq");

const expectClose = @import("../support.zig").expectClose;
const expectSameMinimum = @import("../support.zig").expectSameMinimum;
const optimize = @import("../support.zig").optimize;
const water = @import("../molecules.zig").distorted_water;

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

// Checks the gradient and the bonds of water optimized from a distorted geometry with unequal bonds. A minimum is a stationary point, so all gradient components must vanish, and the equilibrium structure of water has two equivalent hydrogen atoms, so the optimization must restore the symmetry that the starting geometry lacks.
test "Water Optimized with MP2 and MP3 Has a Vanishing Gradient and Two Equal O-H Bonds (STO-3G)" {
    for ([_]u32{ 2, 3 }) |order| {
        var opt = reference;

        opt.order = order;

        const minimum = try optimize(opt);

        try std.testing.expectApproxEqAbs(0, minimum.gradient, TOLERANCE);

        try std.testing.expectApproxEqAbs(minimum.bonds[0], minimum.bonds[1], TOLERANCE);
    }
}

// Compares the bonds of water optimized with and without correlation. Correlation moves electrons partly into antibonding orbitals and weakens the bonds, so they must become longer. An optimization that followed the gradient of the reference by mistake would end at the Hartree-Fock minimum and fail.
test "MP2 Minimum of Water Has Longer O-H Bonds Than the Hartree-Fock Minimum (STO-3G)" {
    var opt = reference.hartree_fock;

    opt.optimize = reference.optimize;

    opt.gradient = .{ .analytic = .{} };

    const uncorrelated, const minimum = .{ try optimize(opt), try optimize(reference) };

    for (minimum.bonds, uncorrelated.bonds) |mp2, hf| try std.testing.expect(mp2 > hf + 0.01);
}

// Optimizes water by simple steps along the negative gradient and by the BFGS algorithm. Both methods stop only where the gradient vanishes and start in the basin of the same minimum, so they must find the same energy and bonds although they take different paths.
test "Steepest Descent Finds the Same MP2 Minimum of Water as BFGS (STO-3G)" {
    var opt = reference;

    opt.optimize = .{ .steepest_descent = .{ .convergence = reference.optimize.?.bfgs.convergence, .iterations = 1000, .step = 0.5 } };

    try expectSameMinimum(try optimize(reference), try optimize(opt), ENERGY_TOLERANCE, TOLERANCE);
}

// Optimizes water with gradients from finite differences of the energy instead of analytic ones. Both are derivatives of the same energy and agree up to small numerical errors, so the point at which they vanish must be the same within the tolerance.
test "BFGS with Numeric Gradients Finds the Same MP2 Minimum of Water as with Analytic Gradients (STO-3G)" {
    var opt = reference;

    opt.optimize.?.bfgs.gradient = .{ .numeric = .{ .threshold = 1e-12 } };

    try expectSameMinimum(try optimize(reference), try optimize(opt), ENERGY_TOLERANCE, TOLERANCE);
}

// Optimizes water on the generalized and on the restricted reference. Both have the same energy for a closed-shell molecule at every geometry visited, so they follow the same energy surface and must find the same minimum.
test "BFGS with a Generalized Reference Finds the Same MP2 Minimum of Water as with a Restricted One (STO-3G)" {
    var opt = reference;

    opt.hartree_fock.generalized = .{};

    try expectSameMinimum(try optimize(reference), try optimize(opt), ENERGY_TOLERANCE, TOLERANCE);
}

// Optimizes water with density fitting and with exact integrals. The fitting error is small and varies smoothly with the geometry, so the bonds must stay close, and the gradient of the fitted energy must still vanish at its own minimum, which confirms that it is the consistent derivative of the fitted energy.
test "BFGS with Density Fitting Finds O-H Bonds of Water Close to the Exact MP2 Ones (STO-3G)" {
    var opt = reference;

    opt.aux_basis, opt.hartree_fock.aux_basis = .{ "builtin:def2-universal-jkfit", "builtin:def2-universal-jkfit" };

    const exact, const fitted = .{ try optimize(reference), try optimize(opt) };

    try std.testing.expectApproxEqAbs(0, fitted.gradient, TOLERANCE);

    try expectClose(&exact.bonds, &fitted.bonds, FITTING_TOLERANCE);
}
