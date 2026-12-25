//! Tests that geometry optimizations on the CI energy surfaces of the ground and an excited state reach stationary points.

const std = @import("std");
const zinq = @import("zinq");

const expectClose = @import("../support.zig").expectClose;
const expectSameMinimum = @import("../support.zig").expectSameMinimum;
const formaldehyde = @import("../molecules.zig").formaldehyde;
const Minimum = @import("../support.zig").Minimum;
const optimize = @import("../support.zig").optimize;
const water = @import("../molecules.zig").distorted_water;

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

// Checks the gradient and the bonds of water optimized from a distorted geometry with unequal bonds. A minimum is a stationary point, so all gradient components must vanish, and the equilibrium structure of water has two equivalent hydrogen atoms, so the optimization must restore the symmetry that the starting geometry lacks. Correlation weakens the bonds, so they must be longer than at the Hartree-Fock minimum, where an optimization that followed the gradient of the reference by mistake would end.
test "Water Optimized with CISD Has a Vanishing Gradient and Two Equal O-H Bonds Longer Than with Hartree-Fock (STO-3G)" {
    var opt = reference.hartree_fock;

    opt.optimize = .{ .bfgs = .{} };

    opt.gradient = .{ .analytic = .{} };

    const uncorrelated, const minimum = .{ try optimize(opt), try optimize(reference) };

    try std.testing.expectApproxEqAbs(0, minimum.gradient, TOLERANCE);

    try std.testing.expectApproxEqAbs(minimum.bonds[0], minimum.bonds[1], TOLERANCE);

    for (minimum.bonds, uncorrelated.bonds) |ci, hf| try std.testing.expect(ci > hf + 0.01);
}

// Optimizes formaldehyde in the ground and in the first excited singlet state in an active space. The excitation moves an electron from a lone pair of oxygen into the antibonding pi orbital of the C-O bond, which weakens the double bond, so this bond must become much longer, as is also observed in experiments. The real excited molecule is also slightly pyramidal, but the forces of a planar molecule have no component out of its plane, so both optimizations stay planar and end at the best planar geometry. An optimization that followed the wrong state would give the same bond twice.
test "C-O Bond of Planar Formaldehyde Is Longer in the Optimized Excited State Than in the Ground State (STO-3G)" {
    var minima: [2]Minimum = undefined;

    for (&minima, [_][]const u32{ &.{0}, &.{1} }) |*minimum, states| {
        var opt = reference;

        opt.hartree_fock.system, opt.nstate = .{ .{ .atoms = &formaldehyde }, 2 };

        opt.space = .{ .cas = .{ .active_electrons = 4, .active_orbitals = 3, .spin_penalty = 2 } };

        opt.gradient, opt.optimize.?.bfgs.gradient = .{ .{ .analytic = .{ .states = states } }, .{ .analytic = .{ .states = states } } };

        minimum.* = try optimize(opt);

        try std.testing.expectApproxEqAbs(0, minimum.gradient, TOLERANCE);
    }

    try std.testing.expect(minima[1].bonds[0] > minima[0].bonds[0] + 0.1);
}

// Optimizes water by simple steps along the negative gradient and by the BFGS algorithm with gradients from finite differences. All methods stop only where the gradient of the same energy vanishes and start in the basin of the same minimum, so they must find the same energy and bonds although they take different paths.
test "Steepest Descent and Numeric Gradients Find the Same CISD Minimum of Water as BFGS (STO-3G)" {
    var descent, var numeric = .{ reference, reference };

    descent.optimize = .{ .steepest_descent = .{ .convergence = reference.optimize.?.bfgs.convergence, .iterations = 1000, .step = 0.5 } };

    numeric.optimize.?.bfgs.gradient = .{ .numeric = .{ .threshold = 1e-12 } };

    const expected = try optimize(reference);

    for ([_]zinq.configuration_interaction.Options{ descent, numeric }) |opt| {
        try expectSameMinimum(expected, try optimize(opt), ENERGY_TOLERANCE, TOLERANCE);
    }
}

// Optimizes water with density fitting and with exact integrals. The fitting error is small and varies smoothly with the geometry, so the bonds must stay close, and the gradient of the fitted energy must still vanish at its own minimum, which confirms that it is the consistent derivative of the fitted energy.
test "BFGS with Density Fitting Finds O-H Bonds of Water Close to the Exact CISD Ones (STO-3G)" {
    var opt = reference;

    opt.aux_basis, opt.hartree_fock.aux_basis = .{ "builtin:def2-universal-jkfit", "builtin:def2-universal-jkfit" };

    const exact, const fitted = .{ try optimize(reference), try optimize(opt) };

    try std.testing.expectApproxEqAbs(0, fitted.gradient, TOLERANCE);

    try expectClose(&exact.bonds, &fitted.bonds, FITTING_TOLERANCE);
}
