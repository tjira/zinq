//! Tests of the analytic nuclear gradient against finite differences of the energy and its behavior under rigid motion.

const std = @import("std");
const zinq = @import("zinq");

const gpa = std.testing.allocator;

const Atom = @import("../molecules.zig").Atom;
const changed = @import("../support.zig").changed;
const expectNoNetForce = @import("../support.zig").expectNoNetForce;
const expectNumericGradients = @import("../support.zig").expectNumericGradients;
const expectNumericGradientsOfBoth = @import("../support.zig").expectNumericGradientsOfBoth;
const expectRotatedGradients = @import("../support.zig").expectRotatedGradients;
const hydrogen = @import("../molecules.zig").hydrogen;
const references = @import("../support.zig").references;
const solve = @import("../support.zig").solve;
const water = @import("../molecules.zig").distorted_water;
const withFitting = @import("../support.zig").withFitting;

/// Largest accepted deviation in Eh/Bohr of gradients and forces that are equal in exact arithmetic.
const TOLERANCE = 1e-11;

/// Largest accepted deviation in Eh/Bohr of the analytic gradient from finite differences of the energy.
const DIFFERENCE_TOLERANCE = 1e-8;

/// Largest accepted deviation in Eh/Bohr with density fitting, whose energies carry more round-off into the finite differences.
const FITTING_TOLERANCE = 1e-6;

/// Tightly converged closed-shell calculation of the analytic gradient of water.
const reference = zinq.hartree_fock.Options{
    .system = .{ .atoms = &water },
    .basis = "builtin:sto-3g",
    .gradient = .{ .analytic = .{} },
    .threshold = 1e-12,
};

// The finite differences use only energies and none of the derivative code.
test "Analytic RHF and GHF Gradients of Water with an In-Core SCF Match Finite Differences (STO-3G)" {
    try expectNumericGradientsOfBoth(reference, DIFFERENCE_TOLERANCE);
}

// The gradient assumes a stationary energy, so the screening must be tight enough.
test "Analytic RHF and GHF Gradients of Water with Integral-Direct Evaluation Match Finite Differences (STO-3G)" {
    try expectNumericGradientsOfBoth(changed(reference, .{ .integral_direct = .{} }), DIFFERENCE_TOLERANCE);
}

// The response needs stored integral derivatives, which a different routine contracts.
test "Analytic RHF and GHF Gradients of Water with Stored Integral Derivatives Match Finite Differences (STO-3G)" {
    try expectNumericGradientsOfBoth(changed(reference, .{ .response = .{} }), DIFFERENCE_TOLERANCE);
}

// The gradient must be the exact derivative of the fitted energy, including the three-center integrals and the auxiliary metric.
test "Analytic RHF and GHF Gradients of Water with Density Fitting Match Finite Differences (STO-3G)" {
    try expectNumericGradientsOfBoth(withFitting(reference), FITTING_TOLERANCE);
}

// The grid points and weights change with the geometry, so the agreement must be tight even on a coarse grid.
test "Analytic RHF and GHF Gradients of Water with COSX Exchange Match Finite Differences (STO-3G)" {
    const opt = changed(reference, .{ .cosx = .{ .grid = .{ .radial = 20, .angular = 50 } } });

    try expectNumericGradientsOfBoth(opt, DIFFERENCE_TOLERANCE);
}

// The derivatives of d functions contain f functions, which a minimal basis never needs.
test "Analytic RHF and GHF Gradients of Water with d Functions Match Finite Differences (cc-pVDZ)" {
    const opt = changed(reference, .{ .basis = "builtin:cc-pvdz", .integral_direct = .{} });

    try expectNumericGradientsOfBoth(opt, DIFFERENCE_TOLERANCE);
}

// The energy is stationary although the lowest orbitals are not all occupied.
test "Analytic Gradient of Quintet Water with an Occupied Orbital Above an Empty One Matches Finite Differences (6-31G)" {
    const opt = changed(reference, .{ .basis = "builtin:6-31g", .generalized = .{}, .multiplicity = 5 });

    var res = try solve(opt);
    defer res.deinit(gpa);

    try std.testing.expect(std.mem.max(f64, res.e_mo.data[0..10]) > std.mem.min(f64, res.e_mo.data[10..]));

    try expectNumericGradients(opt, DIFFERENCE_TOLERANCE);
}

// The densities of both spins differ, so errors in one of them cannot stay hidden.
test "Analytic Gradient of the OH Doublet Matches Finite Differences (STO-3G)" {
    const hydroxyl = [_]Atom{
        // zig fmt: off
        .{ .element = "O", .coordinates = .{ 0.00, 0.00, 0.00 } },
        .{ .element = "H", .coordinates = .{ 0.30, 0.40, 0.90 } },
        // zig fmt: on
    };

    const opt = changed(reference, .{ .system = .{ .atoms = &hydroxyl }, .generalized = .{}, .multiplicity = 2 });

    try expectNumericGradients(opt, DIFFERENCE_TOLERANCE);
}

// The energy does not change under a rigid motion, so this holds at any geometry without a reference value.
test "Net Force and Torque on Water Vanish in the Analytic RHF and GHF Gradients (STO-3G)" {
    for (references) |generalized| try expectNoNetForce(changed(reference, .{ .generalized = generalized }), TOLERANCE);
}

// The energy is a scalar, so its gradient turns together with the molecule.
test "Analytic Gradient of Rotated Water Equals the Rotated Gradient of Water (STO-3G)" {
    try expectRotatedGradients(reference, water, TOLERANCE);
}

// The one-electron, two-electron, and Pulay contributions must cancel.
test "Analytic Gradient of a Single Neon Atom Vanishes (cc-pVDZ)" {
    var opt = reference;

    opt.system, opt.basis = .{ .{ .atoms = &.{.{ .element = "Ne", .coordinates = .{ 0.1, 0.2, 0.3 } }} }, "builtin:cc-pvdz" };

    var res = try solve(opt);
    defer res.deinit(gpa);

    try std.testing.expectApproxEqAbs(0, res.grad[0].maxAbs(), TOLERANCE);
}

// Fixes the sign convention by a physical picture.
test "Analytic Gradient of H2 Pushes a Short Bond Apart and Pulls a Long Bond Together (STO-3G)" {
    for ([_]f64{ 1, 2.3 }) |length| {
        const h2 = hydrogen(length);

        var res = try solve(changed(reference, .{ .system = .{ .atoms = &h2 } }));
        defer res.deinit(gpa);

        try std.testing.expectEqual(length > 1.5, res.grad[0].at(1, 2) > 0);
    }
}
