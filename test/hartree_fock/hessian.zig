//! Tests of the finite-difference nuclear Hessian: agreement of its variants, the energy curvature, and translational invariance.

const std = @import("std");
const zinq = @import("zinq");

const gpa = std.testing.allocator;

/// Largest accepted deviation in Eh/Bohr^2 of Hessians calculated by the same finite differences of equal gradients.
const TOLERANCE = 1e-9;

/// Largest accepted deviation in Eh/Bohr^2 caused by the error of the finite differences.
const DIFFERENCE_TOLERANCE = 2e-6;

/// Largest accepted sum in Eh/Bohr^2 of a Hessian row, in which the errors of the finite differences partly cancel.
const TRANSLATION_TOLERANCE = 2e-7;

/// Water with unequal bonds in a general orientation in angstrom.
const water = [_]zinq.molecular_system.Atom{
    // zig fmt: off
    .{ .element = "O", .coordinates = .{  0.00, 0.00,  0.10 } },
    .{ .element = "H", .coordinates = .{  0.80, 0.10, -0.40 } },
    .{ .element = "H", .coordinates = .{ -0.30, 0.85,  0.30 } },
    // zig fmt: on
};

/// Closed-shell calculation of the Hessian of water from analytic gradients.
const reference = zinq.hartree_fock.Options{
    .system = .{ .atoms = &water },
    .basis = "builtin:sto-3g",
    .hessian = .{ .seminumeric = .{ .threshold = 1e-12 } },
    .threshold = 1e-12,
};

// Compares second derivatives obtained as central differences of analytic gradients with those obtained as second differences of energies. Both approximate the same second derivatives of the same energy surface by different formulas, and the second way does not use the gradient code at all, so they must agree up to the finite-difference errors, which the tolerance covers.
test "Hessian of Water from Analytic Gradients Matches the Hessian from Energies (STO-3G)" {
    var opt = reference;

    opt.hessian = .{ .numeric = .{ .threshold = 1e-12 } };

    try expectSameHessian(reference, opt, DIFFERENCE_TOLERANCE);
}

// Compares the Hessians of the restricted and the generalized method for closed-shell water. Both methods have the same energy not only at one geometry but at all nearby ones, because the ground state stays closed-shell, so all derivatives of their energies must be equal as well.
test "Generalized Hessian of Closed-Shell Water Equals the Restricted Hessian (STO-3G)" {
    var opt = reference;

    opt.generalized = .{};

    try expectSameHessian(reference, opt, TOLERANCE);
}

// Compares the Hessians with recomputed and with stored integrals. The energy surface does not depend on how the integrals are processed, so its curvature must be the same. Differences of gradients amplify the noise of insufficiently converged orbitals, which makes the Hessian a sensitive test of the screening of integrals.
test "Integral-Direct Hessian of Water Equals the In-Core Hessian (STO-3G)" {
    var opt = reference;

    opt.integral_direct = .{};

    try expectSameHessian(reference, opt, TOLERANCE);
}

// Sums every row of the Hessian over the atoms for each Cartesian direction. The gradient does not change when all atoms move together, and this sum is the change of one gradient component under such a common translation, so it must be zero at any geometry without any reference value.
test "Rows of the Hessian of Water Sum to Zero over Atoms for a Rigid Translation (STO-3G)" {
    var res = try solve(reference);
    defer res.deinit(gpa);

    const H = res.hess[0];

    try std.testing.expectEqual(3 * water.len, H.nrow());

    for (0..H.nrow()) |r| for (0..3) |axis| {
        var sum: f64 = 0;

        for (0..water.len) |B| sum += H.at(r, 3 * B + axis);

        try std.testing.expectApproxEqAbs(0, sum, TRANSLATION_TOLERANCE);
    };
}

// Compares the Hessian elements along the bond of H2 with the second derivative of the energy as a function of the bond length, obtained from five energies by a formula of fourth order. Moving one atom along the axis changes the bond length by the same amount, so the diagonal element equals the curvature of the energy curve, and moving the other atom changes it in the opposite direction, so the off-diagonal element is the negative of it.
test "Hessian of H2 Along the Bond Equals the Second Derivative of the Energy Curve (STO-3G)" {
    const step = 1e-2;

    var energies: [5]f64 = undefined;

    for (&energies, 0..) |*energy, i| {
        var res = try solveHydrogen(1.4 + step * (@as(f64, @floatFromInt(i)) - 2), false);
        defer res.deinit(gpa);

        energy.* = res.energy[0];
    }

    var res = try solveHydrogen(1.4, true);
    defer res.deinit(gpa);

    const curvature = (16 * (energies[1] + energies[3]) - energies[0] - energies[4] - 30 * energies[2]) / (12 * step * step);

    try std.testing.expectApproxEqAbs(curvature, res.hess[0].at(5, 5), DIFFERENCE_TOLERANCE);

    try std.testing.expectApproxEqAbs(-curvature, res.hess[0].at(2, 5), DIFFERENCE_TOLERANCE);
}

/// Expects two inputs to give the same Hessian element-wise within the tolerance.
fn expectSameHessian(expected: zinq.hartree_fock.Options, actual: zinq.hartree_fock.Options, tolerance: f64) !void {
    var res_expected = try solve(expected);
    defer res_expected.deinit(gpa);

    var res_actual = try solve(actual);
    defer res_actual.deinit(gpa);

    for (res_expected.hess[0].data, res_actual.hess[0].data) |e, a| try std.testing.expectApproxEqAbs(e, a, tolerance);
}

/// Runs the Hartree-Fock calculation of the input.
fn solve(opt: zinq.hartree_fock.Options) !zinq.hartree_fock.Result(f64) {
    return try zinq.electronic_structure.run(f64, std.testing.io, opt, false, gpa);
}

/// Runs the hydrogen molecule with the bond length in Bohr along the z axis, optionally with its Hessian.
fn solveHydrogen(length: f64, hessian: bool) !zinq.hartree_fock.Result(f64) {
    const atoms = [_]zinq.molecular_system.Atom{
        // zig fmt: off
        .{ .element = "H", .coordinates = .{ 0, 0,                              0 } },
        .{ .element = "H", .coordinates = .{ 0, 0, length / zinq.constants.A2BOHR } },
        // zig fmt: on
    };

    var opt = reference;

    opt.system = .{ .atoms = &atoms };

    if (!hessian) opt.hessian = null;

    return try solve(opt);
}
