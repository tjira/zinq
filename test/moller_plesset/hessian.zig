//! Tests of the finite-difference Møller-Plesset Hessian: agreement of its variants, the energy curvature, and the vibration of H2.

const std = @import("std");
const zinq = @import("zinq");

const gpa = std.testing.allocator;

const expectBondCurvature = @import("../support.zig").expectBondCurvature;
const expectSameHessians = @import("../support.zig").expectSameHessians;
const expectTranslationInvariance = @import("../support.zig").expectTranslationInvariance;
const hydrogen = @import("../molecules.zig").hydrogen;
const solve = @import("../support.zig").solve;
const water = @import("../molecules.zig").distorted_water;

/// Largest accepted deviation in Eh/Bohr^2 of Hessians calculated by the same finite differences of equal gradients.
const TOLERANCE = 1e-10;

/// Largest accepted deviation in Eh/Bohr^2 caused by the error of the finite differences.
const DIFFERENCE_TOLERANCE = 2e-6;

/// Largest accepted sum in Eh/Bohr^2 of a Hessian row, in which the errors of the finite differences partly cancel.
const TRANSLATION_TOLERANCE = 2e-7;

/// Closed-shell calculation of the MP2 Hessian of water from analytic gradients.
const reference = zinq.moller_plesset.Options{
    .hartree_fock = .{
        .system = .{ .atoms = &water },
        .basis = "builtin:sto-3g",
        .response = .{ .threshold = 1e-12 },
        .threshold = 1e-12,
    },
    .hessian = .{ .seminumeric = .{ .threshold = 1e-12 } },
};

// Compares second derivatives obtained as central differences of analytic gradients with those obtained as second differences of energies. Both approximate the same second derivatives of the same energy surface, and the second way does not use the gradient code at all, so they must agree up to the finite-difference errors, which the tolerance covers.
test "MP2 Hessian of Water from Analytic Gradients Matches the Hessian from Energies (STO-3G)" {
    var opt = reference;

    opt.hessian = .{ .numeric = .{ .threshold = 1e-12 } };

    try expectSameHessians(reference, opt, DIFFERENCE_TOLERANCE);
}

// Compares the Hessians on the restricted and the generalized reference for closed-shell water. Both have the same energy not only at one geometry but at all nearby ones, so all derivatives of their energies must be equal as well.
test "Generalized MP2 Hessian of Closed-Shell Water Equals the Restricted Hessian (STO-3G)" {
    var opt = reference;

    opt.hartree_fock.generalized = .{};

    try expectSameHessians(reference, opt, TOLERANCE);
}

// Sums every row of the Hessian over the atoms for each Cartesian direction. The gradient does not change when all atoms move together, and this sum is the change of one gradient component under such a common translation, so it must be zero at any geometry without any reference value.
test "Rows of the MP2 Hessian of Water Sum to Zero over Atoms for a Rigid Translation (STO-3G)" {
    var res = try solve(reference);
    defer res.deinit(gpa);

    try std.testing.expectEqual(1, res.hess.len);

    try expectTranslationInvariance(res.hess, water.len, TRANSLATION_TOLERANCE);
}

// Compares the Hessian elements along the bond of H2 with the second derivative of the energy as a function of the bond length, obtained from five energies by a formula of fourth order. Moving one atom along the axis changes the bond length by the same amount, so the diagonal element equals the curvature of the energy curve, and moving the other atom changes it in the opposite direction, so the off-diagonal element is the negative of it.
test "MP2 and MP3 Hessians of H2 Along the Bond Equal the Second Derivative of the Energy Curve (STO-3G)" {
    for ([_]u32{ 2, 3 }) |order| {
        var opt = reference;

        opt.order = order;

        try expectBondCurvature(opt, DIFFERENCE_TOLERANCE);
    }
}

// Compares the vibration of H2 with and without correlation at the same bond length. The correlation energy becomes more negative along the bond and ever faster near the equilibrium, so it has a negative curvature, which softens the bond and lowers its wavenumber. This is the well-known correction of the vibrations that Hartree-Fock overestimates. The zero-point energy of the single vibration must be half of its quantum.
test "MP2 Wavenumber of H2 Is Lower Than the Hartree-Fock One (STO-3G)" {
    const atoms = hydrogen(1.4);

    var opt = reference;

    opt.hartree_fock.system, opt.frequency = .{ .{ .atoms = &atoms }, .{} };

    var correlated = try solve(opt);
    defer correlated.deinit(gpa);

    opt.hartree_fock.hessian, opt.hartree_fock.frequency = .{ opt.hessian, .{} };

    var uncorrelated = try solve(opt.hartree_fock);
    defer uncorrelated.deinit(gpa);

    const mp2, const hf = .{ zinq.constants.AU2CM * correlated.freqs[0].at(5), zinq.constants.AU2CM * uncorrelated.freqs[0].at(5) };

    try std.testing.expect(mp2 > 4000 and mp2 < hf - 50);

    try std.testing.expectApproxEqAbs(0.5 * mp2 * zinq.constants.CM2AU, correlated.thermo[0].E_zpve, TOLERANCE);
}
