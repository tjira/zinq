//! Tests of the analytic Møller-Plesset gradient against finite differences of the energy and its behavior under rigid motion.

const std = @import("std");
const zinq = @import("zinq");

const gpa = std.testing.allocator;

const Atom = @import("../molecules.zig").Atom;
const changed = @import("../support.zig").changed;
const expectNoNetForce = @import("../support.zig").expectNoNetForce;
const expectNumericGradients = @import("../support.zig").expectNumericGradients;
const expectNumericGradientsOfBoth = @import("../support.zig").expectNumericGradientsOfBoth;
const expectReferenceGradient = @import("../support.zig").expectReferenceGradient;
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

/// Tightly converged closed-shell calculation of the analytic MP2 gradient of water.
const reference = zinq.moller_plesset.Options{
    .hartree_fock = .{
        .system = .{ .atoms = &water },
        .basis = "builtin:sto-3g",
        .response = .{ .threshold = 1e-12 },
        .threshold = 1e-12,
    },
    .gradient = .{ .analytic = .{} },
};

// The correlation energy is not stationary, so its gradient contains the response of the orbitals and of their energies.
test "Analytic MP2 Gradients of Water Match Finite Differences for RHF and GHF (STO-3G)" {
    try expectNumericGradientsOfBoth(reference, DIFFERENCE_TOLERANCE);
}

// The third and the fourth order end by different cases of the 2n+1 rule.
test "Analytic MP3 and MP4 Gradients of Water Match Finite Differences for RHF and GHF (STO-3G)" {
    for ([_]u32{ 3, 4 }) |order| try expectNumericGradientsOfBoth(changed(reference, .{ .order = order }), DIFFERENCE_TOLERANCE);
}

// The gradient must be the exact derivative of the fitted energy, including the three-center integrals and the auxiliary metric.
test "Analytic Density-Fitted MP2 and MP3 Gradients of Water Match Finite Differences for RHF and GHF (STO-3G)" {
    for ([_]u32{ 2, 3 }) |order| {
        try expectNumericGradientsOfBoth(withFitting(changed(reference, .{ .order = order })), FITTING_TOLERANCE);
    }
}

// The empty orbitals contain the d functions with large weights.
test "Analytic MP2 Gradient of Water with d Functions Matches Finite Differences (cc-pVDZ)" {
    try expectNumericGradients(changed(reference, .{ .hartree_fock = .{ .basis = "builtin:cc-pvdz" } }), DIFFERENCE_TOLERANCE);
}

// An out-of-plane displacement splits the degenerate pi orbital and lone pair, to whose combinations the orbitals must be rotated.
test "Analytic MP2 and MP3 Gradients of Formaldehyde with Accidentally Degenerate Orbitals Match Finite Differences (STO-3G)" {
    const formaldehyde = [_]Atom{
        // zig fmt: off
        .{ .element = "C", .coordinates = .{  0.00, 0.00,  0.00000000000000 } },
        .{ .element = "O", .coordinates = .{  0.00, 0.00,  1.38747082715296 } },
        .{ .element = "H", .coordinates = .{  0.94, 0.00, -0.59000000000000 } },
        .{ .element = "H", .coordinates = .{ -0.94, 0.00, -0.59000000000000 } },
        // zig fmt: on
    };

    for ([_]u32{ 2, 3 }) |order| {
        const opt = changed(reference, .{ .order = order, .hartree_fock = .{ .system = .{ .atoms = &formaldehyde } } });

        var hf = try solve(opt.hartree_fock);
        defer hf.deinit(gpa);

        try std.testing.expectApproxEqAbs(hf.e_mo.at(6), hf.e_mo.at(7), TOLERANCE);

        try expectNumericGradients(opt, DIFFERENCE_TOLERANCE);
    }
}

// The orbitals of both spins differ, so errors in one of them cannot stay hidden.
test "Analytic MP2 and MP3 Gradients of the Water Cation Doublet Match Finite Differences (STO-3G)" {
    for ([_]u32{ 2, 3 }) |order| {
        var opt = changed(reference, .{ .order = order, .hartree_fock = .{ .charge = 1, .multiplicity = 2 } });

        opt.hartree_fock.generalized = .{};

        try expectNumericGradients(opt, DIFFERENCE_TOLERANCE);
    }
}

// The calculation must not be refused as long as no energy denominator vanishes.
test "Analytic MP2 Gradient of Quintet Water with an Occupied Orbital Above an Empty One Matches Finite Differences (6-31G)" {
    var opt = reference;

    opt.hartree_fock.basis, opt.hartree_fock.generalized, opt.hartree_fock.multiplicity = .{ "builtin:6-31g", .{}, 5 };

    var hf = try solve(opt.hartree_fock);
    defer hf.deinit(gpa);

    try std.testing.expect(std.mem.max(f64, hf.e_mo.data[0..10]) > std.mem.min(f64, hf.e_mo.data[10..]));

    try expectNumericGradients(opt, DIFFERENCE_TOLERANCE);
}

// The energy does not change under a rigid motion, so this holds at any geometry without a reference value.
test "Net Force and Torque on Water Vanish in the Analytic MP2 and MP3 Gradients for RHF and GHF (STO-3G)" {
    for ([_]u32{ 2, 3 }) |order| for (references) |generalized| {
        const opt = changed(reference, .{ .order = order, .hartree_fock = .{ .generalized = generalized } });

        try expectNoNetForce(opt, TOLERANCE);
    };
}

// The energy is a scalar, so its gradient turns together with the molecule.
test "Analytic MP2 Gradient of Rotated Water Equals the Rotated Gradient of Water (STO-3G)" {
    try expectRotatedGradients(reference, water, TOLERANCE);
}

// No force acts on an isolated atom, although its p orbitals are degenerate.
test "Analytic MP2 Gradient of a Single Neon Atom Vanishes (6-31G)" {
    const neon = [_]Atom{.{ .element = "Ne", .coordinates = .{ 0.1, 0.2, 0.3 } }};

    var opt = changed(reference, .{ .hartree_fock = .{ .system = .{ .atoms = &neon } } });

    opt.hartree_fock.basis = "builtin:6-31g";

    var res = try solve(opt);
    defer res.deinit(gpa);

    try std.testing.expectApproxEqAbs(0, res.grad[0].maxAbs(), TOLERANCE);
}

// Without empty orbitals the correlation energy is zero at every distance.
test "Analytic MP2 and MP3 Gradients of Two Helium Atoms Without Empty Orbitals Equal the Hartree-Fock Gradient (STO-3G)" {
    const helium = [_]Atom{
        // zig fmt: off
        .{ .element = "He", .coordinates = .{ 0.00, 0.00, 0.00 } },
        .{ .element = "He", .coordinates = .{ 0.00, 0.00, 1.00 } },
        // zig fmt: on
    };

    for ([_]u32{ 2, 3 }) |order| {
        const opt = changed(reference, .{ .order = order, .hartree_fock = .{ .system = .{ .atoms = &helium } } });

        try expectReferenceGradient(opt, TOLERANCE);
    }
}

// The correlation energy becomes more negative when the bond is stretched, which pushes the atoms apart.
test "Correlation Lowers the MP2 Gradient of H2 Along the Bond for Short, Equilibrium, and Long Bonds (STO-3G)" {
    for ([_]f64{ 1, 1.4, 2.3 }) |length| {
        const h2 = hydrogen(length);

        var res = try solve(changed(reference, .{ .hartree_fock = .{ .system = .{ .atoms = &h2 } } }));
        defer res.deinit(gpa);

        try std.testing.expect(res.grad[0].at(1, 2) < res.hartree_fock.grad[0].at(1, 2) - 1e-3);
    }
}
