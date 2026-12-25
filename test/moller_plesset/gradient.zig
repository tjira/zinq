//! Tests of the analytic Møller-Plesset gradient against finite differences of the energy and its behavior under rigid motion.

const std = @import("std");
const zinq = @import("zinq");

const gpa = std.testing.allocator;

/// Largest accepted deviation in Eh/Bohr of gradients and forces that are equal in exact arithmetic.
const TOLERANCE = 1e-11;

/// Largest accepted deviation in Eh/Bohr of the analytic gradient from finite differences of the energy.
const DIFFERENCE_TOLERANCE = 1e-8;

/// Largest accepted deviation in Eh/Bohr with density fitting, whose energies carry more round-off into the finite differences.
const FITTING_TOLERANCE = 1e-6;

/// Water with unequal bonds in a general orientation in angstrom, on which no gradient component vanishes.
const water = [_]zinq.molecular_system.Atom{
    // zig fmt: off
    .{ .element = "O", .coordinates = .{  0.00, 0.00,  0.10 } },
    .{ .element = "H", .coordinates = .{  0.80, 0.10, -0.40 } },
    .{ .element = "H", .coordinates = .{ -0.30, 0.85,  0.30 } },
    // zig fmt: on
};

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

// Compares the analytic gradient with central differences of the energy. The correlation energy is not stationary with respect to the orbitals, so its derivative contains the response of the orbitals and of their energies besides the derivatives of the integrals. The finite differences use only energies and none of this code, so the agreement confirms all contributions. The generalized gradient is compared with the same restricted numbers because both methods have the same energy for closed-shell water.
test "Analytic MP2 Gradients of Water Match Finite Differences for RHF and GHF (STO-3G)" {
    try expectNumericGradient(reference, DIFFERENCE_TOLERANCE);
}

// Compares the analytic gradients above second order with central differences. These orders are differentiated through the whole recursion of the perturbation theory, and the third and the fourth order end by different cases of the 2n+1 rule, so both are needed.
test "Analytic MP3 and MP4 Gradients of Water Match Finite Differences for RHF and GHF (STO-3G)" {
    for ([_]u32{ 3, 4 }) |order| {
        var opt = reference;

        opt.order = order;

        try expectNumericGradient(opt, DIFFERENCE_TOLERANCE);
    }
}

// Compares the analytic gradients of density-fitted energies with central differences of the same energies. The fitted energy is an approximation, but its gradient must be the exact derivative of it, including the derivatives of the three-center integrals and of the metric of the auxiliary basis. The tolerance is looser only because the fitted energies carry more round-off, which the division by the small step amplifies.
test "Analytic Density-Fitted MP2 and MP3 Gradients of Water Match Finite Differences for RHF and GHF (STO-3G)" {
    for ([_]u32{ 2, 3 }) |order| {
        var opt = reference;

        opt.order, opt.aux_basis = .{ order, "builtin:def2-universal-jkfit" };

        opt.hartree_fock.aux_basis = opt.aux_basis;

        try expectNumericGradient(opt, FITTING_TOLERANCE);
    }
}

// Compares the analytic gradient with central differences in a basis with d functions on oxygen and p functions on hydrogen. The empty orbitals contain these functions with large weights, so the transformation of their integral derivatives matters much more than in the reference, and a minimal basis never tests it.
test "Analytic MP2 Gradient of Water with d Functions Matches Finite Differences (cc-pVDZ)" {
    var opt = reference;

    opt.hartree_fock.basis = "builtin:cc-pvdz";

    var analytic, var numeric = .{ try solve(opt), try solveNumeric(opt) };

    defer analytic.deinit(gpa);
    defer numeric.deinit(gpa);

    try expectSameGradient(numeric, analytic, DIFFERENCE_TOLERANCE);
}

// Compares the analytic gradient of planar formaldehyde with central differences at the C-O bond length where the pi orbital and the lone pair have the same energy. An out-of-plane displacement mixes and splits them, and the derivatives of the orbital energies belong to the split combinations, so the orbitals must be rotated to these for every coordinate. A degeneracy caused by symmetry would not test this because its partners contribute equally to the energy, while these two orbitals do not.
test "Analytic MP2 and MP3 Gradients of Formaldehyde with Accidentally Degenerate Orbitals Match Finite Differences (STO-3G)" {
    const formaldehyde = [_]zinq.molecular_system.Atom{
        // zig fmt: off
        .{ .element = "C", .coordinates = .{  0.00, 0.00,  0.00000000000000 } },
        .{ .element = "O", .coordinates = .{  0.00, 0.00,  1.38747082715296 } },
        .{ .element = "H", .coordinates = .{  0.94, 0.00, -0.59000000000000 } },
        .{ .element = "H", .coordinates = .{ -0.94, 0.00, -0.59000000000000 } },
        // zig fmt: on
    };

    for ([_]u32{ 2, 3 }) |order| {
        var opt = reference;

        opt.order, opt.hartree_fock.system = .{ order, .{ .atoms = &formaldehyde } };

        var analytic, var numeric = .{ try solve(opt), try solveNumeric(opt) };

        defer analytic.deinit(gpa);
        defer numeric.deinit(gpa);

        const e_mo = analytic.hartree_fock.e_mo;

        try std.testing.expectApproxEqAbs(e_mo.at(6), e_mo.at(7), TOLERANCE);

        try expectSameGradient(numeric, analytic, DIFFERENCE_TOLERANCE);
    }
}

// Compares the analytic gradient of a radical cation with central differences. The alpha and beta orbitals and their responses differ in an open shell, so errors in one spin cannot cancel or stay hidden as in closed-shell molecules.
test "Analytic MP2 and MP3 Gradients of the Water Cation Doublet Match Finite Differences (STO-3G)" {
    for ([_]u32{ 2, 3 }) |order| {
        var opt = reference;

        opt.order, opt.hartree_fock.charge, opt.hartree_fock.multiplicity = .{ order, 1, 2 };

        opt.hartree_fock.generalized = .{};

        var analytic, var numeric = .{ try solve(opt), try solveNumeric(opt) };

        defer {
            analytic.deinit(gpa);

            numeric.deinit(gpa);
        }

        try expectSameGradient(numeric, analytic, DIFFERENCE_TOLERANCE);
    }
}

// Compares the analytic gradient of a high-spin state with central differences and first confirms that an occupied orbital lies above an empty one of the other spin. The smallest energy denominator can then not be read off the highest occupied and the lowest empty orbital, and the calculation must not be refused as long as no denominator vanishes. The energy is still a smooth function of the geometry, so its derivative must match.
test "Analytic MP2 Gradient of Quintet Water with an Occupied Orbital Above an Empty One Matches Finite Differences (6-31G)" {
    var opt = reference;

    opt.hartree_fock.basis, opt.hartree_fock.generalized, opt.hartree_fock.multiplicity = .{ "builtin:6-31g", .{}, 5 };

    var analytic, var numeric = .{ try solve(opt), try solveNumeric(opt) };

    defer {
        analytic.deinit(gpa);

        numeric.deinit(gpa);
    }

    const e_mo = analytic.hartree_fock.e_mo.data;

    try std.testing.expect(std.mem.max(f64, e_mo[0..10]) > std.mem.min(f64, e_mo[10..]));

    try expectSameGradient(numeric, analytic, DIFFERENCE_TOLERANCE);
}

// Sums the gradient over all atoms and its cross products with the atomic positions. The energy does not change when the whole molecule is translated or rotated, so the net force and the net torque must vanish exactly at any geometry in every order. This holds without any reference value and is violated when a part of the gradient is assigned to a wrong atom or the orbital response is inaccurate.
test "Net Force and Torque on Water Vanish in the Analytic MP2 and MP3 Gradients for RHF and GHF (STO-3G)" {
    for ([_]u32{ 2, 3 }) |order| for ([_]bool{ false, true }) |generalized| {
        var opt = reference;

        opt.order, opt.hartree_fock.generalized = .{ order, if (generalized) .{} else null };

        var res = try solve(opt);
        defer res.deinit(gpa);

        const g, const x = .{ res.grad[0].data, res.hartree_fock.ints.sys.coors };

        for (0..3) |i| {
            const j, const k = .{ (i + 1) % 3, (i + 2) % 3 };

            var force: f64, var torque: f64 = .{ 0, 0 };

            for (0..water.len) |A| {
                force += g[3 * A + i];

                torque += x[3 * A + j] * g[3 * A + k] - x[3 * A + k] * g[3 * A + j];
            }

            try std.testing.expectApproxEqAbs(0, force, TOLERANCE);
            try std.testing.expectApproxEqAbs(0, torque, TOLERANCE);
        }
    };
}

// Compares the gradient of rotated water with the rotated gradient of the original molecule. The energy is a scalar and does not depend on the orientation, so its gradient is a vector on every atom that turns together with the molecule.
test "Analytic MP2 Gradient of Rotated Water Equals the Rotated Gradient of Water (STO-3G)" {
    var rotated = water;

    for (&rotated, water) |*atom, original| atom.coordinates = rotate(original.coordinates);

    var opt = reference;

    opt.hartree_fock.system = .{ .atoms = &rotated };

    var res, var res_rotated = .{ try solve(reference), try solve(opt) };

    defer {
        res.deinit(gpa);

        res_rotated.deinit(gpa);
    }

    for (0..water.len) |A| {
        const expected = rotate(res.grad[0].rowSlice(A)[0..3].*);

        for (expected, res_rotated.grad[0].rowSlice(A)) |e, a| try std.testing.expectApproxEqAbs(e, a, TOLERANCE);
    }
}

// Calculates the gradient of an atom away from the origin. The energy of an isolated atom does not depend on its position, so no force can act on it, although its p orbitals are threefold degenerate and the contributions of the integrals and of the orbital response must cancel each other.
test "Analytic MP2 Gradient of a Single Neon Atom Vanishes (6-31G)" {
    var opt = reference;

    opt.hartree_fock.system = .{ .atoms = &.{.{ .element = "Ne", .coordinates = .{ 0.1, 0.2, 0.3 } }} };

    opt.hartree_fock.basis = "builtin:6-31g";

    var res = try solve(opt);
    defer res.deinit(gpa);

    try std.testing.expectApproxEqAbs(0, res.grad[0].maxAbs(), TOLERANCE);
}

// Calculates two helium atoms in a minimal basis, in which all orbitals are occupied. Without empty orbitals the correlation energy is zero at every distance, so its derivative is zero as well and the gradient must be that of the reference, which does not vanish because the atoms repel each other.
test "Analytic MP2 and MP3 Gradients of Two Helium Atoms Without Empty Orbitals Equal the Hartree-Fock Gradient (STO-3G)" {
    const helium = [_]zinq.molecular_system.Atom{
        // zig fmt: off
        .{ .element = "He", .coordinates = .{ 0.00, 0.00, 0.00 } },
        .{ .element = "He", .coordinates = .{ 0.00, 0.00, 1.00 } },
        // zig fmt: on
    };

    for ([_]u32{ 2, 3 }) |order| {
        var opt = reference;

        opt.order, opt.hartree_fock.system = .{ order, .{ .atoms = &helium } };

        var res = try solve(opt);
        defer res.deinit(gpa);

        try std.testing.expect(res.grad[0].maxAbs() > 0.01);

        for (res.hartree_fock.grad[0].data, res.grad[0].data) |e, a| try std.testing.expectApproxEqAbs(e, a, TOLERANCE);
    }
}

// Compares the gradients of H2 with and without correlation for several bond lengths. When the bond is stretched, the bonding and antibonding orbitals approach each other and the correlation energy becomes more negative, so its derivative along the bond must be negative and correlation must push the atoms apart. This fixes the sign of the correlation contribution by a physical picture.
test "Correlation Lowers the MP2 Gradient of H2 Along the Bond for Short, Equilibrium, and Long Bonds (STO-3G)" {
    for ([_]f64{ 0.5, 0.74, 1.2 }) |length| {
        const h2 = [_]zinq.molecular_system.Atom{
            // zig fmt: off
            .{ .element = "H", .coordinates = .{ 0, 0,      0 } },
            .{ .element = "H", .coordinates = .{ 0, 0, length } },
            // zig fmt: on
        };

        var opt = reference;

        opt.hartree_fock.system = .{ .atoms = &h2 };

        var res = try solve(opt);
        defer res.deinit(gpa);

        try std.testing.expect(res.grad[0].at(1, 2) < res.hartree_fock.grad[0].at(1, 2) - 1e-3);
    }
}

/// Expects the analytic gradients on the restricted and generalized references to match finite differences of the energy.
fn expectNumericGradient(opt: zinq.moller_plesset.Options, tolerance: f64) !void {
    var numeric = try solveNumeric(opt);
    defer numeric.deinit(gpa);

    for ([_]bool{ false, true }) |generalized| {
        var analytic_opt = opt;

        analytic_opt.hartree_fock.generalized = if (generalized) .{} else null;

        var analytic = try solve(analytic_opt);
        defer analytic.deinit(gpa);

        try expectSameGradient(numeric, analytic, tolerance);
    }
}

/// Expects the gradients of two calculations to agree element-wise.
fn expectSameGradient(expected: zinq.moller_plesset.Result(f64), actual: zinq.moller_plesset.Result(f64), tolerance: f64) !void {
    for (expected.grad[0].data, actual.grad[0].data) |e, a| try std.testing.expectApproxEqAbs(e, a, tolerance);
}

/// Rotates a vector by fixed angles about the z axis and then about the x axis.
fn rotate(r: [3]f64) [3]f64 {
    const x, const y = .{ @cos(0.4) * r[0] - @sin(0.4) * r[1], @sin(0.4) * r[0] + @cos(0.4) * r[1] };

    return .{ x, @cos(1.1) * y - @sin(1.1) * r[2], @sin(1.1) * y + @cos(1.1) * r[2] };
}

/// Runs the Møller-Plesset calculation of the input.
fn solve(opt: zinq.moller_plesset.Options) !zinq.moller_plesset.Result(f64) {
    return try zinq.electronic_structure.run(f64, std.testing.io, opt, false, gpa);
}

/// Runs the calculation of the input with the gradient from central differences of the energy.
fn solveNumeric(opt: zinq.moller_plesset.Options) !zinq.moller_plesset.Result(f64) {
    var numeric = opt;

    numeric.gradient = .{ .numeric = .{ .threshold = 1e-12 } };

    return try solve(numeric);
}
