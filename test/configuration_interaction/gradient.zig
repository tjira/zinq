//! Tests of the analytic CI gradients of several states against finite differences of the energies and their behavior under rigid motion.

const std = @import("std");
const zinq = @import("zinq");

const gpa = std.testing.allocator;

/// Largest accepted deviation in Eh/Bohr of gradients and forces that are equal in exact arithmetic.
const TOLERANCE = 1e-11;

/// Largest accepted deviation in Eh/Bohr from finite differences, limited by the steep energy surfaces of the excited states.
const DIFFERENCE_TOLERANCE = 2e-8;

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

/// Tightly converged calculation of the analytic CISD gradients of the two lowest singlets of water.
const reference = zinq.configuration_interaction.Options{
    .hartree_fock = .{
        .system = .{ .atoms = &water },
        .basis = "builtin:sto-3g",
        .response = .{ .threshold = 1e-12 },
        .threshold = 1e-12,
    },
    .gradient = .{ .analytic = .{ .states = &.{ 0, 1 } } },
    .nstate = 2,
    .space = .{ .excitations = .{ .levels = &.{ 1, 2 }, .spin_penalty = 2 } },
};

// Compares the analytic gradients of the ground and the first excited singlet with central differences of their energies. The CI energy is stationary with respect to the CI coefficients but not to the orbitals, so its derivative contains the response of the reference orbitals besides the derivatives of the integrals. The finite differences use only energies and none of this code, so the agreement confirms all contributions.
test "Analytic CISD Gradients of Two Singlets of Water Match Finite Differences (STO-3G)" {
    try expectNumericGradients(reference, DIFFERENCE_TOLERANCE);
}

// Compares the analytic gradients in an active space with central differences. The orbitals of the core and of the active space are not equivalent here, so the response must also describe the rotations between occupied orbitals, which a different algorithm of the program calculates. The basis with d functions adds integral derivatives that a minimal basis never needs.
test "Analytic CASCI(4,4) Gradients of Two Singlets of Water Match Finite Differences in STO-3G and cc-pVDZ" {
    for ([_][]const u8{ "builtin:sto-3g", "builtin:cc-pvdz" }) |basis| {
        var opt = withActiveSpace(reference);

        opt.hartree_fock.basis = basis;

        try expectNumericGradients(opt, DIFFERENCE_TOLERANCE);
    }
}

// Compares the analytic gradients of a radical cation with central differences. Both states belong to the same doublet and differ in the direction of the spin, but the excitations from one determinant do not treat them equally, so their energies and gradients are not the same. The alpha and beta orbitals and their responses differ in an open shell, so errors in one spin cannot cancel or stay hidden as in closed-shell molecules.
test "Analytic CISD Gradients of Both Spin Components of the Water Cation Doublet Match Finite Differences (STO-3G)" {
    var opt = reference;

    opt.hartree_fock.charge, opt.hartree_fock.multiplicity, opt.hartree_fock.generalized = .{ 1, 2, .{} };

    opt.space.excitations.spin_penalty = null;

    try expectNumericGradients(opt, DIFFERENCE_TOLERANCE);
}

// Compares the analytic gradients of density-fitted energies with central differences of the same energies, for excitations from the reference and for an active space. The fitted energy is an approximation, but its gradient must be the exact derivative of it, including the derivatives of the three-center integrals and of the metric of the auxiliary basis. The tolerance is looser only because the fitted energies carry more round-off, which the division by the small step amplifies.
test "Analytic Density-Fitted CISD and CASCI Gradients of Two Singlets of Water Match Finite Differences (STO-3G)" {
    for ([_]zinq.configuration_interaction.Options{ reference, withActiveSpace(reference) }) |exact| {
        var opt = exact;

        opt.aux_basis = "builtin:def2-universal-jkfit";

        opt.hartree_fock.aux_basis = opt.aux_basis;

        try expectNumericGradients(opt, FITTING_TOLERANCE);
    }
}

// Compares the ground state gradients of closed-shell water calculated with spin orbitals and with spatial orbitals. Both have the same energy at every geometry, so the derivatives must be equal as well, although the numbers of determinants and of orbital rotations differ.
test "Generalized CISD Gradient of Closed-Shell Water Equals the Restricted Gradient (STO-3G)" {
    var restricted = reference;

    restricted.gradient, restricted.nstate = .{ .{ .analytic = .{} }, 1 };

    restricted.space.excitations.spin_penalty = null;

    var generalized = restricted;

    generalized.hartree_fock.generalized = .{};

    try expectSameGradients(restricted, generalized, TOLERANCE);
}

// Includes only single excitations, which by the Brillouin theorem do not change the ground state. Its energy equals the Hartree-Fock energy at every geometry, so its gradient must be the Hartree-Fock gradient. The orbital response, which the CI gradient always includes, must vanish by itself because the reference energy is stationary.
test "Ground State Gradient of Water with Single Excitations Only Equals the Hartree-Fock Gradient (6-31G)" {
    var opt = reference;

    opt.gradient, opt.nstate, opt.space = .{ .{ .analytic = .{} }, 1, .{ .excitations = .{ .levels = &.{1} } } };

    opt.hartree_fock.basis, opt.hartree_fock.gradient = .{ "builtin:6-31g", .{ .analytic = .{} } };

    var res = try solve(opt);
    defer res.deinit(gpa);

    for (res.hartree_fock.grad[0].data, res.grad[0].data) |e, a| try std.testing.expectApproxEqAbs(e, a, TOLERANCE);
}

// Requests the gradients of the states in the opposite order and of the excited state alone. The gradients must be returned in the order of the request, so the same numbers have to appear at the corresponding places. An excited state exchanged with the ground state would otherwise lead to wrong forces without any other sign.
test "CISD Gradients of Water Are Returned in the Order of the Requested States (STO-3G)" {
    var swapped, var single = .{ reference, reference };

    swapped.gradient, single.gradient = .{ .{ .analytic = .{ .states = &.{ 1, 0 } } }, .{ .analytic = .{ .states = &.{1} } } };

    var res, var res_swapped, var res_single = .{ try solve(reference), try solve(swapped), try solve(single) };

    defer {
        res.deinit(gpa);

        res_swapped.deinit(gpa);

        res_single.deinit(gpa);
    }

    try std.testing.expectEqual(1, res_single.grad.len);

    for (res.grad[0].data, res_swapped.grad[1].data) |e, a| try std.testing.expectApproxEqAbs(e, a, TOLERANCE);
    for (res.grad[1].data, res_swapped.grad[0].data) |e, a| try std.testing.expectApproxEqAbs(e, a, TOLERANCE);

    for (res.grad[1].data, res_single.grad[0].data) |e, a| try std.testing.expectApproxEqAbs(e, a, TOLERANCE);
}

// Sums the gradients over all atoms and their cross products with the atomic positions. The energy of no state changes when the whole molecule is translated or rotated, so the net force and the net torque must vanish exactly at any geometry. This holds without any reference value and is violated when a part of the gradient is assigned to a wrong atom or the orbital response is inaccurate.
test "Net Force and Torque on Water Vanish in the CISD and CASCI Gradients of Two Singlets (STO-3G)" {
    for ([_]zinq.configuration_interaction.Options{ reference, withActiveSpace(reference) }) |opt| {
        var res = try solve(opt);
        defer res.deinit(gpa);

        const x = res.hartree_fock.ints.sys.coors;

        for (res.grad) |grad| for (0..3) |i| {
            const g, const j, const k = .{ grad.data, (i + 1) % 3, (i + 2) % 3 };

            var force: f64, var torque: f64 = .{ 0, 0 };

            for (0..water.len) |A| {
                force += g[3 * A + i];

                torque += x[3 * A + j] * g[3 * A + k] - x[3 * A + k] * g[3 * A + j];
            }

            try std.testing.expectApproxEqAbs(0, force, TOLERANCE);

            try std.testing.expectApproxEqAbs(0, torque, TOLERANCE);
        };
    }
}

// Compares the gradients of rotated water with the rotated gradients of the original molecule. The energies are scalars and do not depend on the orientation, so their gradients are vectors on every atom that turn together with the molecule.
test "Analytic CISD Gradients of Rotated Water Equal the Rotated Gradients of Water (STO-3G)" {
    var rotated = water;

    for (&rotated, water) |*atom, original| atom.coordinates = rotate(original.coordinates);

    var opt = reference;

    opt.hartree_fock.system = .{ .atoms = &rotated };

    var res, var res_rotated = .{ try solve(reference), try solve(opt) };

    defer {
        res.deinit(gpa);

        res_rotated.deinit(gpa);
    }

    for (res.grad, res_rotated.grad) |g, g_rotated| for (0..water.len) |A| {
        const expected = rotate(g.rowSlice(A)[0..3].*);

        for (expected, g_rotated.rowSlice(A)) |e, a| try std.testing.expectApproxEqAbs(e, a, TOLERANCE);
    };
}

/// Expects the analytic gradients of all requested states to match finite differences of their energies.
fn expectNumericGradients(opt: zinq.configuration_interaction.Options, tolerance: f64) !void {
    // the round-off of the fitted energies divided by the step outweighs its other error, so they need a larger step
    const step: f64 = if (opt.aux_basis == null) 5e-5 else 1e-4;

    var numeric = opt;

    numeric.gradient = .{ .numeric = .{ .states = opt.gradient.?.analytic.states, .step = step, .threshold = 1e-12 } };

    try expectSameGradients(numeric, opt, tolerance);
}

/// Expects two inputs to give the same gradients of all requested states element-wise.
fn expectSameGradients(expected: zinq.configuration_interaction.Options, actual: zinq.configuration_interaction.Options, tolerance: f64) !void {
    var res_expected, var res_actual = .{ try solve(expected), try solve(actual) };

    defer {
        res_expected.deinit(gpa);

        res_actual.deinit(gpa);
    }

    try std.testing.expectEqual(res_expected.grad.len, res_actual.grad.len);

    for (res_expected.grad, res_actual.grad) |g_expected, g_actual| {
        for (g_expected.data, g_actual.data) |e, a| try std.testing.expectApproxEqAbs(e, a, tolerance);
    }
}

/// Rotates a vector by fixed angles about the z axis and then about the x axis.
fn rotate(r: [3]f64) [3]f64 {
    const x, const y = .{ @cos(0.4) * r[0] - @sin(0.4) * r[1], @sin(0.4) * r[0] + @cos(0.4) * r[1] };

    return .{ x, @cos(1.1) * y - @sin(1.1) * r[2], @sin(1.1) * y + @cos(1.1) * r[2] };
}

/// Runs the CI calculation of the input.
fn solve(opt: zinq.configuration_interaction.Options) !zinq.configuration_interaction.Result(f64) {
    return try zinq.electronic_structure.run(f64, std.testing.io, opt, false, gpa);
}

/// Returns the input with singlets of four electrons in four active orbitals instead of the excitations from the reference.
fn withActiveSpace(opt: zinq.configuration_interaction.Options) zinq.configuration_interaction.Options {
    var cas = opt;

    cas.space = .{ .cas = .{ .active_electrons = 4, .active_orbitals = 4, .spin_penalty = 2 } };

    return cas;
}
