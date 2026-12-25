//! Tests of the analytic CASSCF gradients of single and averaged states against finite differences and their behavior under rigid motion.

const std = @import("std");
const zinq = @import("zinq");

const gpa = std.testing.allocator;

/// Largest accepted deviation in Eh/Bohr of gradients and forces that are equal in exact arithmetic but limited by the orbital convergence.
const TOLERANCE = 1e-9;

/// Largest accepted deviation in Eh/Bohr from finite differences, limited by the steep energy surfaces of the excited states.
const DIFFERENCE_TOLERANCE = 5e-8;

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

/// Tightly converged calculation of the analytic gradients of the two lowest singlets of water in averaged orbitals.
const reference = zinq.casscf.Options{
    .hartree_fock = .{ .system = .{ .atoms = &water }, .basis = "builtin:sto-3g", .threshold = 1e-12 },
    .active_electrons = 4,
    .active_orbitals = 4,
    .gradient = .{ .analytic = .{ .states = &.{ 0, 1 } } },
    .nstate = 2,
    .orbital_threshold = 1e-9,
    .spin_penalty = 2,
    .threshold = 1e-12,
};

// Compares the analytic gradients of two states in their averaged orbitals with central differences of their energies. Only the average is stationary with respect to the orbitals, so the gradient of each state needs the response of the orbitals and of the CI coefficients. The finite differences use only energies and none of this code, so the agreement confirms all contributions.
test "Analytic State-Averaged CASSCF Gradients of Two Singlets of Water Match Finite Differences (STO-3G)" {
    try expectNumericGradients(reference, DIFFERENCE_TOLERANCE);
}

// Compares the analytic gradients of three states averaged with unequal weights with central differences. The first state of planar water differs in symmetry from the other two and never mixes with them, but the second and the third have the same symmetry. A change of the orbitals mixes these two, and because their weights differ, this mixing changes the average and must be a part of the response.
test "Analytic CASSCF Gradients of Three Singlets of Water with Unequal Weights Match Finite Differences (STO-3G)" {
    var opt = reference;

    opt.nstate, opt.weights, opt.gradient = .{ 3, &.{ 0.5, 0.3, 0.2 }, .{ .analytic = .{ .states = &.{ 0, 1, 2 } } } };

    try expectNumericGradients(opt, DIFFERENCE_TOLERANCE);
}

// Compares the analytic gradients of a singlet and of a triplet, each in its own optimized orbitals, with central differences. The energy of a single state is stationary with respect to all its parameters, so no response is needed and the gradient follows from the densities and the derivatives of the integrals alone, which is a different path through the code than the averaged one.
test "Analytic State-Specific CASSCF(2,2) Gradients of a Singlet and a Triplet of Water Match Finite Differences (6-31G)" {
    for ([_]u32{ 1, 3 }) |multiplicity| {
        var opt = singleState(reference);

        opt.hartree_fock.basis, opt.multiplicity = .{ "builtin:6-31g", multiplicity };

        opt.active_electrons, opt.active_orbitals = .{ 2, 2 };

        try expectNumericGradients(opt, DIFFERENCE_TOLERANCE);
    }
}

// Compares the analytic gradient in a basis with d functions on oxygen and p functions on hydrogen with central differences. A minimal basis never needs the derivatives of the integrals over d functions, and the optimized active orbitals contain these functions with much larger weights than the occupied orbitals do.
test "Analytic CASSCF(2,2) Gradient of Water with d Functions Matches Finite Differences (cc-pVDZ)" {
    var opt = singleState(reference);

    opt.hartree_fock.basis, opt.active_electrons, opt.active_orbitals = .{ "builtin:cc-pvdz", 2, 2 };

    try expectNumericGradients(opt, DIFFERENCE_TOLERANCE);
}

// Compares the analytic gradients of density-fitted energies with central differences of the same energies. The fitted energy is an approximation, but its gradient must be the exact derivative of it, including the derivatives of the three-center integrals and of the metric of the auxiliary basis, and the response equations must use the fitted integrals too. The tolerance is looser only because the fitted energies carry more round-off, which the division by the small step amplifies.
test "Analytic Density-Fitted CASSCF Gradients of Two Singlets of Water Match Finite Differences (STO-3G)" {
    var opt = reference;

    opt.aux_basis = "builtin:def2-universal-jkfit";

    opt.hartree_fock.aux_basis = opt.aux_basis;

    try expectNumericGradients(opt, FITTING_TOLERANCE);
}

// Fills all active orbitals with electrons, so that only the Hartree-Fock determinant exists. The energy equals the Hartree-Fock energy at every geometry, so the gradients must be equal as well, although one is built from the density matrices of the active space and the other from the closed-shell density.
test "CASSCF Gradient of Water with Completely Filled Active Orbitals Equals the Hartree-Fock Gradient (6-31G)" {
    var opt = singleState(reference);

    opt.active_orbitals, opt.hartree_fock.basis, opt.hartree_fock.gradient = .{ 2, "builtin:6-31g", .{ .analytic = .{} } };

    var res = try solve(opt);
    defer res.deinit(gpa);

    for (res.hartree_fock.grad[0].data, res.grad[0].data) |e, a| try std.testing.expectApproxEqAbs(e, a, TOLERANCE);
}

// Requests the gradients of the averaged states in the opposite order. The gradients must be returned in the order of the request, so the same numbers have to appear at the exchanged places. An excited state exchanged with the ground state would otherwise lead to wrong forces without any other sign.
test "CASSCF Gradients of Water Are Returned in the Order of the Requested States (STO-3G)" {
    var opt = reference;

    opt.gradient = .{ .analytic = .{ .states = &.{ 1, 0 } } };

    var res, var res_swapped = .{ try solve(reference), try solve(opt) };

    defer {
        res.deinit(gpa);

        res_swapped.deinit(gpa);
    }

    for (0..2) |k| for (res.grad[k].data, res_swapped.grad[1 - k].data) |e, a| try std.testing.expectApproxEqAbs(e, a, TOLERANCE);
}

// Sums the gradients over all atoms and their cross products with the atomic positions. The energy of no state changes when the whole molecule is translated or rotated, so the net force and the net torque must vanish exactly at any geometry. This holds without any reference value and is violated when a part of the gradient is assigned to a wrong atom or the response of the orbitals is inaccurate.
test "Net Force and Torque on Water Vanish in the State-Averaged CASSCF Gradients of Two Singlets (STO-3G)" {
    var res = try solve(reference);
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

// Compares the gradients of rotated water with the rotated gradients of the original molecule. The energies are scalars and do not depend on the orientation, so their gradients are vectors on every atom that turn together with the molecule.
test "Analytic CASSCF Gradients of Rotated Water Equal the Rotated Gradients of Water (STO-3G)" {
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
fn expectNumericGradients(opt: zinq.casscf.Options, tolerance: f64) !void {
    // the round-off of the fitted energies divided by the step outweighs its other error, so they need a larger step
    const step: f64 = if (opt.aux_basis == null) 5e-5 else 1e-4;

    var numeric = opt;

    numeric.gradient = .{ .numeric = .{ .states = opt.gradient.?.analytic.states, .step = step, .threshold = 1e-12 } };

    try expectSameGradients(numeric, opt, tolerance);
}

/// Expects two inputs to give the same gradients of all requested states element-wise.
fn expectSameGradients(expected: zinq.casscf.Options, actual: zinq.casscf.Options, tolerance: f64) !void {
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

/// Returns the input for the ground state alone in its own optimized orbitals.
fn singleState(opt: zinq.casscf.Options) zinq.casscf.Options {
    var single = opt;

    single.nstate, single.gradient = .{ 1, .{ .analytic = .{ .states = &.{0} } } };

    return single;
}

/// Runs the CASSCF calculation of the input.
fn solve(opt: zinq.casscf.Options) !zinq.casscf.Result(f64) {
    return try zinq.electronic_structure.run(f64, std.testing.io, opt, false, gpa);
}
