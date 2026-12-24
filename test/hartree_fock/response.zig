//! Tests of the coupled-perturbed Hartree-Fock response of the orbitals to nuclear displacements.

const std = @import("std");
const zinq = @import("zinq");

const gpa = std.testing.allocator;

/// Displacement in Bohr of the central differences.
const STEP = 5e-5;

/// Largest accepted deviation in atomic units from the exact conditions.
const TOLERANCE = 1e-10;

/// Largest accepted deviation in atomic units from the finite differences.
const DIFFERENCE_TOLERANCE = 1e-8;

/// Largest accepted deviation with density fitting, which has more round-off, and for quintet water, whose energies are more curved.
const LOOSE_DIFFERENCE_TOLERANCE = 1e-7;

/// Water with unequal bonds in a general orientation in angstrom, on which all spatial orbitals are nondegenerate.
const water = [_]zinq.molecular_system.Atom{
    // zig fmt: off
    .{ .element = "O", .coordinates = .{  0.00, 0.00,  0.10 } },
    .{ .element = "H", .coordinates = .{  0.80, 0.10, -0.40 } },
    .{ .element = "H", .coordinates = .{ -0.30, 0.85,  0.30 } },
    // zig fmt: on
};

/// Tightly converged closed-shell calculation of the orbital response of water.
const reference = zinq.hartree_fock.Options{
    .system = .{ .atoms = &water },
    .basis = "builtin:sto-3g",
    .response = .{ .threshold = 1e-12 },
    .threshold = 1e-12,
};

// Compares the derivatives of all orbital energies from the coupled-perturbed equations with central differences of orbital energies at displaced geometries. The orbital energies of nondegenerate orbitals are smooth functions of the geometry, so both approaches must give the same derivatives. An orbital energy is not stationary with respect to the orbitals, so unlike the gradient of the total energy its derivative depends on the full orbital response and is a sensitive test of it.
test "CPHF Orbital Energy Derivatives of Water Match Finite Differences for RHF (STO-3G)" {
    try expectNumericOrbitalEnergies(reference, DIFFERENCE_TOLERANCE);
}

// Repeats the comparison with finite differences for spin orbitals. Every orbital energy of closed-shell water then appears twice, once for each spin, and the solver must treat these degenerate pairs without dividing by their zero energy differences. Both members of a pair keep the same energy at every geometry, so their finite differences stay well defined and must match.
test "CPHF Orbital Energy Derivatives of Water Match Finite Differences for GHF (STO-3G)" {
    var opt = reference;

    opt.generalized = .{};

    try expectNumericOrbitalEnergies(opt, DIFFERENCE_TOLERANCE);
}

// Repeats the comparison for a high-spin state with different alpha and beta orbitals, in which an occupied orbital lies above an empty one of the other spin. The response equations contain the differences of these energies, which may be negative as long as they are not zero, so the derivatives must match the finite differences also when the lowest orbitals are not all occupied.
test "CPHF Orbital Energy Derivatives of Quintet Water Match Finite Differences (6-31G)" {
    var opt = reference;

    opt.basis, opt.generalized, opt.multiplicity = .{ "builtin:6-31g", .{}, 5 };

    try expectNumericOrbitalEnergies(opt, LOOSE_DIFFERENCE_TOLERANCE);
}

// Repeats the comparison with density fitting. The response then contains the derivatives of the three-center integrals and of the inverse square root of the auxiliary metric, and the finite differences use the same fitted method, so both must describe the exact derivatives of the same approximate orbital energies.
test "CPHF Orbital Energy Derivatives of Water Match Finite Differences with Density Fitting (STO-3G)" {
    var opt = reference;

    opt.aux_basis = "builtin:def2-universal-jkfit";

    try expectNumericOrbitalEnergies(opt, LOOSE_DIFFERENCE_TOLERANCE);
}

// Repeats the comparison with numerically integrated exchange. The grid moves with the atoms, so the response must contain the derivatives of the grid points and weights, and if it does, it describes the exact derivatives of the orbital energies on the given grid, no matter how coarse the grid is.
test "CPHF Orbital Energy Derivatives of Water Match Finite Differences with COSX Exchange (STO-3G)" {
    var opt = reference;

    opt.cosx = .{ .grid = .{ .radial = 20, .angular = 50 } };

    try expectNumericOrbitalEnergies(opt, DIFFERENCE_TOLERANCE);
}

// Checks the derivative of the condition C^T S C = 1 for every displacement of an atom. The orbitals are orthonormal at every geometry, so the derivative of this product must vanish, which means that the changes of the two orbitals and of the overlap matrix cancel. This checks the derivatives of the orbital coefficients themselves and not only those of the orbital energies.
test "CPHF Orbital Derivatives of Water Keep C^T S C = 1 to First Order for RHF and GHF (STO-3G)" {
    for ([_]bool{ false, true }) |generalized| {
        var opt = reference;

        opt.generalized = if (generalized) .{} else null;

        var res = try solve(opt);
        defer res.deinit(gpa);

        for (0..3 * water.len) |c| {
            var half = try contract(res.dC_mo.?.slice(c).asMatrix(), res.ints.S.?, res.C_mo);
            defer half.deinit(gpa);

            var metric = try contract(res.C_mo, res.ints.dS.?.slice(c).asMatrix(), res.C_mo);
            defer metric.deinit(gpa);

            for (0..metric.nrow()) |p| for (0..metric.ncol()) |q| {
                try std.testing.expectApproxEqAbs(0, metric.at(p, q) + half.at(p, q) + half.at(q, p), TOLERANCE);
            };
        }
    }
}

// Sums the derivatives of each orbital energy over all atoms for every Cartesian direction. This sum is the change of the orbital energy when the whole molecule is translated, which has no physical effect, so it must vanish exactly for every orbital without any reference value.
test "CPHF Orbital Energy Derivatives of Water Sum to Zero over Atoms for a Rigid Translation (STO-3G)" {
    var res = try solve(reference);
    defer res.deinit(gpa);

    for (0..res.e_mo.length()) |p| for (0..3) |axis| {
        var sum: f64 = 0;

        for (0..water.len) |A| sum += res.de_mo.?.at(3 * A + axis, p);

        try std.testing.expectApproxEqAbs(0, sum, TOLERANCE);
    };
}

/// Returns the matrix product A^T M B.
fn contract(A: zinq.tensor.Matrix(f64), M: zinq.tensor.Matrix(f64), B: zinq.tensor.Matrix(f64)) !zinq.tensor.Matrix(f64) {
    var MB = try zinq.tensor.Matrix(f64).init(M.nrow(), B.ncol(), gpa);
    defer MB.deinit(gpa);

    zinq.linear_algebra.gemm(f64, &MB, M, B, 1, 0, false, false);

    var C = try zinq.tensor.Matrix(f64).init(A.ncol(), B.ncol(), gpa);

    zinq.linear_algebra.gemm(f64, &C, A, MB, 1, 0, true, false);

    return C;
}

/// Expects the analytic orbital energy derivatives to match central differences of the orbital energies within the tolerance.
fn expectNumericOrbitalEnergies(opt: zinq.hartree_fock.Options, tolerance: f64) !void {
    var res = try solve(opt);
    defer res.deinit(gpa);

    for (0..3 * water.len) |c| {
        var plus = try solveDisplaced(opt, c, STEP);
        defer plus.deinit(gpa);

        var minus = try solveDisplaced(opt, c, -STEP);
        defer minus.deinit(gpa);

        for (plus.e_mo.data, minus.e_mo.data, res.de_mo.?.rowSlice(c)) |p, m, analytic| {
            try std.testing.expectApproxEqAbs((p - m) / (2 * STEP), analytic, tolerance);
        }
    }
}

/// Runs the Hartree-Fock calculation of the input.
fn solve(opt: zinq.hartree_fock.Options) !zinq.hartree_fock.Result(f64) {
    return try zinq.electronic_structure.run(f64, std.testing.io, opt, false, gpa);
}

/// Runs the calculation without the response after displacing one Cartesian coordinate of water by the step in Bohr.
fn solveDisplaced(opt: zinq.hartree_fock.Options, coordinate: usize, step: f64) !zinq.hartree_fock.Result(f64) {
    var atoms = water;

    atoms[coordinate / 3].coordinates[coordinate % 3] += step / zinq.constants.A2BOHR;

    var displaced = opt;

    displaced.system, displaced.response = .{ .{ .atoms = &atoms }, null };

    return try solve(displaced);
}
