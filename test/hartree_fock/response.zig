//! Tests of the coupled-perturbed Hartree-Fock response of the orbitals to nuclear displacements.

const std = @import("std");
const zinq = @import("zinq");

const Matrix = zinq.tensor.Matrix(f64);

const gpa = std.testing.allocator;

const changed = @import("../support.zig").changed;
const references = @import("../support.zig").references;
const solve = @import("../support.zig").solve;
const water = @import("../molecules.zig").distorted_water;
const withFitting = @import("../support.zig").withFitting;

/// Displacement in Bohr of the central differences.
const STEP = 5e-5;

/// Largest accepted deviation in atomic units from the exact conditions.
const TOLERANCE = 1e-11;

/// Largest accepted deviation in atomic units from the finite differences.
const DIFFERENCE_TOLERANCE = 1e-8;

/// Largest accepted deviation with density fitting, which has more round-off, and for quintet water, whose energies are more curved.
const LOOSE_DIFFERENCE_TOLERANCE = 1e-7;

/// Tightly converged closed-shell calculation of the orbital response of water.
const reference = zinq.hartree_fock.Options{
    .system = .{ .atoms = &water },
    .basis = "builtin:sto-3g",
    .response = .{ .threshold = 1e-12 },
    .threshold = 1e-12,
};

// The orbital energies are not stationary, so their derivatives depend on the full orbital response.
test "CPHF Orbital Energy Derivatives of Water Match Finite Differences for RHF (STO-3G)" {
    try expectNumericOrbitalEnergies(reference, DIFFERENCE_TOLERANCE);
}

// Every orbital energy appears twice, and the degenerate pairs must not divide by their zero differences.
test "CPHF Orbital Energy Derivatives of Water Match Finite Differences for GHF (STO-3G)" {
    try expectNumericOrbitalEnergies(changed(reference, .{ .generalized = .{} }), DIFFERENCE_TOLERANCE);
}

// The energy differences between occupied and empty orbitals may be negative as long as they are not zero.
test "CPHF Orbital Energy Derivatives of Quintet Water Match Finite Differences (6-31G)" {
    const opt = changed(reference, .{ .basis = "builtin:6-31g", .generalized = .{}, .multiplicity = 5 });

    try expectNumericOrbitalEnergies(opt, LOOSE_DIFFERENCE_TOLERANCE);
}

// The response contains the derivatives of the three-center integrals and of the inverse square root of the auxiliary metric.
test "CPHF Orbital Energy Derivatives of Water Match Finite Differences with Density Fitting (STO-3G)" {
    try expectNumericOrbitalEnergies(withFitting(reference), LOOSE_DIFFERENCE_TOLERANCE);
}

// The response contains the derivatives of the grid points and weights.
test "CPHF Orbital Energy Derivatives of Water Match Finite Differences with COSX Exchange (STO-3G)" {
    try expectNumericOrbitalEnergies(changed(reference, .{ .cosx = .{ .grid = .{ .radial = 20, .angular = 50 } } }), DIFFERENCE_TOLERANCE);
}

// The changes of the two orbitals and of the overlap matrix must cancel.
test "CPHF Orbital Derivatives of Water Keep C^T S C = 1 to First Order for RHF and GHF (STO-3G)" {
    for (references) |generalized| {
        var res = try solve(changed(reference, .{ .generalized = generalized }));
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

// A translation of the whole molecule does not change any orbital energy.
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
fn contract(A: Matrix, M: Matrix, B: Matrix) !Matrix {
    var MB = try Matrix.init(M.nrow(), B.ncol(), gpa);
    defer MB.deinit(gpa);

    zinq.linear_algebra.gemm(f64, &MB, M, B, 1, 0, false, false);

    var C = try Matrix.init(A.ncol(), B.ncol(), gpa);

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

/// Runs the calculation without the response after displacing one Cartesian coordinate of water by the step in Bohr.
fn solveDisplaced(opt: zinq.hartree_fock.Options, coordinate: usize, step: f64) !zinq.hartree_fock.Result(f64) {
    var atoms = water;

    atoms[coordinate / 3].coordinates[coordinate % 3] += step / zinq.constants.A2BOHR;

    return try solve(changed(opt, .{ .system = .{ .atoms = &atoms }, .response = null }));
}
