//! Tests of the exact conditions satisfied by the converged Hartree-Fock orbitals, density, and Fock matrix.

const std = @import("std");
const zinq = @import("zinq");

const Matrix = zinq.tensor.Matrix(f64);

const gpa = std.testing.allocator;

const references = @import("../support.zig").references;
const solve = @import("../support.zig").solve;
const water = @import("../molecules.zig").distorted_water;

/// Largest accepted deviation in atomic units of two quantities that are equal in exact arithmetic.
const TOLERANCE = 1e-11;

// The orbitals are orthonormal although the basis functions overlap.
test "Molecular Orbitals of Water Are Orthonormal, C^T S C = 1, for RHF and GHF (6-31G)" {
    for (references) |generalized| {
        var res = try solveWater(generalized);
        defer res.deinit(gpa);

        var SC = try product(res.ints.S.?, res.C_mo, false);
        defer SC.deinit(gpa);

        var metric = try product(res.C_mo, SC, true);
        defer metric.deinit(gpa);

        metric.addDiagonal(-1);

        try std.testing.expectApproxEqAbs(0, metric.maxAbs(), TOLERANCE);
    }
}

// The density is a projector onto the occupied orbitals.
test "Density of Water Contains 10 Electrons and Is Idempotent, PSP = 2P for RHF and P for GHF (6-31G)" {
    for (references) |generalized| {
        var res = try solveWater(generalized);
        defer res.deinit(gpa);

        var PS = try product(res.P_ao, res.ints.S.?, false);
        defer PS.deinit(gpa);

        try std.testing.expectApproxEqAbs(10, PS.trace(), TOLERANCE);

        var PSP = try product(PS, res.P_ao, false);
        defer PSP.deinit(gpa);

        PSP.addScaled(res.P_ao, if (generalized == null) -2 else -1);

        try std.testing.expectApproxEqAbs(0, PSP.maxAbs(), TOLERANCE);
    }
}

// The difference of FPS and SPF is proportional to the gradient of the energy with respect to orbital rotations.
test "Converged Fock and Density Matrices of Water Commute, FPS = SPF, for RHF and GHF (6-31G)" {
    for (references) |generalized| {
        var res = try solveWater(generalized);
        defer res.deinit(gpa);

        var PS = try product(res.P_ao, res.ints.S.?, false);
        defer PS.deinit(gpa);

        var FPS = try product(res.F_ao, PS, false);
        defer FPS.deinit(gpa);

        for (0..FPS.nrow()) |mu| for (0..FPS.ncol()) |nu| {
            try std.testing.expectApproxEqAbs(FPS.at(mu, nu), FPS.at(nu, mu), TOLERANCE);
        };
    }
}

// Proves that the returned Fock matrix, orbitals, and energies belong to the same iteration.
test "Orbitals and Orbital Energies of Water Solve FC = SCe for RHF and GHF (6-31G)" {
    for (references) |generalized| {
        var res = try solveWater(generalized);
        defer res.deinit(gpa);

        var FC = try product(res.F_ao, res.C_mo, false);
        defer FC.deinit(gpa);

        var SC = try product(res.ints.S.?, res.C_mo, false);
        defer SC.deinit(gpa);

        for (0..FC.nrow()) |mu| for (0..FC.ncol()) |p| {
            try std.testing.expectApproxEqAbs(SC.at(mu, p) * res.e_mo.at(p), FC.at(mu, p), TOLERANCE);
        };
    }
}

// The Fock matrix counts every electron pair twice, which the average with the core Hamiltonian corrects.
test "Total Energy of Water Equals Tr[P(H + F)]/2 Plus Nuclear Repulsion for RHF and GHF (6-31G)" {
    for (references) |generalized| {
        var res = try solveWater(generalized);
        defer res.deinit(gpa);

        var energy = res.ints.sys.nrep();

        for (res.P_ao.data, res.ints.H.?.data, res.F_ao.data) |p, h, f| energy += 0.5 * p * (h + f);

        try std.testing.expectApproxEqAbs(energy, res.energy[0], TOLERANCE);
    }
}

// The orbital energies count the repulsion of every electron pair twice, which half of the one-electron energy corrects.
test "Total Energy of Water Equals the Occupied Orbital Energies Plus Tr[PH]/2 Plus Nuclear Repulsion (6-31G)" {
    var res = try solveWater(null);
    defer res.deinit(gpa);

    var energy = res.ints.sys.nrep();

    for (res.e_mo.data[0..5]) |e| energy += e;

    for (res.P_ao.data, res.ints.H.?.data) |p, h| energy += 0.5 * p * h;

    try std.testing.expectApproxEqAbs(energy, res.energy[0], TOLERANCE);
}

// The alpha and beta electrons of a closed shell feel the same potential.
test "Every Restricted Orbital Energy of Water Appears Twice in Generalized Hartree-Fock (6-31G)" {
    var restricted = try solveWater(null);
    defer restricted.deinit(gpa);

    var generalized = try solveWater(.{});
    defer generalized.deinit(gpa);

    for (restricted.e_mo.data, 0..) |e, p| for (0..2) |spin| {
        try std.testing.expectApproxEqAbs(e, generalized.e_mo.at(2 * p + spin), TOLERANCE);
    };
}

// The Coulomb and exchange energies of a single electron cancel.
test "Hydrogen Atom Energy Equals the Lowest Core Hamiltonian Eigenvalue Without Self-Interaction (cc-pVDZ)" {
    const opt = zinq.hartree_fock.Options{
        .system = .{ .atoms = &.{.{ .element = "H", .coordinates = .{ 0, 0, 0 } }} },
        .basis = "builtin:cc-pvdz",
        .generalized = .{},
        .multiplicity = 2,
        .threshold = 1e-12,
    };

    var res = try solve(opt);
    defer res.deinit(gpa);

    var S = try res.ints.S.?.clone(gpa);
    defer S.deinit(gpa);

    var C = try Matrix.init(S.nrow(), S.ncol(), gpa);
    defer C.deinit(gpa);

    var e = try zinq.tensor.Vector(f64).init(S.nrow(), gpa);
    defer e.deinit(gpa);

    try zinq.linear_algebra.sygvd(f64, &e, &C, res.ints.H.?, &S);

    try std.testing.expectApproxEqAbs(e.at(0), res.energy[0], TOLERANCE);

    try std.testing.expectApproxEqAbs(e.at(0), res.e_mo.at(0), TOLERANCE);
}

/// Returns the matrix product AB or A^T B.
fn product(A: Matrix, B: Matrix, transpose: bool) !Matrix {
    var C = try Matrix.init(if (transpose) A.ncol() else A.nrow(), B.ncol(), gpa);

    zinq.linear_algebra.gemm(f64, &C, A, B, 1, 0, transpose, false);

    return C;
}

/// Solves the tightly converged restricted or generalized Hartree-Fock equations of water in the 6-31G basis.
fn solveWater(generalized: @TypeOf(references[0])) !zinq.hartree_fock.Result(f64) {
    const opt = zinq.hartree_fock.Options{
        .system = .{ .atoms = &water },
        .basis = "builtin:6-31g",
        .generalized = generalized,
        .threshold = 1e-12,
    };

    return try solve(opt);
}
