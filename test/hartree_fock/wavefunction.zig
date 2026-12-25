//! Tests of the exact conditions satisfied by the converged Hartree-Fock orbitals, density, and Fock matrix.

const std = @import("std");
const zinq = @import("zinq");

const gpa = std.testing.allocator;

/// Largest accepted deviation in atomic units of two quantities that are equal in exact arithmetic.
const TOLERANCE = 1e-11;

/// Water with unequal bonds in a general orientation in angstrom.
const water = [_]zinq.molecular_system.Atom{
    // zig fmt: off
    .{ .element = "O", .coordinates = .{  0.00, 0.00,  0.10 } },
    .{ .element = "H", .coordinates = .{  0.80, 0.10, -0.40 } },
    .{ .element = "H", .coordinates = .{ -0.30, 0.85,  0.30 } },
    // zig fmt: on
};

// Multiplies the orbital coefficients with the overlap matrix. The basis functions of different atoms overlap and are not orthogonal, but the SCF equations are solved under the constraint that the orbitals are orthonormal, so C^T S C must be the unit matrix for all occupied and virtual orbitals.
test "Molecular Orbitals of Water Are Orthonormal, C^T S C = 1, for RHF and GHF (6-31G)" {
    for ([_]bool{ false, true }) |generalized| {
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

// Checks two properties that hold for the density of every single determinant. The trace of PS counts the electrons, so it must be 10, and the density is a projector onto the occupied orbitals, so applying it twice changes nothing. The restricted density counts two electrons in each orbital, which gives the factor of 2, while the generalized one counts one electron in each spin orbital.
test "Density of Water Contains 10 Electrons and Is Idempotent, PSP = 2P for RHF and P for GHF (6-31G)" {
    for ([_]bool{ false, true }) |generalized| {
        var res = try solveWater(generalized);
        defer res.deinit(gpa);

        var PS = try product(res.P_ao, res.ints.S.?, false);
        defer PS.deinit(gpa);

        try std.testing.expectApproxEqAbs(10, PS.trace(), TOLERANCE);

        var PSP = try product(PS, res.P_ao, false);
        defer PSP.deinit(gpa);

        PSP.addScaled(res.P_ao, if (generalized) -1 else -2);

        try std.testing.expectApproxEqAbs(0, PSP.maxAbs(), TOLERANCE);
    }
}

// Checks that FPS is a symmetric matrix, which means that FPS = SPF. The difference of the two products is proportional to the gradient of the energy with respect to rotations between occupied and virtual orbitals, so it vanishes exactly when the determinant is stationary. This is the actual condition of convergence, and it is independent of the changes of the energy and density that stop the SCF.
test "Converged Fock and Density Matrices of Water Commute, FPS = SPF, for RHF and GHF (6-31G)" {
    for ([_]bool{ false, true }) |generalized| {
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

// Inserts the returned orbitals and orbital energies back into the Roothaan-Hall equations. The orbitals are defined as the solutions of this eigenvalue problem, so the residual must vanish for every occupied and virtual orbital, which also proves that the returned Fock matrix, orbitals, and energies belong to the same iteration.
test "Orbitals and Orbital Energies of Water Solve FC = SCe for RHF and GHF (6-31G)" {
    for ([_]bool{ false, true }) |generalized| {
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

// Recalculates the total energy from the returned matrices. The Fock matrix contains the full repulsion of an electron with all the others, so the sum over the electrons counts every pair twice, and averaging the Fock matrix with the core Hamiltonian corrects this. The result must equal the returned energy, which confirms that the matrices describe the final state.
test "Total Energy of Water Equals Tr[P(H + F)]/2 Plus Nuclear Repulsion for RHF and GHF (6-31G)" {
    for ([_]bool{ false, true }) |generalized| {
        var res = try solveWater(generalized);
        defer res.deinit(gpa);

        var energy = res.ints.sys.nrep();

        for (res.P_ao.data, res.ints.H.?.data, res.F_ao.data) |p, h, f| energy += 0.5 * p * (h + f);

        try std.testing.expectApproxEqAbs(energy, res.energy[0], TOLERANCE);
    }
}

// Recalculates the total energy from the orbital energies. The sum of the occupied orbital energies counts the repulsion of every electron pair twice, and with two electrons in each orbital the total electronic energy is the sum of the orbital energies counted once plus half of the one-electron energy. The identity connects the orbital energies with the total energy without using the Fock matrix.
test "Total Energy of Water Equals the Occupied Orbital Energies Plus Tr[PH]/2 Plus Nuclear Repulsion (6-31G)" {
    var res = try solveWater(false);
    defer res.deinit(gpa);

    var energy = res.ints.sys.nrep();

    for (res.e_mo.data[0..5]) |e| energy += e;

    for (res.P_ao.data, res.ints.H.?.data) |p, h| energy += 0.5 * p * h;

    try std.testing.expectApproxEqAbs(energy, res.energy[0], TOLERANCE);
}

// Compares the orbital energies of both methods. In a closed shell the alpha and beta electrons feel the same potential, so every spatial orbital with its energy corresponds to two spin orbitals with the same energy, and the sorted generalized spectrum must contain each restricted value exactly twice for the occupied as well as for the virtual orbitals.
test "Every Restricted Orbital Energy of Water Appears Twice in Generalized Hartree-Fock (6-31G)" {
    var restricted = try solveWater(false);
    defer restricted.deinit(gpa);

    var generalized = try solveWater(true);
    defer generalized.deinit(gpa);

    for (restricted.e_mo.data, 0..) |e, p| for (0..2) |spin| {
        try std.testing.expectApproxEqAbs(e, generalized.e_mo.at(2 * p + spin), TOLERANCE);
    };
}

// Compares the energy of a hydrogen atom with the lowest eigenvalue of the core Hamiltonian obtained directly. The atom has a single electron, which must not repel itself, and in Hartree-Fock its Coulomb and exchange energies cancel exactly, so only the kinetic energy and the attraction to the nucleus remain. Both the total energy and the energy of the occupied orbital must equal the eigenvalue.
test "Hydrogen Atom Energy Equals the Lowest Core Hamiltonian Eigenvalue Without Self-Interaction (cc-pVDZ)" {
    const opt = zinq.hartree_fock.Options{
        .system = .{ .atoms = &.{.{ .element = "H", .coordinates = .{ 0, 0, 0 } }} },
        .basis = "builtin:cc-pvdz",
        .generalized = .{},
        .multiplicity = 2,
        .threshold = 1e-12,
    };

    var res = try zinq.electronic_structure.run(f64, std.testing.io, opt, false, gpa);
    defer res.deinit(gpa);

    var S = try res.ints.S.?.clone(gpa);
    defer S.deinit(gpa);

    var C = try zinq.tensor.Matrix(f64).init(S.nrow(), S.ncol(), gpa);
    defer C.deinit(gpa);

    var e = try zinq.tensor.Vector(f64).init(S.nrow(), gpa);
    defer e.deinit(gpa);

    try zinq.linear_algebra.sygvd(f64, &e, &C, res.ints.H.?, &S);

    try std.testing.expectApproxEqAbs(e.at(0), res.energy[0], TOLERANCE);

    try std.testing.expectApproxEqAbs(e.at(0), res.e_mo.at(0), TOLERANCE);
}

/// Returns the matrix product AB or A^T B.
fn product(A: zinq.tensor.Matrix(f64), B: zinq.tensor.Matrix(f64), transpose: bool) !zinq.tensor.Matrix(f64) {
    var C = try zinq.tensor.Matrix(f64).init(if (transpose) A.ncol() else A.nrow(), B.ncol(), gpa);

    zinq.linear_algebra.gemm(f64, &C, A, B, 1, 0, transpose, false);

    return C;
}

/// Solves the tightly converged restricted or generalized Hartree-Fock equations of water in the 6-31G basis.
fn solveWater(generalized: bool) !zinq.hartree_fock.Result(f64) {
    const opt = zinq.hartree_fock.Options{
        .system = .{ .atoms = &water },
        .basis = "builtin:6-31g",
        .generalized = if (generalized) .{} else null,
        .threshold = 1e-12,
    };

    return try zinq.electronic_structure.run(f64, std.testing.io, opt, false, gpa);
}
