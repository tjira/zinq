//! Tests of the optimized CASSCF orbitals: orthonormality, stationarity of the averaged energy, spin, and the choice of the active orbitals.

const std = @import("std");
const zinq = @import("zinq");

const gpa = std.testing.allocator;

/// Largest accepted deviation of energies in Eh, overlaps, and spins that are equal in exact arithmetic.
const TOLERANCE = 1e-11;

/// Largest accepted derivative in Eh/rad of the averaged energy with respect to an orbital rotation, limited by the finite differences.
const STATIONARY_TOLERANCE = 1e-8;

/// Largest accepted deviation in Eh of a single state in an average, whose energy depends on the convergence of the orbitals.
const STATE_TOLERANCE = 1e-9;

/// Water at the HF/STO-3G minimum in angstrom.
const water = [_]zinq.molecular_system.Atom{
    // zig fmt: off
    .{ .element = "O", .coordinates = .{ -0.04258450997111, -0.01476388998998, -0.01697828998848 } },
    .{ .element = "H", .coordinates = .{  0.65343267955670, -0.51640034964967,  0.47581993967720 } },
    .{ .element = "H", .coordinates = .{  0.38535181973857,  0.87626423940553, -0.06024164995913 } },
    // zig fmt: on
};

/// Tightly converged CASSCF calculation of the average of two singlets of water with four electrons in four active orbitals.
const reference = zinq.casscf.Options{
    .hartree_fock = .{ .system = .{ .atoms = &water }, .basis = "builtin:6-31g", .threshold = 1e-12 },
    .active_electrons = 4,
    .active_orbitals = 4,
    .nstate = 2,
    .orbital_threshold = 1e-9,
    .spin_penalty = 2,
    .threshold = 1e-12,
};

// Transforms the overlap matrix to the optimized orbitals. The orbitals are changed only by orthogonal rotations, so they must remain orthonormal after any number of iterations, and the transformed matrix must be the identity.
test "Optimized CASSCF Orbitals of Water Are Orthonormal, C^T S C = 1 (6-31G)" {
    var res = try solve(reference);
    defer res.deinit(gpa);

    const C, const S = .{ res.C_mo, res.hartree_fock.ints.S.? };

    for (0..C.ncol()) |p| for (0..C.ncol()) |q| {
        var overlap: f64 = 0;

        for (0..C.nrow()) |m| for (0..C.nrow()) |n| {
            overlap += C.at(m, p) * S.at(m, n) * C.at(n, q);
        };

        try std.testing.expectApproxEqAbs(@as(f64, if (p == q) 1 else 0), overlap, TOLERANCE);
    };
}

// Solves the ordinary CI in the active space of the optimized orbitals. The CASSCF energies are by definition the CI energies in these orbitals, and the CI code transforms all orbitals to spin orbitals instead of only the occupied and active ones, so equal numbers confirm that the returned orbitals and energies belong together.
test "CASCI in the Optimized Orbitals of Water Reproduces the CASSCF Energies (6-31G)" {
    var res = try solve(reference);
    defer res.deinit(gpa);

    const energies = try energiesIn(res.C_mo, 4, .{ 0, 1 }, 0);

    for (res.energy[0..2], energies) |e, a| try std.testing.expectApproxEqAbs(e, a, TOLERANCE);
}

// Rotates every pair of orbitals by two small angles in both directions and solves the CI again. At a minimum the averaged energy has no slope with respect to any rotation, so the slope from four energies must vanish, and no rotation may lower the energy. The energies come from separate CI calculations that never use the orbital gradient, so this confirms the orbital gradient that decides about the convergence.
test "Averaged Energy of Two Singlets of Water Is a Minimum with Respect to All Orbital Rotations (6-31G)" {
    const angle = 1e-3;

    var opt = reference;

    opt.active_electrons, opt.active_orbitals = .{ 2, 2 };

    var res = try solve(opt);
    defer res.deinit(gpa);

    const minimum = 0.5 * (res.energy[0] + res.energy[1]);

    for (0..res.C_mo.ncol()) |p| for (p + 1..res.C_mo.ncol()) |q| {
        var energies: [4]f64 = undefined;

        for (&energies, [_]f64{ -2, -1, 1, 2 }) |*energy, multiple| {
            const states = try energiesIn(res.C_mo, 2, .{ p, q }, multiple * angle);

            energy.* = 0.5 * (states[0] + states[1]);

            try std.testing.expect(energy.* > minimum - TOLERANCE);
        }

        const slope = (energies[0] - energies[3] + 8 * (energies[2] - energies[1])) / (12 * angle);

        try std.testing.expectApproxEqAbs(0, slope, STATIONARY_TOLERANCE);
    };
}

// Checks <S^2> of singlets and triplets and the orthonormality of the CI vectors. The spin penalty must leave only states with the requested total spin among the averaged ones, for which <S^2> = S(S+1) is 0 and 2.
test "Averaged CASSCF States of Water Are Orthonormal and Have the Requested Spin (6-31G)" {
    for ([_]u32{ 1, 3 }, [_]f64{ 0, 2 }) |multiplicity, spin| {
        var opt = reference;

        opt.multiplicity = multiplicity;

        var res = try solve(opt);
        defer res.deinit(gpa);

        for (0..2) |k| {
            const s2 = zinq.determinant.stateSpinSquared(f64, res.C_ci, k, res.dets.items);

            try std.testing.expectApproxEqAbs(spin, s2, TOLERANCE);

            for (0..2) |l| {
                var overlap: f64 = 0;

                for (0..res.dets.items.len) |i| overlap += res.C_ci.at(i, k) * res.C_ci.at(i, l);

                try std.testing.expectApproxEqAbs(@as(f64, if (k == l) 1 else 0), overlap, TOLERANCE);
            }
        }
    }
}

// Selects the active orbitals of the start by their numbers. The numbers of the default space, two occupied and two empty orbitals around the gap, must give the default result in any order. Their order only relabels the active orbitals, to which the energy is invariant.
test "Selected Active Orbitals of Water Give the Default Result for the Default Numbers in Any Order (6-31G)" {
    var res = try solve(reference);
    defer res.deinit(gpa);

    for ([_][]const u32{ &.{ 4, 5, 6, 7 }, &.{ 7, 4, 6, 5 } }) |indices| {
        var opt = reference;

        opt.active_indices = indices;

        var selected = try solve(opt);
        defer selected.deinit(gpa);

        for (res.energy[0..2], selected.energy[0..2]) |e, a| try std.testing.expectApproxEqAbs(e, a, STATE_TOLERANCE);
    }
}

// Selects occupied orbitals other than the highest ones and fills all of them with electrons. Whichever occupied orbitals are active, the only determinant is that of Hartree-Fock as long as the remaining occupied orbitals become the core, so the energy must not change. An orbital that is lost or used twice when the orbitals are reordered would change it. The energy is already at its minimum here, while a selection with empty orbitals may start at a saddle point, from which rounding errors decide about the way.
test "Any Selection of Filled Active Orbitals of Water Gives the Hartree-Fock Energy (6-31G)" {
    for ([_][]const u32{ &.{1}, &.{3}, &.{ 1, 4 }, &.{ 5, 2 }, &.{ 3, 1, 4 } }) |indices| {
        var opt = reference;

        opt.active_orbitals, opt.active_indices, opt.nstate = .{ @intCast(indices.len), indices, 1 };

        opt.active_electrons = 2 * opt.active_orbitals;

        var res = try solve(opt);
        defer res.deinit(gpa);

        try std.testing.expectApproxEqAbs(res.hartree_fock.energy[0], res.energy[0], TOLERANCE);
    }
}

/// Returns the energies of two singlets with as many active electrons as active orbitals of C after the pair is rotated by the angle.
fn energiesIn(C: zinq.tensor.Matrix(f64), active: u32, pair: [2]usize, angle: f64) ![2]f64 {
    const opt = zinq.configuration_interaction.Options{
        .hartree_fock = reference.hartree_fock,
        .nstate = 2,
        .space = .{ .cas = .{ .active_electrons = active, .active_orbitals = active, .spin_penalty = 2 } },
    };

    var hf = try zinq.electronic_structure.run(f64, std.testing.io, reference.hartree_fock, false, gpa);

    hf.C_mo.copyFrom(C);

    for (0..C.nrow()) |mu| {
        const a, const b = .{ C.at(mu, pair[0]), C.at(mu, pair[1]) };

        hf.C_mo.ptr(mu, pair[0]).*, hf.C_mo.ptr(mu, pair[1]).* = .{ @cos(angle) * a - @sin(angle) * b, @sin(angle) * a + @cos(angle) * b };
    }

    var res = try zinq.configuration_interaction.solve(f64, std.testing.io, opt, hf, null, false, gpa);
    defer res.deinit(gpa);

    return res.energy[0..2].*;
}

/// Runs the CASSCF calculation of the input.
fn solve(opt: zinq.casscf.Options) !zinq.casscf.Result(f64) {
    return try zinq.electronic_structure.run(f64, std.testing.io, opt, false, gpa);
}
