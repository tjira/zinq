//! Tests of the optimized CASSCF orbitals: orthonormality, stationarity of the averaged energy, spin, and the choice of active orbitals.

const std = @import("std");
const zinq = @import("zinq");

const gpa = std.testing.allocator;

const changed = @import("../support.zig").changed;
const expectClose = @import("../support.zig").expectClose;
const rotateOrbitals = @import("../support.zig").rotateOrbitals;
const solve = @import("../support.zig").solve;
const water = @import("../molecules.zig").minimum_water;

/// Largest accepted deviation of energies in Eh, overlaps, and spins that are equal in exact arithmetic.
const TOLERANCE = 1e-11;

/// Largest accepted derivative in Eh/rad of the averaged energy with respect to an orbital rotation, limited by the finite differences.
const STATIONARY_TOLERANCE = 1e-8;

/// Largest accepted deviation in Eh of a single state in an average, whose energy depends on the convergence of the orbitals.
const STATE_TOLERANCE = 1e-9;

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

// The orbitals are changed only by orthogonal rotations.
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

// The CASSCF energies are by definition the CI energies in the optimized orbitals.
test "CASCI in the Optimized Orbitals of Water Reproduces the CASSCF Energies (6-31G)" {
    var res = try solve(reference);
    defer res.deinit(gpa);

    const energies = try energiesIn(res.C_mo, 4, .{ 0, 1 }, 0);

    try expectClose(res.energy[0..2], &energies, TOLERANCE);
}

// The slope of the averaged energy comes from CI calculations that never use the orbital gradient.
test "Averaged Energy of Two Singlets of Water Is a Minimum with Respect to All Orbital Rotations (6-31G)" {
    const angle = 1e-3;

    var res = try solve(changed(reference, .{ .active_electrons = 2, .active_orbitals = 2 }));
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

// The penalty leaves only states of the requested spin, for which <S^2> = S(S+1).
test "Averaged CASSCF States of Water Are Orthonormal and Have the Requested Spin (6-31G)" {
    for ([_]u32{ 1, 3 }, [_]f64{ 0, 2 }) |multiplicity, spin| {
        var res = try solve(changed(reference, .{ .multiplicity = multiplicity }));
        defer res.deinit(gpa);

        for (0..2) |k| {
            try std.testing.expectApproxEqAbs(spin, res.spinSquared(k), TOLERANCE);

            for (0..2) |l| {
                var overlap: f64 = 0;

                for (0..res.dets.items.len) |i| overlap += res.C_ci.at(i, k) * res.C_ci.at(i, l);

                try std.testing.expectApproxEqAbs(@as(f64, if (k == l) 1 else 0), overlap, TOLERANCE);
            }
        }
    }
}

// The order of the numbers only relabels the active orbitals.
test "Selected Active Orbitals of Water Give the Default Result for the Default Numbers in Any Order (6-31G)" {
    var res = try solve(reference);
    defer res.deinit(gpa);

    for ([_][]const u32{ &.{ 4, 5, 6, 7 }, &.{ 7, 4, 6, 5 } }) |indices| {
        var selected = try solve(changed(reference, .{ .active_indices = indices }));
        defer selected.deinit(gpa);

        try expectClose(res.energy[0..2], selected.energy[0..2], STATE_TOLERANCE);
    }
}

// The only determinant is that of Hartree-Fock unless an orbital is lost or used twice when they are reordered.
test "Any Selection of Filled Active Orbitals of Water Gives the Hartree-Fock Energy (6-31G)" {
    for ([_][]const u32{ &.{1}, &.{3}, &.{ 1, 4 }, &.{ 5, 2 }, &.{ 3, 1, 4 } }) |indices| {
        var opt = changed(reference, .{ .active_orbitals = @as(u32, @intCast(indices.len)), .active_indices = indices, .nstate = 1 });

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

    var hf = try solve(reference.hartree_fock);

    hf.C_mo.copyFrom(C);

    rotateOrbitals(&hf.C_mo, pair, angle);

    var res = try zinq.configuration_interaction.solve(f64, std.testing.io, opt, hf, null, false, gpa);
    defer res.deinit(gpa);

    return res.energy[0..2].*;
}
