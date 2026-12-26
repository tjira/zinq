//! Tests of the spin of CI states: the eigenvalues of S^2, the degenerate components of multiplets, and the penalty selecting them.

const std = @import("std");
const zinq = @import("zinq");

const gpa = std.testing.allocator;

const changed = @import("../support.zig").changed;
const expectClose = @import("../support.zig").expectClose;
const solve = @import("../support.zig").solve;
const water = @import("../molecules.zig").minimum_water;

/// Largest accepted deviation of energies in Eh and of spin expectation values that are equal in exact arithmetic.
const TOLERANCE = 1e-11;

/// Tightly converged CISD calculation of twelve states of water without any selection of the spin.
const reference = zinq.configuration_interaction.Options{
    .hartree_fock = .{ .system = .{ .atoms = &water }, .basis = "builtin:sto-3g", .threshold = 1e-12 },
    .nstate = 12,
};

// Each state has <S^2> = S(S+1), and every triplet appears once for each projection of its spin.
test "CISD States of Water Are Pure Singlets and Threefold Degenerate Triplets (STO-3G)" {
    var res = try solve(reference);
    defer res.deinit(gpa);

    var k: usize = 0;

    var counts = [_]usize{ 0, 0 };

    while (k < 10) {
        const triplet = res.spinSquared(k) > 1;

        counts[@intFromBool(triplet)] += 1;

        for (k..k + @as(usize, if (triplet) 3 else 1)) |l| {
            try std.testing.expectApproxEqAbs(@as(f64, if (triplet) 2 else 0), res.spinSquared(l), TOLERANCE);

            try std.testing.expectApproxEqAbs(res.energy[k], res.energy[l], TOLERANCE);
        }

        k += if (triplet) 3 else 1;
    }

    try std.testing.expect(counts[0] >= 2 and counts[1] >= 2);
}

// The penalty shifts only states of another spin and is not contained in the reported energies.
test "Spin Penalty Selects the Singlets and Triplets of Water Without Changing Their Energies (STO-3G)" {
    var res = try solve(reference);
    defer res.deinit(gpa);

    for ([_]u32{ 1, 3 }, [_]f64{ 0, 2 }, [_]usize{ 1, 3 }) |multiplicity, spin, degeneracy| {
        var opt = changed(reference, .{ .nstate = 2 });

        opt.space.excitations.multiplicity, opt.space.excitations.spin_penalty = .{ multiplicity, 2 };

        var selected = try solve(opt);
        defer selected.deinit(gpa);

        var found: usize = 0;

        for (0..res.energy.len) |k| if (@abs(res.spinSquared(k) - spin) < 1e-6) {
            if (found == 2 * degeneracy) break;

            try std.testing.expectApproxEqAbs(res.energy[k], selected.energy[found / degeneracy], TOLERANCE);

            found += 1;
        };

        try std.testing.expectEqual(2 * degeneracy, found);

        for (0..2) |k| try std.testing.expectApproxEqAbs(spin, selected.spinSquared(k), TOLERANCE);
    }
}

// The energy of a pure singlet contains no penalty.
test "Singlet Energies of Water Do Not Depend on the Size of the Spin Penalty or on the Solver (STO-3G)" {
    var opt = changed(reference, .{ .nstate = 3, .space = .{ .excitations = .{ .spin_penalty = 2 } } });

    var res = try solve(opt);
    defer res.deinit(gpa);

    for ([_]f64{ 1, 2, 10 }) |penalty| for ([_]bool{ false, true }) |iterative| {
        opt.space.excitations.spin_penalty, opt.davidson = .{ penalty, if (iterative) .{} else null };

        var other = try solve(opt);
        defer other.deinit(gpa);

        try expectClose(res.energy[0..3], other.energy[0..3], TOLERANCE);
    };
}

// The triplet space also contains a quintet, whose component with Ms = 2 is the only determinant of the quintet space.
test "Quintet of Water Has the Same Energy in the Active Spaces of Triplet and Quintet Determinants (STO-3G)" {
    const triplet = changed(reference, .{ .space = .{ .cas = .{ .active_electrons = 4, .active_orbitals = 4, .multiplicity = 3 } } });

    var res_triplet = try solve(triplet);
    defer res_triplet.deinit(gpa);

    var res_quintet = try solve(changed(triplet, .{ .nstate = 1, .space = .{ .cas = .{ .multiplicity = 5 } } }));
    defer res_quintet.deinit(gpa);

    try std.testing.expectEqual(1, res_quintet.dets.items.len);

    try std.testing.expectApproxEqAbs(6, res_quintet.spinSquared(0), TOLERANCE);

    for (0..res_triplet.energy.len) |k| if (res_triplet.spinSquared(k) > 5) {
        try std.testing.expectApproxEqAbs(6, res_triplet.spinSquared(k), TOLERANCE);

        return try std.testing.expectApproxEqAbs(res_quintet.energy[0], res_triplet.energy[k], TOLERANCE);
    };

    return error.QuintetNotFound;
}
