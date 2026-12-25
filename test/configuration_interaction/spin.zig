//! Tests of the spin of CI states: the eigenvalues of S^2, the degenerate components of multiplets, and the penalty selecting them.

const std = @import("std");
const zinq = @import("zinq");

const gpa = std.testing.allocator;

/// Largest accepted deviation of energies in Eh and of spin expectation values that are equal in exact arithmetic.
const TOLERANCE = 1e-11;

/// Water at the HF/STO-3G minimum in angstrom.
const water = [_]zinq.molecular_system.Atom{
    // zig fmt: off
    .{ .element = "O", .coordinates = .{ -0.04258450997111, -0.01476388998998, -0.01697828998848 } },
    .{ .element = "H", .coordinates = .{  0.65343267955670, -0.51640034964967,  0.47581993967720 } },
    .{ .element = "H", .coordinates = .{  0.38535181973857,  0.87626423940553, -0.06024164995913 } },
    // zig fmt: on
};

/// Tightly converged CISD calculation of twelve states of water without any selection of the spin.
const reference = zinq.configuration_interaction.Options{
    .hartree_fock = .{ .system = .{ .atoms = &water }, .basis = "builtin:sto-3g", .threshold = 1e-12 },
    .nstate = 12,
};

// Calculates <S^2> of the lowest states of water. The Hamiltonian does not depend on the spin, so each state has a definite total spin S and <S^2> = S(S+1), which is 0 for singlets and 2 for triplets. Every triplet must appear three times with the same energy, once for each projection of its spin, and every singlet once.
test "CISD States of Water Are Pure Singlets and Threefold Degenerate Triplets (STO-3G)" {
    var res = try solve(reference);
    defer res.deinit(gpa);

    var k: usize = 0;

    var counts = [_]usize{ 0, 0 };

    while (k < 10) {
        const triplet = spinOf(res, k) > 1;

        counts[@intFromBool(triplet)] += 1;

        for (k..k + @as(usize, if (triplet) 3 else 1)) |l| {
            try std.testing.expectApproxEqAbs(@as(f64, if (triplet) 2 else 0), spinOf(res, l), TOLERANCE);

            try std.testing.expectApproxEqAbs(res.energy[k], res.energy[l], TOLERANCE);
        }

        k += if (triplet) 3 else 1;
    }

    try std.testing.expect(counts[0] >= 2 and counts[1] >= 2);
}

// Selects singlets and then triplets with the spin penalty and compares them with the states of the same spin found without it. The penalty shifts only states of another spin, and the reported energies do not contain it, so the selected states must keep their energies and no state may be skipped. The triplets are described by the component with two more alpha than beta electrons, whose energy equals that of the other components.
test "Spin Penalty Selects the Singlets and Triplets of Water Without Changing Their Energies (STO-3G)" {
    var res = try solve(reference);
    defer res.deinit(gpa);

    for ([_]u32{ 1, 3 }, [_]f64{ 0, 2 }, [_]usize{ 1, 3 }) |multiplicity, spin, degeneracy| {
        var opt = reference;

        opt.nstate = 2;

        opt.space.excitations.multiplicity, opt.space.excitations.spin_penalty = .{ multiplicity, 2 };

        var selected = try solve(opt);
        defer selected.deinit(gpa);

        var found: usize = 0;

        for (0..res.energy.len) |k| if (@abs(spinOf(res, k) - spin) < 1e-6) {
            if (found == 2 * degeneracy) break;

            try std.testing.expectApproxEqAbs(res.energy[k], selected.energy[found / degeneracy], TOLERANCE);

            found += 1;
        };

        try std.testing.expectEqual(2 * degeneracy, found);

        for (0..2) |k| try std.testing.expectApproxEqAbs(spin, spinOf(selected, k), TOLERANCE);
    }
}

// Changes the strength of the spin penalty and compares the dense with the Davidson solver. The energy of a pure singlet contains no penalty, so its size only moves the unwanted states and must not appear in the results, whichever solver removes it from the energies.
test "Singlet Energies of Water Do Not Depend on the Size of the Spin Penalty or on the Solver (STO-3G)" {
    var opt = reference;

    opt.nstate, opt.space.excitations.spin_penalty = .{ 3, 2 };

    var res = try solve(opt);
    defer res.deinit(gpa);

    for ([_]f64{ 1, 2, 10 }) |penalty| for ([_]bool{ false, true }) |iterative| {
        opt.space.excitations.spin_penalty, opt.davidson = .{ penalty, if (iterative) .{} else null };

        var other = try solve(opt);
        defer other.deinit(gpa);

        for (res.energy[0..3], other.energy[0..3]) |e, a| try std.testing.expectApproxEqAbs(e, a, TOLERANCE);
    };
}

// Solves the active space with two unpaired alpha electrons and with four. The determinants of a triplet space have the projection Ms = 1, so it contains a quintet as well, whose component with Ms = 2 is the only determinant of the quintet space. Both must have the same energy and <S^2> = 6, although the first is a mixture of determinants and the second a single one.
test "Quintet of Water Has the Same Energy in the Active Spaces of Triplet and Quintet Determinants (STO-3G)" {
    var triplet, var quintet = .{ reference, reference };

    triplet.space = .{ .cas = .{ .active_electrons = 4, .active_orbitals = 4, .multiplicity = 3 } };
    quintet.space = .{ .cas = .{ .active_electrons = 4, .active_orbitals = 4, .multiplicity = 5 } };

    quintet.nstate = 1;

    var res_triplet, var res_quintet = .{ try solve(triplet), try solve(quintet) };

    defer {
        res_triplet.deinit(gpa);

        res_quintet.deinit(gpa);
    }

    try std.testing.expectEqual(1, res_quintet.dets.items.len);

    try std.testing.expectApproxEqAbs(6, spinOf(res_quintet, 0), TOLERANCE);

    for (0..res_triplet.energy.len) |k| if (spinOf(res_triplet, k) > 5) {
        try std.testing.expectApproxEqAbs(6, spinOf(res_triplet, k), TOLERANCE);

        return try std.testing.expectApproxEqAbs(res_quintet.energy[0], res_triplet.energy[k], TOLERANCE);
    };

    return error.QuintetNotFound;
}

/// Runs the CI calculation of the input.
fn solve(opt: zinq.configuration_interaction.Options) !zinq.configuration_interaction.Result(f64) {
    return try zinq.electronic_structure.run(f64, std.testing.io, opt, false, gpa);
}

/// Returns the expectation value of S^2 of the state.
fn spinOf(res: zinq.configuration_interaction.Result(f64), state: usize) f64 {
    return zinq.determinant.stateSpinSquared(f64, res.C_ci, state, res.dets.items);
}
