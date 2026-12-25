//! Tests of the CI energies of all states: reference values, exact models, equivalent algorithms, and the variational principle.

const std = @import("std");
const zinq = @import("zinq");

const gpa = std.testing.allocator;

/// Largest accepted deviation in Eh of energies that are equal in exact arithmetic.
const TOLERANCE = 1e-11;

/// Largest accepted error in Eh of the energies with density fitting and with the COSX reference.
const FITTING_TOLERANCE = 1e-4;

/// Hydrogen molecule in angstrom.
const h2 = [_]zinq.molecular_system.Atom{
    // zig fmt: off
    .{ .element = "H", .coordinates = .{ 0.00, 0.00, 0.00 } },
    .{ .element = "H", .coordinates = .{ 0.00, 0.00, 0.74 } },
    // zig fmt: on
};

/// Water at the HF/STO-3G minimum in angstrom.
const water = [_]zinq.molecular_system.Atom{
    // zig fmt: off
    .{ .element = "O", .coordinates = .{ -0.04258450997111, -0.01476388998998, -0.01697828998848 } },
    .{ .element = "H", .coordinates = .{  0.65343267955670, -0.51640034964967,  0.47581993967720 } },
    .{ .element = "H", .coordinates = .{  0.38535181973857,  0.87626423940553, -0.06024164995913 } },
    // zig fmt: on
};

/// Tightly converged CI calculation of six states of water with single and double excitations from which the tested inputs are derived.
const reference = zinq.configuration_interaction.Options{
    .hartree_fock = .{ .system = .{ .atoms = &water }, .basis = "builtin:sto-3g", .threshold = 1e-12 },
    .nstate = 6,
};

// Compares the energies of water with excitations up to the second, third, and fourth level with numbers from a separate program, which has its own integral code and builds the Hamiltonian from creation and annihilation operators instead of the Slater-Condon rules. The six lowest states contain a threefold degenerate triplet and two singlets, so the excited states are checked as well. The number of determinants is compared with the count of the possible excitations of 10 electrons in 14 spin orbitals.
test "CISD, CISDT, and Full CI Energies of Six States of Water Match Independent Reference Values (STO-3G)" {
    const expected = [_][4]f64{
        .{ -75.01952908568722, -74.62241970416154, -74.56423838733045, -74.53225566176593 },
        .{ -75.01961687698331, -74.64527483977382, -74.58661379421196, -74.55639081784518 },
        .{ -75.02041047382831, -74.64656439923414, -74.58873446110671, -74.55774526220223 },
    };

    for ([_][]const u32{ &.{ 1, 2 }, &.{ 1, 2, 3 }, &.{ 1, 2, 3, 4 } }, [_]usize{ 311, 791, 1001 }, expected) |levels, count, energies| {
        var res = try solve(withLevels(reference, levels));
        defer res.deinit(gpa);

        try std.testing.expectEqual(count, res.dets.items.len);

        for ([_]usize{ 0, 1, 1, 1, 2, 3 }, res.energy[0..6]) |level, energy| {
            try std.testing.expectApproxEqAbs(energies[level], energy, TOLERANCE);
        }
    }
}

// Compares all six states of H2 in a minimal basis with formulas evaluated from the orbital integrals. Symmetry leaves only a 2 x 2 matrix, which mixes the two closed-shell determinants, and the open-shell determinants form a triplet and a singlet split by twice the exchange integral. The formulas do not use determinants, so the signs and factors of the matrix elements are confirmed without a stored number.
test "Full CI Energies of All Six States of H2 Equal the Closed Formulas of the Two-Orbital Model (STO-3G)" {
    var opt = reference;

    opt.hartree_fock.system = .{ .atoms = &h2 };

    var res = try solve(opt);
    defer res.deinit(gpa);

    const hf = res.hartree_fock;

    const e1, const e2 = .{ coreIntegral(hf, 0), coreIntegral(hf, 1) };

    const J11, const J22, const J12 = .{ repulsion(hf, 0, 0, 0, 0), repulsion(hf, 1, 1, 1, 1), repulsion(hf, 0, 0, 1, 1) };

    const K12, const VN = .{ repulsion(hf, 0, 1, 0, 1), hf.ints.sys.nrep() };

    const mean, const half = .{ e1 + e2 + 0.5 * (J11 + J22) + VN, 0.5 * (2 * e2 + J22 - 2 * e1 - J11) };

    const root = @sqrt(half * half + K12 * K12);

    const triplet = e1 + e2 + J12 - K12 + VN;

    const expected = [_]f64{ mean - root, triplet, triplet, triplet, triplet + 2 * K12, mean + root };

    for (expected, res.energy) |e, a| try std.testing.expectApproxEqAbs(e, a, TOLERANCE);
}

// Includes only single excitations and checks the ground state. The Brillouin theorem states that converged Hartree-Fock orbitals do not mix the reference with any single excitation, so the ground state must stay exactly the reference. Its coefficient must be one, and a wrong Fock-like sum in the elements of singly excited determinants would break this at once.
test "Ground State of Water with Single Excitations Only Is the Hartree-Fock State for RHF and GHF (6-31G)" {
    for ([_]bool{ false, true }) |generalized| {
        var opt = withLevels(reference, &.{1});

        opt.hartree_fock.basis, opt.hartree_fock.generalized = .{ "builtin:6-31g", if (generalized) .{} else null };

        var res = try solve(opt);
        defer res.deinit(gpa);

        try std.testing.expectApproxEqAbs(res.hartree_fock.energy[0], res.energy[0], TOLERANCE);

        try std.testing.expectApproxEqAbs(1, @abs(res.C_ci.at(0, 0)), TOLERANCE);
    }
}

// Solves closed-shell water with spin orbitals and with doubly occupied spatial orbitals. The occupied orbitals of both span the same space and the empty ones too, so all determinants of the chosen excitation levels span the same space as well, and all states must have equal energies.
test "Generalized CISD Energies of Six States of Closed-Shell Water Equal the Restricted Energies (STO-3G)" {
    var opt = reference;

    opt.hartree_fock.generalized = .{};

    try expectSameEnergies(reference, opt, TOLERANCE);
}

// Compares the spectra of H2 obtained from the closed-shell reference and from the triplet reference. Full CI contains all determinants, so the result depends only on the space spanned by the basis functions and not on the orbitals, although the orbitals and the reference determinants are completely different here. All 28 states are compared.
test "Full CI Spectrum of H2 Does Not Depend on the Singlet or Triplet Hartree-Fock Reference (6-31G)" {
    var singlet = reference;

    singlet.hartree_fock.system, singlet.hartree_fock.basis, singlet.nstate = .{ .{ .atoms = &h2 }, "builtin:6-31g", 28 };

    var triplet = singlet;

    triplet.hartree_fock.generalized, triplet.hartree_fock.multiplicity = .{ .{}, 3 };

    try expectSameEnergies(singlet, triplet, TOLERANCE);
}

// Adds excitation levels one after another and follows six states. Every smaller space is contained in the next one, so by the variational principle, in the form of the interlacing theorem, no state may rise. The ground state must also lie below the reference as soon as double excitations are present. A Hamiltonian that is not symmetric or changes with the size of the space would violate this.
test "No Energy of Six States of Water Rises When Excitation Levels Are Added (STO-3G)" {
    var previous = @as([6]f64, @splat(std.math.inf(f64)));

    for ([_][]const u32{ &.{1}, &.{ 1, 2 }, &.{ 1, 2, 3 }, &.{ 1, 2, 3, 4 } }) |levels| {
        var res = try solve(withLevels(reference, levels));
        defer res.deinit(gpa);

        for (&previous, res.energy[0..6]) |*p, energy| {
            try std.testing.expect(energy < p.* + TOLERANCE);

            p.* = energy;
        }

        if (levels.len > 1) try std.testing.expect(res.energy[0] < res.hartree_fock.energy[0] - 1e-2);
    }
}

// Places two helium atoms so far apart that they do not interact. Full CI must give exactly twice the energy of one atom. CISD cannot, because the simultaneous correlation of both atoms is a quadruple excitation, which it leaves out, so its energy must be higher. This well-known defect of truncated CI confirms that both the included and the omitted excitations are the right ones.
test "Full CI Energy of Two Distant Helium Atoms Is Twice That of One Atom but the CISD Energy Is Higher (6-31G)" {
    const helium = [_]zinq.molecular_system.Atom{
        // zig fmt: off
        .{ .element = "He", .coordinates = .{ 0.00, 0.00,  0.00 } },
        .{ .element = "He", .coordinates = .{ 0.00, 0.00, 50.00 } },
        // zig fmt: on
    };

    var atom = reference;

    atom.hartree_fock.system, atom.hartree_fock.basis, atom.nstate = .{ .{ .atoms = helium[0..1] }, "builtin:6-31g", 1 };

    var pair = atom;

    pair.hartree_fock.system = .{ .atoms = &helium };

    const separated = 2 * try energyOf(atom);

    try std.testing.expectApproxEqAbs(separated, try energyOf(withLevels(pair, &.{ 1, 2, 3, 4 })), TOLERANCE);

    try std.testing.expect(try energyOf(pair) > separated + 1e-5);
}

// Finds the lowest states with the iterative Davidson solver and with the complete diagonalization. Both solve the same eigenvalue problem, so the energies must agree. The states include the three degenerate components of a triplet, which an iterative solver easily misses, and the solver treats groups of determinants that do not interact separately, so also a wrong grouping would show up as a missing or additional state.
test "Davidson Energies of Six States of Water Equal the Dense Diagonalization for RHF and GHF (STO-3G)" {
    for ([_]bool{ false, true }) |generalized| {
        var dense = withLevels(reference, &.{ 1, 2, 3 });

        dense.hartree_fock.generalized = if (generalized) .{} else null;

        var iterative = dense;

        iterative.davidson = .{};

        try expectSameEnergies(dense, iterative, TOLERANCE);
    }
}

// Checks that the coefficient vectors of all calculated states are orthonormal. The eigenvectors of a symmetric matrix can always be chosen so, also within the degenerate components of a triplet, and the densities, gradients, and couplings of the states rely on it. Both ways to solve the eigenvalue problem are tested.
test "CI Vectors of Water Are Orthonormal for the Dense and the Davidson Solver (STO-3G)" {
    for ([_]bool{ false, true }) |iterative| {
        var opt = reference;

        opt.davidson = if (iterative) .{} else null;

        var res = try solve(opt);
        defer res.deinit(gpa);

        for (0..6) |k| for (0..6) |l| {
            var overlap: f64 = 0;

            for (0..res.dets.items.len) |i| overlap += res.C_ci.at(i, k) * res.C_ci.at(i, l);

            try std.testing.expectApproxEqAbs(@as(f64, if (k == l) 1 else 0), overlap, TOLERANCE);
        };
    }
}

// Compares the energies of six states with integrals expanded in an auxiliary basis set with the energies with exact four-center integrals. The fit is applied either to the CI only or also to the reference. The deviation must stay below the looser tolerance, and the integrals held by the result prove that the fitted ones were really used, because the energies alone are nearly equal by design.
test "Density-Fitted CISD Energies of Water Are Close to the Exact Energies for RHF and GHF (STO-3G)" {
    for ([_]bool{ false, true }) |generalized| for ([_]bool{ false, true }) |fitted_reference| {
        var exact = reference;

        exact.hartree_fock.generalized = if (generalized) .{} else null;

        var fitted = exact;

        fitted.aux_basis = "builtin:def2-universal-jkfit";

        if (fitted_reference) fitted.hartree_fock.aux_basis = fitted.aux_basis;

        try expectSameEnergies(exact, fitted, FITTING_TOLERANCE);

        var res = try solve(fitted);
        defer res.deinit(gpa);

        const ints = res.hartree_fock.ints;

        try std.testing.expectEqual([2]bool{ !fitted_reference, true }, [2]bool{ ints.g != null, ints.B != null });
    };
}

// Compares the CISD energies on a reference with numerically integrated exchange with the exact ones. The grid changes only the orbitals, and only slightly, while the CI uses exact integrals and depends weakly on the orbitals, so all states must stay close to the exact ones.
test "CISD Energies of Water on a COSX Reference Are Close to the Exact Energies (STO-3G)" {
    var opt = reference;

    opt.hartree_fock.cosx = .{ .grid = .{ .radial = 50, .angular = 110 } };

    try expectSameEnergies(reference, opt, FITTING_TOLERANCE);
}

// Computes the energies with one and with three threads for both solvers. The threads only divide the same operations among themselves, so a difference would reveal a race condition or contributions that are lost or counted twice.
test "CISD Energies of Water Are the Same with One and Three Threads (STO-3G)" {
    for ([_]bool{ false, true }) |iterative| {
        var single = reference;

        single.davidson = if (iterative) .{} else null;

        single.nthreads, single.hartree_fock.nthreads = .{ 1, 1 };

        var parallel = single;

        parallel.nthreads, parallel.hartree_fock.nthreads = .{ 3, 3 };

        try expectSameEnergies(single, parallel, TOLERANCE);
    }
}

// Moves water by a rotation about two axes and a translation and lists its atoms in a different order. The Hamiltonian contains only distances between particles and the order only permutes the basis functions, so the energy of no state can change.
test "CISD Energies of Water Do Not Change When It Is Rotated, Translated, and Its Atoms Are Reordered (STO-3G)" {
    var moved = [_]zinq.molecular_system.Atom{ water[2], water[0], water[1] };

    for (&moved) |*atom| {
        const x, const y, const z = atom.coordinates;

        const u, const v = .{ @cos(0.7) * x - @sin(0.7) * y, @sin(0.7) * x + @cos(0.7) * y };

        atom.coordinates = .{ u + 1.5, @cos(1.1) * v - @sin(1.1) * z - 2.5, @sin(1.1) * v + @cos(1.1) * z + 0.5 };
    }

    var opt = reference;

    opt.hartree_fock.system = .{ .atoms = &moved };

    try expectSameEnergies(reference, opt, TOLERANCE);
}

/// Returns the one-electron energy of the molecular orbital p, its expectation value of the core Hamiltonian.
fn coreIntegral(hf: zinq.hartree_fock.Result(f64), p: usize) f64 {
    var sum: f64 = 0;

    for (0..hf.C_mo.nrow()) |m| for (0..hf.C_mo.nrow()) |n| {
        sum += hf.C_mo.at(m, p) * hf.ints.H.?.at(m, n) * hf.C_mo.at(n, p);
    };

    return sum;
}

/// Returns the ground state energy of the input in Eh.
fn energyOf(opt: zinq.configuration_interaction.Options) !f64 {
    var res = try solve(opt);
    defer res.deinit(gpa);

    return res.energy[0];
}

/// Expects two inputs to give the same energies of all their requested states within the tolerance.
fn expectSameEnergies(expected: zinq.configuration_interaction.Options, actual: zinq.configuration_interaction.Options, tolerance: f64) !void {
    var res_expected, var res_actual = .{ try solve(expected), try solve(actual) };

    defer {
        res_expected.deinit(gpa);

        res_actual.deinit(gpa);
    }

    for (0..expected.nstate) |k| try std.testing.expectApproxEqAbs(res_expected.energy[k], res_actual.energy[k], tolerance);
}

/// Returns the repulsion (pq|rs) of the orbital products pq and rs from the stored integrals <pr|qs>, which list both electrons in turn.
fn repulsion(hf: zinq.hartree_fock.Result(f64), p: usize, q: usize, r: usize, s: usize) f64 {
    const C, const g = .{ hf.C_mo, hf.ints.g.? };

    var sum: f64 = 0;

    for (0..C.nrow()) |i| for (0..C.nrow()) |j| for (0..C.nrow()) |k| for (0..C.nrow()) |l| {
        sum += C.at(i, p) * C.at(j, q) * C.at(k, r) * C.at(l, s) * g.at(.{ i, k, j, l });
    };

    return sum;
}

/// Runs the CI calculation of the input.
fn solve(opt: zinq.configuration_interaction.Options) !zinq.configuration_interaction.Result(f64) {
    return try zinq.electronic_structure.run(f64, std.testing.io, opt, false, gpa);
}

/// Returns the input with other excitation levels.
fn withLevels(opt: zinq.configuration_interaction.Options, levels: []const u32) zinq.configuration_interaction.Options {
    var changed = opt;

    changed.space = .{ .excitations = .{ .levels = levels } };

    return changed;
}
