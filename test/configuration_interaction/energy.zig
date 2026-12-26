//! Tests of the CI energies of all states: reference values, exact models, equivalent algorithms, and the variational principle.

const std = @import("std");
const zinq = @import("zinq");

const gpa = std.testing.allocator;

const changed = @import("../support.zig").changed;
const energyOf = @import("../support.zig").energyOf;
const expectClose = @import("../support.zig").expectClose;
const h2 = @import("../molecules.zig").h2;
const helium_pair = @import("../molecules.zig").helium_pair;
const minimum_water = @import("../molecules.zig").minimum_water;
const moved = @import("../molecules.zig").moved;
const references = @import("../support.zig").references;
const reordered_water = @import("../molecules.zig").reordered_water;
const solve = @import("../support.zig").solve;

/// Largest accepted deviation in Eh of energies that are equal in exact arithmetic.
const TOLERANCE = 1e-11;

/// Largest accepted error in Eh of the energies with density fitting and with the COSX reference.
const FITTING_TOLERANCE = 1e-4;

/// Tightly converged CI calculation of six states of water with single and double excitations from which the tested inputs are derived.
const reference = zinq.configuration_interaction.Options{
    .hartree_fock = .{ .system = .{ .atoms = &minimum_water }, .basis = "builtin:sto-3g", .threshold = 1e-12 },
    .nstate = 6,
};

// The separate program uses creation and annihilation operators. The six states are a singlet, a triplet, and two singlets.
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

// Symmetry leaves a 2 x 2 matrix of the closed-shell determinants and a triplet and a singlet split by twice the exchange integral.
test "Full CI Energies of All Six States of H2 Equal the Closed Formulas of the Two-Orbital Model (STO-3G)" {
    var res = try solve(changed(reference, .{ .hartree_fock = .{ .system = .{ .atoms = &h2 } } }));
    defer res.deinit(gpa);

    const hf = res.hartree_fock;

    const e1, const e2 = .{ coreIntegral(hf, 0), coreIntegral(hf, 1) };

    const J11, const J22, const J12 = .{ repulsion(hf, 0, 0, 0, 0), repulsion(hf, 1, 1, 1, 1), repulsion(hf, 0, 0, 1, 1) };

    const K12, const VN = .{ repulsion(hf, 0, 1, 0, 1), hf.ints.sys.nrep() };

    const mean, const half = .{ e1 + e2 + 0.5 * (J11 + J22) + VN, 0.5 * (2 * e2 + J22 - 2 * e1 - J11) };

    const root = @sqrt(half * half + K12 * K12);

    const triplet = e1 + e2 + J12 - K12 + VN;

    const expected = [_]f64{ mean - root, triplet, triplet, triplet, triplet + 2 * K12, mean + root };

    try expectClose(&expected, res.energy, TOLERANCE);
}

// By the Brillouin theorem the reference does not mix with single excitations.
test "Ground State of Water with Single Excitations Only Is the Hartree-Fock State for RHF and GHF (6-31G)" {
    for (references) |generalized| {
        var opt = withLevels(reference, &.{1});

        opt.hartree_fock.basis, opt.hartree_fock.generalized = .{ "builtin:6-31g", generalized };

        var res = try solve(opt);
        defer res.deinit(gpa);

        try std.testing.expectApproxEqAbs(res.hartree_fock.energy[0], res.energy[0], TOLERANCE);

        try std.testing.expectApproxEqAbs(1, @abs(res.C_ci.at(0, 0)), TOLERANCE);
    }
}

// The orbitals of both references span the same space.
test "Generalized CISD Energies of Six States of Closed-Shell Water Equal the Restricted Energies (STO-3G)" {
    try expectSameEnergies(reference, changed(reference, .{ .hartree_fock = .{ .generalized = .{} } }), TOLERANCE);
}

// Full CI depends only on the space spanned by the basis functions, although the orbitals differ completely.
test "Full CI Spectrum of H2 Does Not Depend on the Singlet or Triplet Hartree-Fock Reference (6-31G)" {
    var singlet = reference;

    singlet.hartree_fock.system, singlet.hartree_fock.basis, singlet.nstate = .{ .{ .atoms = &h2 }, "builtin:6-31g", 28 };

    const triplet = changed(singlet, .{ .hartree_fock = .{ .generalized = .{}, .multiplicity = 3 } });

    try expectSameEnergies(singlet, triplet, TOLERANCE);
}

// By the interlacing theorem no state may rise when the space is extended.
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

// CISD leaves out the simultaneous correlation of both atoms, which is a quadruple excitation.
test "Full CI Energy of Two Distant Helium Atoms Is Twice That of One Atom but the CISD Energy Is Higher (6-31G)" {
    var atom = reference;

    atom.hartree_fock.system, atom.hartree_fock.basis, atom.nstate = .{ .{ .atoms = helium_pair[0..1] }, "builtin:6-31g", 1 };

    const pair = changed(atom, .{ .hartree_fock = .{ .system = .{ .atoms = &helium_pair } } });

    const separated = 2 * try energyOf(atom);

    try std.testing.expectApproxEqAbs(separated, try energyOf(withLevels(pair, &.{ 1, 2, 3, 4 })), TOLERANCE);

    try std.testing.expect(try energyOf(pair) > separated + 1e-5);
}

// An iterative solver easily misses components of the degenerate triplet.
test "Davidson Energies of Six States of Water Equal the Dense Diagonalization for RHF and GHF (STO-3G)" {
    for (references) |generalized| {
        const dense = changed(withLevels(reference, &.{ 1, 2, 3 }), .{ .hartree_fock = .{ .generalized = generalized } });

        try expectSameEnergies(dense, changed(dense, .{ .davidson = .{} }), TOLERANCE);
    }
}

// The densities, gradients, and couplings of the states rely on this, also within a degenerate triplet.
test "CI Vectors of Water Are Orthonormal for the Dense and the Davidson Solver (STO-3G)" {
    for ([_]bool{ false, true }) |iterative| {
        var res = try solve(changed(reference, .{ .davidson = if (iterative) .{} else null }));
        defer res.deinit(gpa);

        for (0..6) |k| for (0..6) |l| {
            var overlap: f64 = 0;

            for (0..res.dets.items.len) |i| overlap += res.C_ci.at(i, k) * res.C_ci.at(i, l);

            try std.testing.expectApproxEqAbs(@as(f64, if (k == l) 1 else 0), overlap, TOLERANCE);
        };
    }
}

// The fit is applied to the CI only or also to the reference, and the stored integrals prove that it was used.
test "Density-Fitted CISD Energies of Water Are Close to the Exact Energies for RHF and GHF (STO-3G)" {
    for (references) |generalized| for ([_]bool{ false, true }) |fitted_reference| {
        const exact = changed(reference, .{ .hartree_fock = .{ .generalized = generalized } });

        var fitted = changed(exact, .{ .aux_basis = "builtin:def2-universal-jkfit" });

        if (fitted_reference) fitted.hartree_fock.aux_basis = fitted.aux_basis;

        try expectSameEnergies(exact, fitted, FITTING_TOLERANCE);

        var res = try solve(fitted);
        defer res.deinit(gpa);

        const ints = res.hartree_fock.ints;

        try std.testing.expectEqual([2]bool{ !fitted_reference, true }, [2]bool{ ints.g != null, ints.B != null });
    };
}

// The grid changes only the orbitals, on which the CI energies depend weakly.
test "CISD Energies of Water on a COSX Reference Are Close to the Exact Energies (STO-3G)" {
    const opt = changed(reference, .{ .hartree_fock = .{ .cosx = .{ .grid = .{ .radial = 50, .angular = 110 } } } });

    try expectSameEnergies(reference, opt, FITTING_TOLERANCE);
}

// A difference would reveal a race condition or contributions that are lost or counted twice.
test "CISD Energies of Water Are the Same with One and Three Threads (STO-3G)" {
    for ([_]bool{ false, true }) |iterative| {
        var single = changed(reference, .{ .davidson = if (iterative) .{} else null });

        single.nthreads, single.hartree_fock.nthreads = .{ 1, 1 };

        try expectSameEnergies(single, changed(single, .{ .nthreads = 3, .hartree_fock = .{ .nthreads = 3 } }), TOLERANCE);
    }
}

// The Hamiltonian contains only distances, and the order of the atoms only permutes the basis functions.
test "CISD Energies of Water Do Not Change When It Is Rotated, Translated, and Its Atoms Are Reordered (STO-3G)" {
    const atoms = moved(reordered_water);

    try expectSameEnergies(reference, changed(reference, .{ .hartree_fock = .{ .system = .{ .atoms = &atoms } } }), TOLERANCE);
}

/// Returns the one-electron energy of the molecular orbital p, its expectation value of the core Hamiltonian.
fn coreIntegral(hf: zinq.hartree_fock.Result(f64), p: usize) f64 {
    var sum: f64 = 0;

    for (0..hf.C_mo.nrow()) |m| for (0..hf.C_mo.nrow()) |n| {
        sum += hf.C_mo.at(m, p) * hf.ints.H.?.at(m, n) * hf.C_mo.at(n, p);
    };

    return sum;
}

/// Expects two inputs to give the same energies of all their requested states within the tolerance.
fn expectSameEnergies(expected: zinq.configuration_interaction.Options, actual: zinq.configuration_interaction.Options, tolerance: f64) !void {
    var res_expected = try solve(expected);
    defer res_expected.deinit(gpa);

    var res_actual = try solve(actual);
    defer res_actual.deinit(gpa);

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

/// Returns the input with other excitation levels.
fn withLevels(opt: zinq.configuration_interaction.Options, levels: []const u32) zinq.configuration_interaction.Options {
    return changed(opt, .{ .space = .{ .excitations = .{ .levels = levels } } });
}
