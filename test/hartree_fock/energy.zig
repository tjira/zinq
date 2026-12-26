//! Tests of the Hartree-Fock energy: reference values, equivalent algorithms, and invariance to the description of the molecule.

const std = @import("std");
const zinq = @import("zinq");

const gpa = std.testing.allocator;

const changed = @import("../support.zig").changed;
const energyOf = @import("../support.zig").energyOf;
const expectError = @import("../support.zig").expectError;
const expectSameEnergy = @import("../support.zig").expectSameEnergy;
const helium_pair = @import("../molecules.zig").helium_pair;
const minimum_water = @import("../molecules.zig").minimum_water;
const moved = @import("../molecules.zig").moved;
const references = @import("../support.zig").references;
const reordered_water = @import("../molecules.zig").reordered_water;
const solve = @import("../support.zig").solve;
const withFitting = @import("../support.zig").withFitting;

/// Largest accepted deviation in Eh of energies that are equal in exact arithmetic.
const TOLERANCE = 1e-11;

/// Largest accepted error in Eh of the density-fitted and COSX energies.
const FITTING_TOLERANCE = 1e-4;

/// Tightly converged closed-shell calculation of water from which the tested inputs are derived.
const reference = zinq.hartree_fock.Options{
    .system = .{ .atoms = &minimum_water },
    .basis = "builtin:sto-3g",
    .threshold = 1e-12,
};

// The numbers are stored from Zinq and were reproduced by a separate program with its own integral code.
test "Restricted Energy of Water in STO-3G and cc-pVDZ Matches Stored Reference Values" {
    try std.testing.expectApproxEqAbs(-74.96590121729722, try energyOf(reference), TOLERANCE);

    const opt = changed(reference, .{ .basis = "builtin:cc-pvdz" });

    try std.testing.expectApproxEqAbs(-76.02312293998769, try energyOf(opt), TOLERANCE);
}

// The closed-shell ground state of water is stable, so the additional freedom does not lower the energy.
test "Generalized Energy of Closed-Shell Water Equals the Restricted Energy (STO-3G)" {
    try expectSameEnergy(reference, changed(reference, .{ .generalized = .{} }), TOLERANCE);
}

// The screening threshold is tied to the SCF threshold and lies far below the tolerance.
test "Integral-Direct Energy of Water Equals the In-Core Energy for RHF and GHF (6-31G)" {
    for (references) |generalized| {
        const in_core = changed(reference, .{ .basis = "builtin:6-31g", .generalized = generalized });

        try expectSameEnergy(in_core, changed(in_core, .{ .integral_direct = .{} }), TOLERANCE);
    }
}

// The auxiliary basis has errors of only tens of microhartrees per atom.
test "Density-Fitted Energy of Water Is Close to the Exact Energy for RHF and GHF (cc-pVDZ)" {
    for (references) |generalized| {
        const exact = changed(reference, .{ .basis = "builtin:cc-pvdz", .generalized = generalized });

        try expectSameEnergy(exact, withFitting(exact), FITTING_TOLERANCE);
    }
}

// The energies are nearly equal by design, so only the stored integrals prove which algorithm was used.
test "Four-Center Integrals Are Stored Only In-Core and the Fitted Ones Only with Density Fitting (STO-3G)" {
    const direct = changed(reference, .{ .integral_direct = .{} });

    const fitted = withFitting(reference);

    const expected = [_][2]bool{ .{ true, false }, .{ false, false }, .{ false, true } };

    for ([_]zinq.hartree_fock.Options{ reference, direct, fitted }, expected) |opt, stored| {
        var res = try solve(opt);
        defer res.deinit(gpa);

        try std.testing.expectEqual(stored, [2]bool{ res.ints.g != null, res.ints.B != null });
    }
}

// The only error is that of the quadrature, which vanishes for an infinite grid.
test "COSX Energy Error of Water Is Small and Decreases with a Finer Grid (STO-3G)" {
    const exact = try energyOf(reference);

    var opt = changed(reference, .{ .cosx = .{ .grid = .{ .radial = 15, .angular = 50 } } });

    const coarse = @abs(try energyOf(opt) - exact);

    opt.cosx = .{ .grid = .{ .radial = 50, .angular = 110 } };

    const fine = @abs(try energyOf(opt) - exact);

    try std.testing.expect(fine < coarse);

    try std.testing.expect(fine < FITTING_TOLERANCE);
}

// The guess determines only where the iterations begin.
test "Core and SAD Initial Guesses Converge to the Same Energy of Water for RHF and GHF (STO-3G)" {
    for (references) |generalized| {
        const sad = changed(reference, .{ .generalized = generalized });

        try expectSameEnergy(sad, changed(sad, .{ .guess = .core }), TOLERANCE);
    }
}

// The extrapolation has no effect at convergence, where the error vectors vanish.
test "SCF Without DIIS and with a Short DIIS History Converges to the Default Energy of Water (STO-3G)" {
    for ([_]?u32{ null, 0, 3 }) |diis| {
        try expectSameEnergy(reference, changed(reference, .{ .diis = diis, .iterations = 500 }), TOLERANCE);
    }
}

// A single electron does not interact with itself, so the core guess is the solution and the second iteration only confirms it.
test "Core Guess Is Exact for the Hydrogen Atom and Converges in 2 Iterations While SAD Does Not (cc-pVDZ)" {
    var opt = changed(reference, .{ .system = .{ .atoms = &.{.{ .element = "H", .coordinates = .{ 0, 0, 0 } }} } });

    opt.basis, opt.generalized, opt.multiplicity = .{ "builtin:cc-pvdz", .{}, 2 };

    opt.guess = .core;

    try std.testing.expectEqual(2, try iterationsOf(opt));

    opt.guess = .sad;

    try std.testing.expect(try iterationsOf(opt) > 2);
}

// Atomic densities already contain the shell structure and the screening of the atoms.
test "SAD Guess of Water Is Better Than the Core Guess and Converges Loosely in Fewer Iterations (6-31G)" {
    const sad = changed(reference, .{ .basis = "builtin:6-31g", .threshold = 1e-4, .guess = .sad });

    const core = changed(reference, .{ .basis = "builtin:6-31g", .threshold = 1e-4, .guess = .core });

    try std.testing.expect(try iterationsOf(sad) < try iterationsOf(core));
}

// The converged energy does not depend on DIIS, so only the number of iterations shows that it works.
test "DIIS More Than Halves the Number of SCF Iterations of Water (STO-3G)" {
    const plain = changed(reference, .{ .diis = null, .iterations = 500 });

    try std.testing.expect(2 * try iterationsOf(reference) < try iterationsOf(plain));
}

// A difference would reveal a race condition or integrals that are lost or counted twice.
test "Integral-Direct Energy of Water Is the Same with One and Three Threads (STO-3G)" {
    for ([_]u32{ 1, 3 }) |nthreads| {
        try expectSameEnergy(reference, changed(reference, .{ .nthreads = nthreads, .integral_direct = .{} }), TOLERANCE);
    }
}

// The d functions also check the relative normalization of the functions within a shell.
test "Energy of Water Does Not Change When the Molecule Is Rotated and Translated (cc-pVDZ)" {
    const atoms = moved(minimum_water);

    const opt = changed(reference, .{ .system = .{ .atoms = &atoms }, .basis = "builtin:cc-pvdz" });

    try expectSameEnergy(changed(reference, .{ .basis = opt.basis }), opt, TOLERANCE);
}

// The order of the atoms only permutes the basis functions.
test "Energy of Water Does Not Change When Its Atoms Are Reordered (STO-3G)" {
    const opt = changed(reference, .{ .system = .{ .atoms = &reordered_water } });

    try expectSameEnergy(reference, opt, TOLERANCE);
}

// The restricted determinant of closed-shell fragments is size consistent.
test "Energy of Two Helium Atoms 50 Angstrom Apart Equals Twice the Energy of One Atom (STO-3G)" {
    const single = changed(reference, .{ .system = .{ .atoms = helium_pair[0..1] } });

    const pair = changed(reference, .{ .system = .{ .atoms = &helium_pair } });

    try std.testing.expectApproxEqAbs(2 * try energyOf(single), try energyOf(pair), TOLERANCE);
}

// An unconverged energy must not be returned as a result.
test "SCF Stopped After 2 Iterations Returns the Convergence Error with Its Message" {
    const opt = changed(reference, .{ .iterations = 2 });

    try expectError(error.ScfDidNotConverge, "SELF CONSISTENT FIELD DID NOT CONVERGE WITHIN 2 ITERATIONS", solve, .{opt});
}

/// Returns the number of SCF iterations needed to converge the input.
fn iterationsOf(opt: zinq.hartree_fock.Options) !usize {
    var res = try solve(opt);
    defer res.deinit(gpa);

    return res.iterations;
}
