//! Tests of the Hartree-Fock energy: reference values, equivalent algorithms, and invariance to the description of the molecule.

const std = @import("std");
const zinq = @import("zinq");

const gpa = std.testing.allocator;

/// Largest accepted deviation in Eh of energies that are equal in exact arithmetic.
const TOLERANCE = 1e-10;

/// Largest accepted error in Eh of the density-fitted and COSX energies.
const FITTING_TOLERANCE = 5e-5;

/// Water at the HF/STO-3G minimum in angstrom.
const water = [_]zinq.molecular_system.Atom{
    // zig fmt: off
    .{ .element = "O", .coordinates = .{ -0.04258450997111, -0.01476388998998, -0.01697828998848 } },
    .{ .element = "H", .coordinates = .{  0.65343267955670, -0.51640034964967,  0.47581993967720 } },
    .{ .element = "H", .coordinates = .{  0.38535181973857,  0.87626423940553, -0.06024164995913 } },
    // zig fmt: on
};

/// Tightly converged closed-shell calculation of water from which the tested inputs are derived.
const reference = zinq.hartree_fock.Options{ .system = .{ .atoms = &water }, .basis = "builtin:sto-3g", .threshold = 1e-12 };

// Compares the total energies of water in a minimal basis and in a basis with d functions with numbers stored from Zinq, which a separate Hartree-Fock program with its own integral code reproduced. The converged ground-state energy is a unique number for a given geometry and basis and does not depend on the program, so any deviation means that the integrals, the basis sets, the unit conversion, or the SCF changed.
test "Restricted Energy of Water in STO-3G and cc-pVDZ Matches Stored Reference Values" {
    try std.testing.expectApproxEqAbs(-74.96590121729722, try energyOf(reference), TOLERANCE);

    var opt = reference;

    opt.basis = "builtin:cc-pvdz";

    try std.testing.expectApproxEqAbs(-76.02312293998769, try energyOf(opt), TOLERANCE);
}

// Solves closed-shell water with spin orbitals and with doubly occupied spatial orbitals. The restricted determinant is a special case of the generalized one with equal alpha and beta orbitals, and because water near its equilibrium has a stable closed-shell ground state, the additional freedom does not lower the energy and both methods must end in the same determinant.
test "Generalized Energy of Closed-Shell Water Equals the Restricted Energy (STO-3G)" {
    var opt = reference;

    opt.generalized = .{};

    try expectSameEnergy(reference, opt, TOLERANCE);
}

// Compares the Fock matrix built from integrals recomputed in every iteration with the one built from integrals stored in memory. Both evaluate the same sums over the same integrals, and the direct algorithm skips only the contributions below the screening threshold, which is tied to the SCF threshold and thus far below the tolerance, so the energies must agree for both the restricted and the generalized build.
test "Integral-Direct Energy of Water Equals the In-Core Energy for RHF and GHF (6-31G)" {
    for ([_]bool{ false, true }) |generalized| {
        var in_core = reference;

        in_core.basis, in_core.generalized = .{ "builtin:6-31g", if (generalized) .{} else null };

        var direct = in_core;

        direct.integral_direct = .{};

        try expectSameEnergy(in_core, direct, TOLERANCE);
    }
}

// Compares the energy with integrals expanded in an auxiliary basis with the energy with exact four-center integrals. Density fitting is an approximation, so the energies are not equal, but the auxiliary basis is designed to fit Coulomb and exchange contributions with errors of only tens of microhartrees per atom, so the deviation must stay below the looser fitting tolerance.
test "Density-Fitted Energy of Water Is Close to the Exact Energy for RHF and GHF (cc-pVDZ)" {
    for ([_]bool{ false, true }) |generalized| {
        var exact = reference;

        exact.basis, exact.generalized = .{ "builtin:cc-pvdz", if (generalized) .{} else null };

        var fitted = exact;

        fitted.aux_basis = "builtin:def2-universal-jkfit";

        try expectSameEnergy(exact, fitted, FITTING_TOLERANCE);
    }
}

// Checks which integrals the result holds for the in-core, integral-direct, and density-fitted algorithms. The energies of these algorithms are nearly equal by design, so an ignored option would pass every energy comparison unnoticed, but only the in-core algorithm needs the four-center integrals and only density fitting needs the fitted three-center ones, so their presence proves which algorithm was really used.
test "Four-Center Integrals Are Stored Only In-Core and the Fitted Ones Only with Density Fitting (STO-3G)" {
    var direct, var fitted = .{ reference, reference };

    direct.integral_direct, fitted.aux_basis = .{ .{}, "builtin:def2-universal-jkfit" };

    const expected = [_][2]bool{ .{ true, false }, .{ false, false }, .{ false, true } };

    for ([_]zinq.hartree_fock.Options{ reference, direct, fitted }, expected) |opt, stored| {
        var res = try zinq.electronic_structure.run(f64, std.testing.io, opt, false, gpa);
        defer res.deinit(gpa);

        try std.testing.expectEqual(stored, [2]bool{ res.ints.g != null, res.ints.B != null });
    }
}

// Compares the energy with exchange integrated numerically on a grid with the exact energy for a coarse and a fine grid. The only error of the method in a given basis is that of the quadrature, which vanishes in the limit of an infinite grid, so the finer grid must give the smaller error and the error must already be small on a grid of the default size.
test "COSX Energy Error of Water Is Small and Decreases with a Finer Grid (STO-3G)" {
    const exact = try energyOf(reference);

    var opt = reference;

    opt.cosx = .{ .grid = .{ .radial = 15, .angular = 50 } };

    const coarse = @abs(try energyOf(opt) - exact);

    opt.cosx = .{ .grid = .{ .radial = 50, .angular = 110 } };

    const fine = @abs(try energyOf(opt) - exact);

    try std.testing.expect(fine < coarse);

    try std.testing.expect(fine < FITTING_TOLERANCE);
}

// Starts the SCF from two different initial densities. The guess determines only where the iterations begin, while the converged energy is a property of the stationary point, and for water both guesses lie in the region from which the iterations lead to the same ground state, so the final energies must be equal.
test "Core and SAD Initial Guesses Converge to the Same Energy of Water for RHF and GHF (STO-3G)" {
    for ([_]bool{ false, true }) |generalized| {
        var sad = reference;

        sad.generalized = if (generalized) .{} else null;

        var core = sad;

        core.guess = .core;

        try expectSameEnergy(sad, core, TOLERANCE);
    }
}

// Solves water without convergence acceleration, given both as no DIIS and as a DIIS of zero size, and with a history of only 3 Fock matrices. DIIS extrapolates the Fock matrix along the way, but at convergence the error vectors vanish and the extrapolation has no effect, so the solution cannot depend on whether or how it is used.
test "SCF Without DIIS and with a Short DIIS History Converges to the Default Energy of Water (STO-3G)" {
    for ([_]?u32{ null, 0, 3 }) |diis| {
        var opt = reference;

        opt.diis, opt.iterations = .{ diis, 500 };

        try expectSameEnergy(reference, opt, TOLERANCE);
    }
}

// Limits the SCF of a hydrogen atom to 2 iterations for both initial guesses. A single electron does not interact with itself because its Coulomb and exchange energies cancel, so the lowest orbital of the core Hamiltonian is already the solution and the second iteration only confirms it. The SAD guess comes from a minimal basis and is not exact in the larger one, so it needs more iterations, which proves that the guess option is respected although both guesses lead to the same energy.
test "Core Guess Is Exact for the Hydrogen Atom and Converges in 2 Iterations While SAD Does Not (cc-pVDZ)" {
    var buffer: [256]u8 = undefined;

    var writer = std.Io.Writer.fixed(&buffer);

    zinq.read_write.log_capture = &writer;
    defer zinq.read_write.log_capture = null;

    var opt = reference;

    opt.system = .{ .atoms = &.{.{ .element = "H", .coordinates = .{ 0, 0, 0 } }} };

    opt.basis, opt.generalized, opt.multiplicity = .{ "builtin:cc-pvdz", .{}, 2 };

    opt.guess, opt.iterations = .{ .core, 2 };

    _ = try energyOf(opt);

    opt.guess = .sad;

    try std.testing.expectError(error.ScfDidNotConverge, energyOf(opt));
}

// Limits a loosely converged SCF to a number of iterations that suffices for the superposition of atomic densities but not for the core guess. The core Hamiltonian ignores the repulsion of the electrons and gives a density too contracted around the oxygen, while atomic densities already contain the shell structure and screening of the atoms, so the SAD guess starts closer to the solution. A wrongly built or scaled SAD density loses this advantage and fails.
test "SAD Guess of Water Is Better Than the Core Guess and Converges Loosely in Fewer Iterations (6-31G)" {
    var buffer: [256]u8 = undefined;

    var writer = std.Io.Writer.fixed(&buffer);

    zinq.read_write.log_capture = &writer;
    defer zinq.read_write.log_capture = null;

    var opt = reference;

    opt.basis, opt.threshold, opt.iterations = .{ "builtin:6-31g", 1e-4, 7 };

    _ = try energyOf(opt);

    opt.guess = .core;

    try std.testing.expectError(error.ScfDidNotConverge, energyOf(opt));
}

// Limits the SCF to a number of iterations that lies between those needed with and without DIIS. Plain iterations reduce the error only by a roughly constant factor each, while DIIS combines the previous Fock matrices to minimize the error and converges much faster, so only the accelerated SCF finishes in time. The converged energy does not depend on DIIS, therefore only the number of iterations can show that it works.
test "SCF of Water Converges Within 18 Iterations with DIIS but Not Without It (STO-3G)" {
    var buffer: [256]u8 = undefined;

    var writer = std.Io.Writer.fixed(&buffer);

    zinq.read_write.log_capture = &writer;
    defer zinq.read_write.log_capture = null;

    var opt = reference;

    opt.iterations = 18;

    _ = try energyOf(opt);

    opt.diis = null;

    try std.testing.expectError(error.ScfDidNotConverge, energyOf(opt));
}

// Computes the integral-direct energy with one and with three threads and compares both with the in-core energy. The threads only divide the same integrals among themselves and add their partial Fock matrices, and a sum does not depend on how it is divided apart from round-off, so a difference would reveal a race condition or integrals that are lost or counted twice.
test "Integral-Direct Energy of Water Is the Same with One and Three Threads (STO-3G)" {
    for ([_]u32{ 1, 3 }) |nthreads| {
        var opt = reference;

        opt.nthreads, opt.integral_direct = .{ nthreads, .{} };

        try expectSameEnergy(reference, opt, TOLERANCE);
    }
}

// Moves water by a rotation about two axes and a translation. The Hamiltonian contains only distances between particles, and the basis functions move with the atoms while every complete shell of p or d functions spans the same space after a rotation, so the energy must stay the same. The basis with d functions also checks the relative normalization of the functions within a shell.
test "Energy of Water Does Not Change When the Molecule Is Rotated and Translated (cc-pVDZ)" {
    var moved = water;

    for (&moved, water) |*atom, original| {
        const x, const y, const z = original.coordinates;

        const u, const v = .{ @cos(0.7) * x - @sin(0.7) * y, @sin(0.7) * x + @cos(0.7) * y };

        atom.coordinates = .{ u + 1.5, @cos(1.1) * v - @sin(1.1) * z - 2.5, @sin(1.1) * v + @cos(1.1) * z + 0.5 };
    }

    var opt = reference;

    opt.system, opt.basis = .{ .{ .atoms = &moved }, "builtin:cc-pvdz" };

    var original = reference;

    original.basis = opt.basis;

    try expectSameEnergy(original, opt, TOLERANCE);
}

// Lists the same atoms in a different order. The order only permutes the basis functions, and thus the rows and columns of all matrices, which cannot change the energy, so a difference would reveal an error in the assignment of basis functions, charges, or coordinates to atoms.
test "Energy of Water Does Not Change When Its Atoms Are Reordered (STO-3G)" {
    var opt = reference;

    opt.system = .{ .atoms = &.{ water[2], water[0], water[1] } };

    try expectSameEnergy(reference, opt, TOLERANCE);
}

// Compares two distant helium atoms with one atom. At this distance the overlap of the atoms is zero and the electrostatic interactions of the neutral spherical atoms cancel, and the restricted determinant of closed-shell fragments is size consistent, so the total energy must be the sum of the energies of the fragments.
test "Energy of Two Helium Atoms 50 Angstrom Apart Equals Twice the Energy of One Atom (STO-3G)" {
    const near = [_]zinq.molecular_system.Atom{
        // zig fmt: off
        .{ .element = "He", .coordinates = .{ 0.00, 0.00,  0.00 } },
        .{ .element = "He", .coordinates = .{ 0.00, 0.00, 50.00 } },
        // zig fmt: on
    };

    var single, var pair = .{ reference, reference };

    single.system, pair.system = .{ .{ .atoms = near[0..1] }, .{ .atoms = &near } };

    try std.testing.expectApproxEqAbs(2 * try energyOf(single), try energyOf(pair), TOLERANCE);
}

// Allows only 2 iterations with a tight threshold, in which water cannot converge. The calculation must then return an error instead of an unconverged energy that could be mistaken for a result, and the message must state the number of iterations that was exceeded.
test "SCF Stopped After 2 Iterations Returns the Convergence Error with Its Message" {
    var buffer: [256]u8 = undefined;

    var writer = std.Io.Writer.fixed(&buffer);

    zinq.read_write.log_capture = &writer;
    defer zinq.read_write.log_capture = null;

    var opt = reference;

    opt.iterations = 2;

    try std.testing.expectError(error.ScfDidNotConverge, energyOf(opt));

    try std.testing.expectEqualStrings("SELF CONSISTENT FIELD DID NOT CONVERGE WITHIN 2 ITERATIONS", writer.buffered());
}

/// Returns the total Hartree-Fock energy of the input in Eh.
fn energyOf(opt: zinq.hartree_fock.Options) !f64 {
    var res = try zinq.electronic_structure.run(f64, std.testing.io, opt, false, gpa);
    defer res.deinit(gpa);

    return res.energy[0];
}

/// Expects two inputs to give the same total energy within the tolerance in Eh.
fn expectSameEnergy(expected: zinq.hartree_fock.Options, actual: zinq.hartree_fock.Options, tolerance: f64) !void {
    try std.testing.expectApproxEqAbs(try energyOf(expected), try energyOf(actual), tolerance);
}
