//! Tests of generalized Hartree-Fock for open shells: electron counts, spin expectation values, dissociation, ionization, and Hund's rule.

const std = @import("std");
const zinq = @import("zinq");

const gpa = std.testing.allocator;

/// Largest accepted deviation in atomic units of two quantities that are equal in exact arithmetic.
const TOLERANCE = 1e-10;

/// Energy in Eh, spin expectation value <S^2>, and numbers of alpha and beta electrons of a converged determinant.
const State = struct {
    energy: f64,
    spin_squared: f64,
    electrons: [2]f64,
};

/// Options of the generalized Hartree-Fock method that select the converged state.
const Selection = struct {
    fix_spin: bool = true,
    guess: zinq.hartree_fock.Guess = .sad,
};

/// Isolated hydrogen atom.
const hydrogen = [_]zinq.molecular_system.Atom{.{ .element = "H", .coordinates = .{ 0, 0, 0 } }};

/// Isolated oxygen atom.
const oxygen = [_]zinq.molecular_system.Atom{.{ .element = "O", .coordinates = .{ 0, 0, 0 } }};

/// Hydroxyl radical in angstrom.
const hydroxyl = [_]zinq.molecular_system.Atom{
    // zig fmt: off
    .{ .element = "O", .coordinates = .{ 0.00, 0.00, 0.00 } },
    .{ .element = "H", .coordinates = .{ 0.00, 0.00, 0.97 } },
    // zig fmt: on
};

/// Water in angstrom.
const water = [_]zinq.molecular_system.Atom{
    // zig fmt: off
    .{ .element = "O", .coordinates = .{ 0.000,  0.000,  0.117 } },
    .{ .element = "H", .coordinates = .{ 0.000,  0.757, -0.470 } },
    .{ .element = "H", .coordinates = .{ 0.000, -0.757, -0.470 } },
    // zig fmt: on
};

// Evaluates the total spin of two states in which all electrons have the same spin. A determinant with only alpha electrons is an exact eigenfunction of the spin operator without any contamination, so the expectation value must be S(S+1), which is 0.75 for one electron and 2 for two. Both initial guesses are used because the fixed spin must keep the triplet no matter where the SCF starts.
test "Spin <S^2> Is Exactly 0.75 for the Hydrogen Atom and 2 for Triplet H2 from Both Initial Guesses (STO-3G)" {
    const doublet = try solve(&hydrogen, 0, 2);

    try std.testing.expectApproxEqAbs(0.75, doublet.spin_squared, TOLERANCE);

    const h2 = [_]zinq.molecular_system.Atom{ hydrogen[0], .{ .element = "H", .coordinates = .{ 0, 0, 0.74 } } };

    for ([_]zinq.hartree_fock.Guess{ .sad, .core }) |guess| {
        const triplet = try solveWith(.{ .guess = guess }, &h2, 0, 3);

        try std.testing.expectApproxEqAbs(2, triplet.spin_squared, TOLERANCE);
    }
}

// Counts the alpha and beta electrons as the traces of the spin blocks of the density with the overlap for several atoms, molecules, charges, and multiplicities. With N electrons and multiplicity M the counts must be (N + M - 1) / 2 and (N - M + 1) / 2, and the fixed spin fills exactly these numbers of orbitals in every iteration, so they must survive to convergence from any initial guess, even in excited states that would otherwise relax.
test "Fixed Spin Keeps the Requested Numbers of Alpha and Beta Electrons from Both Initial Guesses (STO-3G)" {
    const Case = struct { []const zinq.molecular_system.Atom, i32, u32, [2]f64 };

    const cases = [_]Case{
        .{ &hydroxyl, 0, 2, .{ 5, 4 } },

        .{ &oxygen, 0, 1, .{ 4, 4 } },
        .{ &oxygen, 0, 3, .{ 5, 3 } },

        .{ &water, 0, 3, .{ 6, 4 } },
        .{ &water, 1, 2, .{ 5, 4 } },
        .{ &water, 1, 4, .{ 6, 3 } },
    };

    for ([_]zinq.hartree_fock.Guess{ .sad, .core }) |guess| for (cases) |case| {
        const atoms, const charge, const multiplicity, const expected = case;

        const state = try solveWith(.{ .guess = guess }, atoms, charge, multiplicity);

        for (expected, state.electrons) |e, a| try std.testing.expectApproxEqAbs(e, a, TOLERANCE);
    };
}

// Starts from a triplet guess of water and lets the SCF fill the lowest spin orbitals regardless of their spin. The ground state of water is a singlet, so an electron flips its spin and the energy must reach that of the singlet, while the fixed spin must stay in the triplet, which lies much higher in energy. The test proves that both values of the option have an effect.
test "Free Spin Lets Triplet Water Relax to the Singlet Ground State, Which Fixed Spin Prevents (STO-3G)" {
    const singlet, const triplet = .{ try solve(&water, 0, 1), try solve(&water, 0, 3) };

    const relaxed = try solveWith(.{ .fix_spin = false }, &water, 0, 3);

    try std.testing.expectApproxEqAbs(singlet.energy, relaxed.energy, TOLERANCE);

    try std.testing.expect(triplet.energy > singlet.energy + 0.1);
}

// Evaluates the total spin of water solved with spin orbitals. In a closed shell every spatial orbital holds an alpha and a beta electron, which couple to a singlet with zero spin, so the contributions of the electron number and of the overlap between the alpha and beta orbitals in the formula must cancel exactly.
test "Spin <S^2> of Closed-Shell Water in Generalized Hartree-Fock Is Zero (STO-3G)" {
    const state = try solve(&water, 0, 1);

    try std.testing.expectApproxEqAbs(0, state.spin_squared, TOLERANCE);
}

// Rotates the spins of all electrons of a converged radical by the same angle and evaluates the total spin again. The operator of the squared total spin is a scalar and does not depend on the choice of the spin axes, so the value cannot change. The rotated density has nonzero blocks that mix alpha and beta, which vanish in the usual states, so this is the only test of the terms of the formula that contain them.
test "Spin <S^2> of the OH Doublet Does Not Change When Its Spins Are Rotated (STO-3G)" {
    const opt = zinq.hartree_fock.Options{
        .system = .{ .atoms = &hydroxyl },
        .basis = "builtin:sto-3g",
        .generalized = .{},
        .multiplicity = 2,
        .threshold = 1e-12,
    };

    var res = try zinq.electronic_structure.run(f64, std.testing.io, opt, false, gpa);
    defer res.deinit(gpa);

    var rotated = try zinq.tensor.Matrix(f64).init(res.P_ao.nrow(), res.P_ao.ncol(), gpa);
    defer rotated.deinit(gpa);

    const n, const cos, const sin = .{ res.ints.sys.nbf, @cos(0.4), @sin(0.4) };

    for (0..n) |mu| for (0..n) |nu| {
        const a, const b = .{ res.P_ao.at(mu, nu), res.P_ao.at(n + mu, n + nu) };

        rotated.ptr(mu, nu).*, rotated.ptr(n + mu, n + nu).* = .{ cos * cos * a + sin * sin * b, sin * sin * a + cos * cos * b };

        rotated.ptr(mu, n + nu).*, rotated.ptr(n + mu, nu).* = .{ cos * sin * (a - b), cos * sin * (a - b) };
    };

    const expected = try zinq.spin_analysis.spinSquaredFromDensity(f64, res.P_ao, res.ints.S.?, gpa);

    const actual = try zinq.spin_analysis.spinSquaredFromDensity(f64, rotated, res.ints.S.?, gpa);

    try std.testing.expectApproxEqAbs(expected, actual, TOLERANCE);
}

// Checks the total spin of a doublet and a triplet against the exact eigenvalue. When the alpha electrons outnumber the beta ones by 2S, the smallest possible value is S(S+1), and different orbitals for different spins only mix in states of higher spin, which raises it (https://en.wikipedia.org/wiki/Spin_contamination). The effect is small in the OH radical, whose odd electron polarizes the others only weakly. In the oxygen atom the 5 alpha electrons fill all 5 functions of the minimal basis, so every beta orbital lies in the space of the alpha ones and the contamination must be exactly zero.
test "Spin Contamination Is Nonnegative and Small for the OH Doublet and Zero for the Oxygen Triplet (STO-3G)" {
    const doublet = try solve(&hydroxyl, 0, 2);

    try std.testing.expect(doublet.spin_squared > 0.75 - TOLERANCE and doublet.spin_squared < 0.754);

    const triplet = try solve(&oxygen, 0, 3);

    try std.testing.expectApproxEqAbs(2, triplet.spin_squared, TOLERANCE);
}

// Compares the function S(S+1) with values calculated by hand. The multiplicity is 2S+1, so multiplicities 1 to 4 correspond to the spins 0, 1/2, 1, and 3/2 and to the eigenvalues 0, 0.75, 2, and 3.75.
test "Spin Eigenvalue S(S+1) Is Exact for Singlet to Quartet Multiplicities" {
    for ([_]f64{ 0, 0.75, 2, 3.75 }, 1..) |expected, multiplicity| {
        try std.testing.expectApproxEqAbs(expected, zinq.spin_analysis.spinEigenvalue(@intCast(multiplicity)), TOLERANCE);
    }
}

// Compares triplet H2 with a very long bond with two hydrogen atoms. Two electrons of the same spin occupy one orbital on each atom without any ionic contributions, and the electrostatic interactions of two distant neutral atoms cancel, so the energy must be the sum of the atomic energies. Restricted Hartree-Fock fails to describe this limit, while a determinant of spin orbitals describes it exactly.
test "Energy of Triplet H2 Stretched to 30 Angstrom Equals Two Hydrogen Atoms (STO-3G)" {
    const h2 = [_]zinq.molecular_system.Atom{ hydrogen[0], .{ .element = "H", .coordinates = .{ 0, 0, 30 } } };

    const atom, const molecule = .{ try solve(&hydrogen, 0, 2), try solve(&h2, 0, 3) };

    try std.testing.expectApproxEqAbs(2 * atom.energy, molecule.energy, TOLERANCE);
}

// Compares water with its cation at the same geometry. Removing an electron from a stable neutral molecule costs energy, so the cation must lie higher, and its single unpaired electron must give a total spin close to 0.75 of a doublet with only a small contamination. The test checks the handling of charge and multiplicity together.
test "Water Cation Doublet Has a Higher Energy Than Neutral Water and Little Spin Contamination (STO-3G)" {
    const neutral, const cation = .{ try solve(&water, 0, 1), try solve(&water, 1, 2) };

    try std.testing.expect(cation.energy > neutral.energy);

    try std.testing.expect(cation.spin_squared > 0.75 - TOLERANCE and cation.spin_squared < 0.756);
}

// Compares the triplet of the oxygen atom with the restricted singlet, which forces all electrons into pairs. Hund's rule states that partly filled degenerate orbitals are occupied by electrons of parallel spin, because these avoid each other and gain exchange energy, so the triplet, which is the true ground state of oxygen, must have the lower energy.
test "Triplet Oxygen Atom Has a Lower Energy Than the Restricted Singlet by Hund's Rule (STO-3G)" {
    const opt = zinq.hartree_fock.Options{ .system = .{ .atoms = &oxygen }, .basis = "builtin:sto-3g" };

    var singlet = try zinq.electronic_structure.run(f64, std.testing.io, opt, false, gpa);
    defer singlet.deinit(gpa);

    const triplet = try solve(&oxygen, 0, 3);

    try std.testing.expect(triplet.energy < singlet.energy[0]);
}

/// Solves the generalized Hartree-Fock equations in the STO-3G basis with the default selection of the state.
fn solve(atoms: []const zinq.molecular_system.Atom, charge: i32, multiplicity: u32) !State {
    return try solveWith(.{}, atoms, charge, multiplicity);
}

/// Solves the generalized Hartree-Fock equations in the STO-3G basis with the given selection of the state.
fn solveWith(selection: Selection, atoms: []const zinq.molecular_system.Atom, charge: i32, multiplicity: u32) !State {
    const opt = zinq.hartree_fock.Options{
        .system = .{ .atoms = atoms },
        .basis = "builtin:sto-3g",
        .charge = charge,
        .generalized = .{ .fix_spin = selection.fix_spin },
        .guess = selection.guess,
        .multiplicity = multiplicity,
        .threshold = 1e-12,
    };

    var res = try zinq.electronic_structure.run(f64, std.testing.io, opt, false, gpa);
    defer res.deinit(gpa);

    const spin_squared = try zinq.spin_analysis.spinSquaredFromDensity(f64, res.P_ao, res.ints.S.?, gpa);

    const n = res.ints.sys.nbf;

    var electrons = [2]f64{ 0, 0 };

    for (&electrons, 0..) |*count, s| for (0..n) |mu| for (0..n) |nu| {
        count.* += res.P_ao.at(s * n + mu, s * n + nu) * res.ints.S.?.at(mu, nu);
    };

    return .{ .energy = res.energy[0], .spin_squared = spin_squared, .electrons = electrons };
}
