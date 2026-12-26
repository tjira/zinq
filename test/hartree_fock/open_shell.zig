//! Tests of generalized Hartree-Fock for open shells: electron counts, spin expectation values, dissociation, ionization, and Hund's rule.

const std = @import("std");
const zinq = @import("zinq");

const gpa = std.testing.allocator;

const Atom = @import("../molecules.zig").Atom;
const energyOf = @import("../support.zig").energyOf;
const expectClose = @import("../support.zig").expectClose;
const h2 = @import("../molecules.zig").h2;
const hydroxyl = @import("../molecules.zig").hydroxyl;
const run = @import("../support.zig").solve;
const water = @import("../molecules.zig").symmetric_water;

/// Largest accepted deviation in atomic units of two quantities that are equal in exact arithmetic.
const TOLERANCE = 1e-11;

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
const hydrogen = [_]Atom{.{ .element = "H", .coordinates = .{ 0, 0, 0 } }};

/// Isolated oxygen atom.
const oxygen = [_]Atom{.{ .element = "O", .coordinates = .{ 0, 0, 0 } }};

// A determinant with only alpha electrons is an exact eigenfunction with <S^2> = S(S+1).
test "Spin <S^2> Is Exactly 0.75 for the Hydrogen Atom and 2 for Triplet H2 from Both Initial Guesses (STO-3G)" {
    const doublet = try solve(&hydrogen, 0, 2);

    try std.testing.expectApproxEqAbs(0.75, doublet.spin_squared, TOLERANCE);

    for ([_]zinq.hartree_fock.Guess{ .sad, .core }) |guess| {
        const triplet = try solveWith(.{ .guess = guess }, &h2, 0, 3);

        try std.testing.expectApproxEqAbs(2, triplet.spin_squared, TOLERANCE);
    }
}

// The counts are the traces of the spin blocks, (N + M - 1) / 2 and (N - M + 1) / 2 for N electrons and the multiplicity M.
test "Fixed Spin Keeps the Requested Numbers of Alpha and Beta Electrons from Both Initial Guesses (STO-3G)" {
    const Case = struct { []const Atom, i32, u32, [2]f64 };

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

        try expectClose(&expected, &state.electrons, TOLERANCE);
    };
}

// Both values of the option must have an effect.
test "Free Spin Lets Triplet Water Relax to the Singlet Ground State, Which Fixed Spin Prevents (STO-3G)" {
    const singlet, const triplet = .{ try solve(&water, 0, 1), try solve(&water, 0, 3) };

    const relaxed = try solveWith(.{ .fix_spin = false }, &water, 0, 3);

    try std.testing.expectApproxEqAbs(singlet.energy, relaxed.energy, TOLERANCE);

    try std.testing.expect(triplet.energy > singlet.energy + 0.1);
}

// The contributions of the electron number and of the overlap of the alpha and beta orbitals cancel.
test "Spin <S^2> of Closed-Shell Water in Generalized Hartree-Fock Is Zero (STO-3G)" {
    const state = try solve(&water, 0, 1);

    try std.testing.expectApproxEqAbs(0, state.spin_squared, TOLERANCE);
}

// The rotated density has blocks that mix alpha and beta, which vanish in the usual states.
test "Spin <S^2> of the OH Doublet Does Not Change When Its Spins Are Rotated (STO-3G)" {
    const opt = zinq.hartree_fock.Options{
        .system = .{ .atoms = &hydroxyl },
        .basis = "builtin:sto-3g",
        .generalized = .{},
        .multiplicity = 2,
        .threshold = 1e-12,
    };

    var res = try run(opt);
    defer res.deinit(gpa);

    var rotated = try zinq.tensor.Matrix(f64).init(res.P_ao.nrow(), res.P_ao.ncol(), gpa);
    defer rotated.deinit(gpa);

    const n, const cos, const sin = .{ res.ints.sys.nbf, @cos(0.4), @sin(0.4) };

    for (0..n) |mu| for (0..n) |nu| {
        const a, const b = .{ res.P_ao.at(mu, nu), res.P_ao.at(n + mu, n + nu) };

        rotated.ptr(mu, nu).*, rotated.ptr(n + mu, n + nu).* = .{ cos * cos * a + sin * sin * b, sin * sin * a + cos * cos * b };

        rotated.ptr(mu, n + nu).*, rotated.ptr(n + mu, nu).* = .{ cos * sin * (a - b), cos * sin * (a - b) };
    };

    const actual = try zinq.spin_analysis.spinSquaredFromDensity(f64, rotated, res.ints.S.?, gpa);

    try std.testing.expectApproxEqAbs(res.properties.spin_squared.?, actual, TOLERANCE);
}

// Contamination only raises <S^2>. The alpha electrons of oxygen fill the whole minimal basis, so it has none.
test "Spin Contamination Is Nonnegative and Small for the OH Doublet and Zero for the Oxygen Triplet (STO-3G)" {
    const doublet = try solve(&hydroxyl, 0, 2);

    try std.testing.expect(doublet.spin_squared > 0.75 - TOLERANCE and doublet.spin_squared < 0.754);

    const triplet = try solve(&oxygen, 0, 3);

    try std.testing.expectApproxEqAbs(2, triplet.spin_squared, TOLERANCE);
}

// The multiplicity is 2S+1.
test "Spin Eigenvalue S(S+1) Is Exact for Singlet to Quartet Multiplicities" {
    for ([_]f64{ 0, 0.75, 2, 3.75 }, 1..) |expected, multiplicity| {
        try std.testing.expectApproxEqAbs(expected, zinq.spin_analysis.spinEigenvalue(@intCast(multiplicity)), TOLERANCE);
    }
}

// Restricted Hartree-Fock fails to describe this limit.
test "Energy of Triplet H2 Stretched to 30 Angstrom Equals Two Hydrogen Atoms (STO-3G)" {
    const distant = [_]Atom{ hydrogen[0], .{ .element = "H", .coordinates = .{ 0, 0, 30 } } };

    const atom, const molecule = .{ try solve(&hydrogen, 0, 2), try solve(&distant, 0, 3) };

    try std.testing.expectApproxEqAbs(2 * atom.energy, molecule.energy, TOLERANCE);
}

// Checks the handling of charge and multiplicity together.
test "Water Cation Doublet Has a Higher Energy Than Neutral Water and Little Spin Contamination (STO-3G)" {
    const neutral, const cation = .{ try solve(&water, 0, 1), try solve(&water, 1, 2) };

    try std.testing.expect(cation.energy > neutral.energy);

    try std.testing.expect(cation.spin_squared > 0.75 - TOLERANCE and cation.spin_squared < 0.756);
}

// Electrons of parallel spin avoid each other and gain exchange energy.
test "Triplet Oxygen Atom Has a Lower Energy Than the Restricted Singlet by Hund's Rule (STO-3G)" {
    const opt = zinq.hartree_fock.Options{ .system = .{ .atoms = &oxygen }, .basis = "builtin:sto-3g" };

    const triplet = try solve(&oxygen, 0, 3);

    try std.testing.expect(triplet.energy < try energyOf(opt));
}

/// Solves the generalized Hartree-Fock equations in the STO-3G basis with the default selection of the state.
fn solve(atoms: []const Atom, charge: i32, multiplicity: u32) !State {
    return try solveWith(.{}, atoms, charge, multiplicity);
}

/// Solves the generalized Hartree-Fock equations in the STO-3G basis with the given selection of the state.
fn solveWith(selection: Selection, atoms: []const Atom, charge: i32, multiplicity: u32) !State {
    const opt = zinq.hartree_fock.Options{
        .system = .{ .atoms = atoms },
        .basis = "builtin:sto-3g",
        .charge = charge,
        .generalized = .{ .fix_spin = selection.fix_spin },
        .guess = selection.guess,
        .multiplicity = multiplicity,
        .threshold = 1e-12,
    };

    var res = try run(opt);
    defer res.deinit(gpa);

    const n = res.ints.sys.nbf;

    var electrons = [2]f64{ 0, 0 };

    for (&electrons, 0..) |*count, s| for (0..n) |mu| for (0..n) |nu| {
        count.* += res.P_ao.at(s * n + mu, s * n + nu) * res.ints.S.?.at(mu, nu);
    };

    return .{ .energy = res.energy[0], .spin_squared = res.properties.spin_squared.?, .electrons = electrons };
}
