//! Tests of generalized Hartree-Fock for open shells: electron counts, spin expectation values, dissociation, ionization, and Hund's rule.

const std = @import("std");
const zinq = @import("zinq");

const gpa = std.testing.allocator;

/// Largest accepted deviation in atomic units of two quantities that are equal in exact arithmetic.
const TOLERANCE = 1e-8;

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

test "Spin <S^2> Is Exactly 0.75 for the Hydrogen Atom and 2 for Triplet H2 from Both Initial Guesses (STO-3G)" {
    const doublet = try solve(&hydrogen, 0, 2);

    try std.testing.expectApproxEqAbs(0.75, doublet.spin_squared, TOLERANCE);

    const h2 = [_]zinq.molecular_system.Atom{ hydrogen[0], .{ .element = "H", .coordinates = .{ 0, 0, 0.74 } } };

    for ([_]zinq.hartree_fock.Guess{ .sad, .core }) |guess| {
        const triplet = try solveWith(.{ .guess = guess }, &h2, 0, 3);

        try std.testing.expectApproxEqAbs(2, triplet.spin_squared, TOLERANCE);
    }
}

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

test "Free Spin Lets Triplet Water Relax to the Singlet Ground State, Which Fixed Spin Prevents (STO-3G)" {
    const singlet, const triplet = .{ try solve(&water, 0, 1), try solve(&water, 0, 3) };

    const relaxed = try solveWith(.{ .fix_spin = false }, &water, 0, 3);

    try std.testing.expectApproxEqAbs(singlet.energy, relaxed.energy, TOLERANCE);

    try std.testing.expect(triplet.energy > singlet.energy + 0.1);
}

test "Spin <S^2> of Closed-Shell Water in Generalized Hartree-Fock Is Zero (STO-3G)" {
    const state = try solve(&water, 0, 1);

    try std.testing.expectApproxEqAbs(0, state.spin_squared, TOLERANCE);
}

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

test "Spin Contamination of the OH Doublet and Oxygen Triplet Is Nonnegative and Small (STO-3G)" {
    const doublet = try solve(&hydroxyl, 0, 2);

    try std.testing.expect(doublet.spin_squared > 0.75 - TOLERANCE and doublet.spin_squared < 0.76);

    const triplet = try solve(&oxygen, 0, 3);

    try std.testing.expect(triplet.spin_squared > 2 - TOLERANCE and triplet.spin_squared < 2.01);
}

test "Spin Eigenvalue S(S+1) Is Exact for Singlet to Quartet Multiplicities" {
    for ([_]f64{ 0, 0.75, 2, 3.75 }, 1..) |expected, multiplicity| {
        try std.testing.expectApproxEqAbs(expected, zinq.spin_analysis.spinEigenvalue(@intCast(multiplicity)), TOLERANCE);
    }
}

test "Energy of Triplet H2 Stretched to 30 Angstrom Equals Two Hydrogen Atoms (STO-3G)" {
    const h2 = [_]zinq.molecular_system.Atom{ hydrogen[0], .{ .element = "H", .coordinates = .{ 0, 0, 30 } } };

    const atom, const molecule = .{ try solve(&hydrogen, 0, 2), try solve(&h2, 0, 3) };

    try std.testing.expectApproxEqAbs(2 * atom.energy, molecule.energy, TOLERANCE);
}

test "Water Cation Doublet Has a Higher Energy Than Neutral Water and Little Spin Contamination (STO-3G)" {
    const neutral, const cation = .{ try solve(&water, 0, 1), try solve(&water, 1, 2) };

    try std.testing.expect(cation.energy > neutral.energy);

    try std.testing.expect(cation.spin_squared > 0.75 - TOLERANCE and cation.spin_squared < 0.76);
}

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
