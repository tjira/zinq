//! Tests of the ideal-gas, rigid-rotor, harmonic-oscillator thermochemistry against textbook formulas and thermodynamic identities.

const std = @import("std");
const zinq = @import("zinq");

const MolecularSystem = zinq.molecular_system.MolecularSystem(f64);

const gpa = std.testing.allocator;

/// Gas constant in cal/(mol K).
const GAS_CONSTANT = zinq.constants.R / zinq.constants.CAL2J;

/// Boltzmann constant in Eh/K.
const BOLTZMANN = 1.0 / zinq.constants.AU2K;

/// Largest accepted deviation in Eh or cal/(mol K) from an analytic formula.
const TOLERANCE = 1e-12;

/// Uncertainty in J/(mol K) of the CODATA standard entropy of helium.
const HELIUM_TOLERANCE = 2e-3;

/// Hydrogen molecule with the bond length of 0.74 angstrom.
const hydrogen = [_]zinq.molecular_system.Atom{
    // zig fmt: off
    .{ .element = "H", .coordinates = .{ 0.00, 0.00, 0.00 } },
    .{ .element = "H", .coordinates = .{ 0.00, 0.00, 0.74 } },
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

// Compares the entropy of helium with the standard value recommended by CODATA (https://www.codata.info/resources/databases/key1.html). Helium gas at this temperature and pressure behaves as an ideal gas of atoms, which have no rotation, vibration, or unpaired electrons, so its whole entropy is translational and is given by the Sackur-Tetrode equation. For the same reason all other contributions must be exactly zero and the thermal energy must be 3/2 kT.
test "Translational Entropy of Helium Matches the CODATA Standard Entropy at 298.15 K and 1 bar" {
    const th = try calculate(&.{.{ .element = "He", .coordinates = .{ 0, 0, 0 } }}, &.{}, .{ .pressure = 1e5 }, 1);

    try std.testing.expectApproxEqAbs(126.153, th.S_tran * zinq.constants.CAL2J, HELIUM_TOLERANCE);

    for ([_]f64{ th.S_rota, th.S_vibr, th.S_elec, th.E_zpve }) |value| try std.testing.expectEqual(0, value);

    try std.testing.expectApproxEqAbs(1.5 * BOLTZMANN * 298.15, th.E_thrm, TOLERANCE);
}

// Compares the results for H2 with the rigid rotor formulas evaluated in the test. The moment of inertia follows from the reduced mass and the bond length, the partition function is T divided by the rotational temperature and by the symmetry number 2 of two identical atoms, and the entropy is R (ln q + 1). A linear molecule has 3 translations and 2 rotations with kT/2 each, so its thermal energy without vibrations must be 5/2 kT.
test "Rotational Entropy and Thermal Energy of H2 Match the Linear Rigid Rotor Formulas" {
    const th = try calculate(&hydrogen, &.{}, .{}, 1);

    const partition = rotationalTerm(298.15, 0.5 * zinq.constants.AN2M.get("H").? * 0.74 * 0.74) / 2;

    try std.testing.expectApproxEqAbs(GAS_CONSTANT * (@log(partition) + 1), th.S_rota, TOLERANCE);

    try std.testing.expectApproxEqAbs(2.5 * BOLTZMANN * 298.15, th.E_thrm, TOLERANCE);
}

// Compares the results for water with the formulas of a nonlinear rigid rotor evaluated in the test. The moments of inertia follow from the masses and the geometry by hand, the third one of a planar molecule is the sum of the other two, and the partition function contains the square root of their product and the symmetry number 2, which gives the entropy R (ln q + 3/2). Three translations and three rotations with kT/2 each give a thermal energy of 3 kT.
test "Rotational Entropy and Thermal Energy of Water Match the Nonlinear Rigid Rotor Formulas" {
    const th = try calculate(&water, &.{}, .{}, 1);

    const m_h, const m_o = .{ zinq.constants.AN2M.get("H").?, zinq.constants.AN2M.get("O").? };

    const height = 0.117 + 0.470;

    const moment_a, const moment_b = .{ 2 * m_h * m_o / (2 * m_h + m_o) * height * height, 2 * m_h * 0.757 * 0.757 };

    var partition: f64 = @sqrt(std.math.pi) / 2.0;

    for ([_]f64{ moment_a, moment_b, moment_a + moment_b }) |moment| partition *= @sqrt(rotationalTerm(298.15, moment));

    try std.testing.expectApproxEqAbs(GAS_CONSTANT * (@log(partition) + 1.5), th.S_rota, TOLERANCE);

    try std.testing.expectApproxEqAbs(3 * BOLTZMANN * 298.15, th.E_thrm, TOLERANCE);
}

// Turns water into a general orientation and repeats the calculation. The entropy depends only on the principal moments of inertia and the symmetry number, which are properties of the shape of the molecule and not of its orientation. In the original orientation the inertia tensor is already diagonal, so only the rotated molecule tests its off-diagonal elements and its diagonalization.
test "Rotational Entropy and Symmetry Number of Water Do Not Change When the Molecule Is Rotated" {
    var rotated = water;

    for (&rotated, water) |*atom, original| {
        const x, const y, const z = original.coordinates;

        const u, const v = .{ @cos(0.4) * x - @sin(0.4) * y, @sin(0.4) * x + @cos(0.4) * y };

        atom.coordinates = .{ u, @cos(1.1) * v - @sin(1.1) * z, @sin(1.1) * v + @cos(1.1) * z };
    }

    const expected, const actual = .{ try calculate(&water, &.{}, .{}, 1), try calculate(&rotated, &.{}, .{}, 1) };

    try std.testing.expectEqual(expected.N_symm, actual.N_symm);

    try std.testing.expectApproxEqAbs(expected.S_rota, actual.S_rota, TOLERANCE);
}

// Adds a single vibration of a chosen wavenumber to H2 and compares its contributions with the formulas of the quantum harmonic oscillator. With x equal to the vibrational quantum divided by kT, the zero-point energy is half of the quantum, the thermal energy is the quantum divided by exp(x) - 1, and the entropy is R (x / (exp(x) - 1) - ln(1 - exp(-x))). The temperature is chosen high enough for the vibration to be noticeably excited, so all terms are tested.
test "Zero-Point Energy, Thermal Energy, and Entropy of One 500 cm^-1 Mode Match the Harmonic Oscillator" {
    const wavenumber, const temperature = .{ 500.0, 400.0 };

    const th = try calculate(&hydrogen, &.{wavenumber}, .{ .temperature = temperature }, 1);

    const quantum = wavenumber * zinq.constants.CM2AU;

    const x = quantum / (BOLTZMANN * temperature);

    try std.testing.expectApproxEqAbs(0.5 * quantum, th.E_zpve, TOLERANCE);

    try std.testing.expectApproxEqAbs(quantum / (@exp(x) - 1), th.E_thrm - th.E_zpve - 2.5 * BOLTZMANN * temperature, TOLERANCE);

    try std.testing.expectApproxEqAbs(GAS_CONSTANT * (x / (@exp(x) - 1) - @log(1 - @exp(-x))), th.S_vibr, TOLERANCE);
}

// Adds an imaginary, a zero, and a nearly zero frequency to a list with one real vibration. An imaginary frequency belongs to a motion without a bound potential and the zero ones belong to translations and rotations, which have their own terms, so none of them is a vibration with a partition function. They must be skipped entirely, otherwise the entropy of a nearly zero frequency would diverge.
test "Imaginary and Near-Zero Frequencies Do Not Contribute to the Thermochemistry of Water" {
    const expected = try calculate(&water, &.{1600}, .{}, 1);

    const actual = try calculate(&water, &.{ -900, 0, 0.5, 1600 }, .{}, 1);

    try std.testing.expectEqual(expected.E_zpve, actual.E_zpve);

    try std.testing.expectEqual(expected.G_corr, actual.G_corr);
}

// Checks the definitions of the enthalpy and of the Gibbs energy. For an ideal gas H = E + pV and pV = kT per molecule, so the enthalpy correction exceeds the thermal energy by kT, and G = H - TS with the sum of all entropy contributions. A temperature different from the default one also confirms that the option is used.
test "Enthalpy Correction Equals E + kT and Gibbs Correction Equals H - TS for Water at 350 K" {
    const temperature = 350.0;

    const th = try calculate(&water, &.{ 1600, 3700, 3800 }, .{ .temperature = temperature }, 1);

    try std.testing.expectApproxEqAbs(BOLTZMANN * temperature, th.H_corr - th.E_thrm, TOLERANCE);

    const entropy = (th.S_tran + th.S_rota + th.S_vibr + th.S_elec) / GAS_CONSTANT * BOLTZMANN;

    try std.testing.expectApproxEqAbs(th.H_corr - temperature * entropy, th.G_corr, TOLERANCE);
}

// Compares water at two pressures that differ by a factor of 10. The volume available to a molecule of an ideal gas is kT/p, and the translational entropy contains R times the logarithm of it, so it must decrease by exactly R ln 10. The energy of an ideal gas does not depend on its volume and pV is always kT, so the enthalpy must not change at all.
test "Tenfold Pressure Lowers the Translational Entropy of Water by R ln 10 and Keeps the Enthalpy" {
    const low, const high = .{ try calculate(&water, &.{}, .{ .pressure = 1e5 }, 1), try calculate(&water, &.{}, .{ .pressure = 1e6 }, 1) };

    try std.testing.expectApproxEqAbs(GAS_CONSTANT * @log(10.0), low.S_tran - high.S_tran, TOLERANCE);

    try std.testing.expectEqual(low.H_corr, high.H_corr);
}

// Calculates water at a very low temperature. The vibrational quanta are then more than a hundred times larger than kT, so no vibration is excited, their entropy vanishes, and they contribute only their zero-point energy. The translations and rotations are treated classically and still contribute kT/2 for each of the 6 degrees of freedom, which gives 3 kT in total.
test "Thermal Energy of Water at 10 K Reduces to the Zero-Point Energy Plus 3kT" {
    const th = try calculate(&water, &.{ 1600, 3700, 3800 }, .{ .temperature = 10 }, 1);

    try std.testing.expectApproxEqAbs(0, th.S_vibr, TOLERANCE);

    try std.testing.expectApproxEqAbs(0.5 * (1600.0 + 3700.0 + 3800.0) * zinq.constants.CM2AU + 3 * BOLTZMANN * 10, th.E_thrm, TOLERANCE);
}

// Calculates the electronic entropy for three multiplicities. A state with multiplicity 2S+1 consists of that many components of equal energy, which are all equally populated, so its partition function is 2S+1 and its entropy is R ln(2S+1), which is zero for a singlet.
test "Electronic Entropy Equals R ln(2S+1) for Singlet, Doublet, and Triplet" {
    for ([_]f64{ 0, @log(2.0), @log(3.0) }, 1..) |expected, multiplicity| {
        const th = try calculate(&water, &.{}, .{}, @intCast(multiplicity));

        try std.testing.expectApproxEqAbs(GAS_CONSTANT * expected, th.S_elec, TOLERANCE);
    }
}

// Checks the symmetry numbers found from the geometry. The symmetry number counts the rotations that map the molecule onto itself (https://en.wikipedia.org/wiki/Rotational_partition_function), which are 2 for H2 and 1 for hydrogen fluoride, 2 for water with its twofold axis, 3 for pyramidal ammonia with its threefold axis, 6 for planar ammonia with 3 additional twofold axes, and 12 for the tetrahedral methane (water, pyramidal ammonia, and methane are listed in https://www.theochem.ru.nl/~hcuppen/Onderwijs/StatThermo/uitw_03.pdf). Reflections do not count, because a rigid molecule cannot perform them by turning.
test "Detected Symmetry Numbers of H2, Hydrogen Fluoride, Water, Pyramidal and Planar Ammonia, and Methane Are Correct" {
    const a = 0.63;

    const fluoride = [_]zinq.molecular_system.Atom{
        // zig fmt: off
        .{ .element = "H", .coordinates = .{ 0.00, 0.00, 0.00 } },
        .{ .element = "F", .coordinates = .{ 0.00, 0.00, 0.92 } },
        // zig fmt: on
    };

    const methane = [_]zinq.molecular_system.Atom{
        // zig fmt: off
        .{ .element = "C", .coordinates = .{  0,  0,  0 } },
        .{ .element = "H", .coordinates = .{  a,  a,  a } },
        .{ .element = "H", .coordinates = .{  a, -a, -a } },
        .{ .element = "H", .coordinates = .{ -a,  a, -a } },
        .{ .element = "H", .coordinates = .{ -a, -a,  a } },
        // zig fmt: on
    };

    const pyramidal, const planar = .{ ammonia(0.38), ammonia(0) };

    const molecules = [_][]const zinq.molecular_system.Atom{ &hydrogen, &fluoride, &water, &pyramidal, &planar, &methane };

    for (molecules, [_]u32{ 2, 1, 2, 3, 6, 12 }) |atoms, expected| {
        const th = try calculate(atoms, &.{}, .{}, 1);

        try std.testing.expectEqual(expected, th.N_symm);
    }
}

// Overrides the detected symmetry number 2 of water by 1. The rotational partition function is divided by the symmetry number, so the entropy contains the term -R ln(sigma) and must increase by exactly R ln 2 when the number changes from 2 to 1, which proves that the value of the user takes precedence.
test "Symmetry Number Given by the User Replaces the Detected One in the Rotational Entropy of Water" {
    const detected, const given = .{ try calculate(&water, &.{}, .{}, 1), try calculate(&water, &.{}, .{ .symmetry_number = 1 }, 1) };

    try std.testing.expectApproxEqAbs(GAS_CONSTANT * @log(2.0), given.S_rota - detected.S_rota, TOLERANCE);
}

/// Returns ammonia in angstrom with its nitrogen at the height above the plane of the hydrogens.
fn ammonia(height: f64) [4]zinq.molecular_system.Atom {
    const s = 0.94 * @sqrt(3.0) / 2.0;

    return .{
        // zig fmt: off
        .{ .element = "N", .coordinates = .{     0,  0, height } },
        .{ .element = "H", .coordinates = .{  0.94,  0,      0 } },
        .{ .element = "H", .coordinates = .{ -0.47,  s,      0 } },
        .{ .element = "H", .coordinates = .{ -0.47, -s,      0 } },
        // zig fmt: on
    };
}

/// Calculates the state functions of a molecule in angstrom with the given vibrational modes in cm^-1.
fn calculate(atoms: []const zinq.molecular_system.Atom, modes: []const f64, opt: zinq.frequency_analysis.Options, mult: u32) !zinq.frequency_analysis.Thermochemistry(f64) {
    var sys = try MolecularSystem.init(std.testing.io, .{ .atoms = atoms }, "builtin:sto-3g", 0, 1, gpa);
    defer sys.deinit(gpa);

    var freqs = try zinq.tensor.Vector(f64).init(modes.len, gpa);
    defer freqs.deinit(gpa);

    for (freqs.data, modes) |*freq, wavenumber| freq.* = wavenumber / zinq.constants.AU2CM;

    return try zinq.frequency_analysis.calculateThermochemistry(f64, opt, sys, freqs, mult, gpa);
}

/// Returns the ratio 8 pi^2 I k T / h^2 of the temperature and the rotational temperature for a moment of inertia in amu A^2.
fn rotationalTerm(temperature: f64, moment: f64) f64 {
    const h, const inertia = .{ zinq.constants.h, moment * zinq.constants.mu * 1e-20 };

    return 8 * std.math.pi * std.math.pi * inertia * zinq.constants.kB * temperature / (h * h);
}
