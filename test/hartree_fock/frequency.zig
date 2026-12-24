//! Tests of the harmonic vibrational analysis: number of modes, removal of rigid motion, isolated oscillators, and saddle points.

const std = @import("std");
const zinq = @import("zinq");

const MolecularSystem = zinq.molecular_system.MolecularSystem(f64);

const gpa = std.testing.allocator;

/// Largest accepted deviation in cm^-1 of the wavenumbers of a model oscillator from the exact ones.
const TOLERANCE = 1e-10;

/// Largest accepted deviation in cm^-1 caused by the finite differences and by the rounding of the stationary geometries.
const DIFFERENCE_TOLERANCE = 1e-3;

/// Hydrogen molecule at the HF/STO-3G minimum in angstrom.
const h2 = [_]zinq.molecular_system.Atom{
    // zig fmt: off
    .{ .element = "H", .coordinates = .{ 0.14388500990239, 0.00000000000000, 0.00000000000000 } },
    .{ .element = "H", .coordinates = .{ 0.85611498941920, 0.00000000000000, 0.00000000000000 } },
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

// Counts the modes of water at its energy minimum. A nonlinear molecule with 3 atoms has 9 degrees of freedom, of which 3 translations and 3 rotations leave the energy unchanged and are projected out, so they must have zero frequency, while the remaining 3 vibrations must be real because the energy rises in every direction from a minimum. Their expected range covers the bending and stretching vibrations at this level of theory.
test "Water Has 6 Zero Rigid-Body Modes and 3 Real Vibrations at Its Minimum (STO-3G)" {
    var freqs: [9]f64 = undefined;

    try calculateWavenumbers(&water, &freqs);

    for (freqs[0..6]) |freq| try std.testing.expectApproxEqAbs(0, freq, DIFFERENCE_TOLERANCE);

    for (freqs[6..]) |freq| try std.testing.expect(freq > 2000 and freq < 4500);
}

// Counts the modes of a linear molecule at its energy minimum. The rotation about the molecular axis does not move any atom, so only 2 rotations exist beside the 3 translations, and exactly one of the 6 modes remains as the bond vibration. Treating the molecule as nonlinear would remove a wrong number of modes. The expected range contains the stretching wavenumber of H2 at this level of theory.
test "Linear H2 Has 5 Zero Rigid-Body Modes and 1 Real Vibration at Its Minimum (STO-3G)" {
    var freqs: [6]f64 = undefined;

    try calculateWavenumbers(&h2, &freqs);

    for (freqs[0..5]) |freq| try std.testing.expectApproxEqAbs(0, freq, DIFFERENCE_TOLERANCE);

    try std.testing.expect(freqs[5] > 5000 and freqs[5] < 6000);
}

// Compares the sum of the squared frequencies with the sum of the diagonal Hessian elements divided by the atomic masses. The squared frequencies are the eigenvalues of the mass-weighted Hessian, whose sum equals its trace, and the projection of rigid motion does not change the trace at a minimum because translations and rotations have zero eigenvalues there. The identity therefore checks the mass weighting, the projection, and the diagonalization without any reference value.
test "Squared Wavenumbers of Water Sum to the Trace of the Mass-Weighted Hessian at Its Minimum (STO-3G)" {
    const opt = zinq.hartree_fock.Options{
        .system = .{ .atoms = &water },
        .basis = "builtin:sto-3g",
        .hessian = .{ .seminumeric = .{ .threshold = 1e-12 } },
        .threshold = 1e-12,
    };

    var res = try zinq.electronic_structure.run(f64, std.testing.io, opt, false, gpa);
    defer res.deinit(gpa);

    var freqs = try zinq.frequency_analysis.calculateHarmonicFrequencies(f64, res.hess[0], res.ints.sys, gpa);
    defer freqs.deinit(gpa);

    var trace: f64, var sum: f64 = .{ 0, 0 };

    for (0..freqs.length()) |i| trace += res.hess[0].at(i, i) / zinq.constants.AN2M.get(water[i / 3].element).?;

    for (freqs.data) |freq| sum += freq * freq;

    try std.testing.expectApproxEqAbs(zinq.constants.AU2CM * @sqrt(trace), zinq.constants.AU2CM * @sqrt(sum), DIFFERENCE_TOLERANCE);
}

// Gives the analysis an artificial Hessian of two atoms connected by a spring instead of a calculated one. The vibration of two masses on a spring has the exact frequency sqrt(k/m) with the reduced mass m = m1 m2 / (m1 + m2), so the result checks the masses and the conversion to wavenumbers independently of quantum chemistry, for equal as well as different masses.
test "Model Force Constant Gives the Frequency sqrt(k/m) with the Reduced Mass of H2 and Hydrogen Fluoride" {
    const fluoride = [_]zinq.molecular_system.Atom{
        // zig fmt: off
        .{ .element = "H", .coordinates = .{ 0.00, 0.00, 0.00 } },
        .{ .element = "F", .coordinates = .{ 0.90, 0.00, 0.00 } },
        // zig fmt: on
    };

    const m_h, const m_f = .{ zinq.constants.AN2M.get("H").?, zinq.constants.AN2M.get("F").? };

    const reduced = [_]f64{ m_h / 2, m_h * m_f / (m_h + m_f) };

    for ([_][]const zinq.molecular_system.Atom{ &h2, &fluoride }, reduced) |atoms, mass| {
        var freqs: [6]f64 = undefined;

        try calculateModelWavenumbers(atoms, 0.4, &freqs);

        try std.testing.expectApproxEqAbs(zinq.constants.AU2CM * @sqrt(0.4 / mass), freqs[5], TOLERANCE);
    }
}

// Uses the same spring model with a negative force constant. The energy then decreases along the bond, the eigenvalue of the mass-weighted Hessian is negative, and its square root is imaginary. By convention such a frequency is printed as a negative number of the same magnitude, and because the values are sorted in ascending order it must come first.
test "Negative Model Force Constant of H2 Is Reported as an Imaginary (Negative) Frequency" {
    var freqs: [6]f64 = undefined;

    try calculateModelWavenumbers(&h2, -0.4, &freqs);

    const mass = zinq.constants.AN2M.get("H").? / 2;

    try std.testing.expectApproxEqAbs(-zinq.constants.AU2CM * @sqrt(0.4 / mass), freqs[0], TOLERANCE);
}

// Analyses planar ammonia with the bond length at which all forces vanish. This geometry is the transition state between the two mirror images of pyramidal ammonia, so the energy decreases along the out-of-plane motion and increases along all others. The 12 degrees of freedom must therefore split into exactly one imaginary frequency, 6 zero modes of rigid motion, and 5 real vibrations.
test "Planar Ammonia Has Exactly One Imaginary Frequency, 6 Zero Modes, and 5 Real Vibrations at Its Saddle Point (STO-3G)" {
    const length = 1.00547936992513;

    var ammonia: [4]zinq.molecular_system.Atom = undefined;

    ammonia[0] = .{ .element = "N", .coordinates = .{ 0, 0, 0 } };

    for (ammonia[1..], 0..) |*atom, i| {
        const angle = 2 * std.math.pi * @as(f64, @floatFromInt(i)) / 3;

        atom.* = .{ .element = "H", .coordinates = .{ length * @cos(angle), length * @sin(angle), 0 } };
    }

    var freqs: [12]f64 = undefined;

    try calculateWavenumbers(&ammonia, &freqs);

    try std.testing.expect(freqs[0] < -100);

    for (freqs[1..7]) |freq| try std.testing.expectApproxEqAbs(0, freq, DIFFERENCE_TOLERANCE);

    for (freqs[7..]) |freq| try std.testing.expect(freq > 1000);
}

/// Calculates the wavenumbers in cm^-1 of a diatomic molecule on the x axis whose bond has the force constant in Eh/Bohr^2.
fn calculateModelWavenumbers(atoms: []const zinq.molecular_system.Atom, constant: f64, freqs: *[6]f64) !void {
    var sys = try MolecularSystem.init(std.testing.io, .{ .atoms = atoms }, "builtin:sto-3g", 0, 1, gpa);
    defer sys.deinit(gpa);

    var H = try zinq.tensor.Matrix(f64).initZero(6, 6, gpa);
    defer H.deinit(gpa);

    H.ptr(0, 0).*, H.ptr(3, 3).*, H.ptr(0, 3).*, H.ptr(3, 0).* = .{ constant, constant, -constant, -constant };

    var result = try zinq.frequency_analysis.calculateHarmonicFrequencies(f64, H, sys, gpa);
    defer result.deinit(gpa);

    for (freqs, result.data) |*freq, value| freq.* = zinq.constants.AU2CM * value;
}

/// Calculates the ascending HF/STO-3G harmonic wavenumbers in cm^-1.
fn calculateWavenumbers(atoms: []const zinq.molecular_system.Atom, freqs: []f64) !void {
    const opt = zinq.hartree_fock.Options{
        .system = .{ .atoms = atoms },
        .basis = "builtin:sto-3g",
        .hessian = .{ .seminumeric = .{ .threshold = 1e-12 } },
        .threshold = 1e-12,
    };

    var res = try zinq.electronic_structure.run(f64, std.testing.io, opt, false, gpa);
    defer res.deinit(gpa);

    var result = try zinq.frequency_analysis.calculateHarmonicFrequencies(f64, res.hess[0], res.ints.sys, gpa);
    defer result.deinit(gpa);

    try std.testing.expectEqual(freqs.len, result.length());

    for (freqs, result.data) |*freq, value| freq.* = zinq.constants.AU2CM * value;
}
