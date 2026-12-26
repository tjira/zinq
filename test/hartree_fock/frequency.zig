//! Tests of the harmonic vibrational analysis: number of modes, removal of rigid motion, isolated oscillators, and saddle points.

const std = @import("std");
const zinq = @import("zinq");

const MolecularSystem = zinq.molecular_system.MolecularSystem(f64);

const gpa = std.testing.allocator;

const run = @import("../support.zig").solve;
const water = @import("../molecules.zig").minimum_water;

/// Largest accepted deviation in cm^-1 of the wavenumbers of a model oscillator from the exact ones.
const TOLERANCE = 1e-11;

/// Largest accepted deviation in cm^-1 caused by the finite differences and by the rounding of the stationary geometries.
const DIFFERENCE_TOLERANCE = 1e-3;

/// Hydrogen molecule at the HF/STO-3G minimum in angstrom.
const h2 = [_]zinq.molecular_system.Atom{
    // zig fmt: off
    .{ .element = "H", .coordinates = .{ 0.14388500990239, 0.00000000000000, 0.00000000000000 } },
    .{ .element = "H", .coordinates = .{ 0.85611498941920, 0.00000000000000, 0.00000000000000 } },
    // zig fmt: on
};

// From 9 degrees of freedom 3 translations and 3 rotations are projected out.
test "Water Has 6 Zero Rigid-Body Modes and 3 Real Vibrations at Its Minimum (STO-3G)" {
    var res = try solve(&water);
    defer res.deinit(gpa);

    const freqs = res.freqs[0].data;

    for (freqs[0..6]) |freq| try std.testing.expectApproxEqAbs(0, zinq.constants.AU2CM * freq, DIFFERENCE_TOLERANCE);

    for (freqs[6..]) |freq| try std.testing.expect(zinq.constants.AU2CM * freq > 2000 and zinq.constants.AU2CM * freq < 4500);
}

// The rotation about the molecular axis does not move any atom.
test "Linear H2 Has 5 Zero Rigid-Body Modes and 1 Real Vibration at Its Minimum (STO-3G)" {
    var res = try solve(&h2);
    defer res.deinit(gpa);

    const freqs = res.freqs[0].data;

    for (freqs[0..5]) |freq| try std.testing.expectApproxEqAbs(0, zinq.constants.AU2CM * freq, DIFFERENCE_TOLERANCE);

    try std.testing.expect(zinq.constants.AU2CM * freqs[5] > 5000 and zinq.constants.AU2CM * freqs[5] < 6000);
}

// The squared frequencies are the eigenvalues of the mass-weighted Hessian, whose trace the projection does not change at a minimum.
test "Squared Wavenumbers of Water Sum to the Trace of the Mass-Weighted Hessian at Its Minimum (STO-3G)" {
    var res = try solve(&water);
    defer res.deinit(gpa);

    var trace: f64, var sum: f64 = .{ 0, 0 };

    for (0..res.hess[0].nrow()) |i| trace += res.hess[0].at(i, i) / zinq.constants.AN2M.get(water[i / 3].element).?;

    for (res.freqs[0].data) |freq| sum += freq * freq;

    try std.testing.expectApproxEqAbs(zinq.constants.AU2CM * @sqrt(trace), zinq.constants.AU2CM * @sqrt(sum), DIFFERENCE_TOLERANCE);
}

// Two masses on a spring have the reduced mass m1 m2 / (m1 + m2), which checks the masses and units without quantum chemistry.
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

// An imaginary frequency is printed as a negative number and comes first.
test "Negative Model Force Constant of H2 Is Reported as an Imaginary (Negative) Frequency" {
    var freqs: [6]f64 = undefined;

    try calculateModelWavenumbers(&h2, -0.4, &freqs);

    const mass = zinq.constants.AN2M.get("H").? / 2;

    try std.testing.expectApproxEqAbs(-zinq.constants.AU2CM * @sqrt(0.4 / mass), freqs[0], TOLERANCE);
}

// Planar ammonia is the transition state between the two mirror images of pyramidal ammonia.
test "Planar Ammonia Has Exactly One Imaginary Frequency, 6 Zero Modes, and 5 Real Vibrations at Its Saddle Point (STO-3G)" {
    const length = 1.00547936992513;

    var ammonia: [4]zinq.molecular_system.Atom = undefined;

    ammonia[0] = .{ .element = "N", .coordinates = .{ 0, 0, 0 } };

    for (ammonia[1..], 0..) |*atom, i| {
        const angle = 2 * std.math.pi * @as(f64, @floatFromInt(i)) / 3;

        atom.* = .{ .element = "H", .coordinates = .{ length * @cos(angle), length * @sin(angle), 0 } };
    }

    var res = try solve(&ammonia);
    defer res.deinit(gpa);

    const freqs = res.freqs[0].data;

    try std.testing.expect(zinq.constants.AU2CM * freqs[0] < -100);

    for (freqs[1..7]) |freq| try std.testing.expectApproxEqAbs(0, zinq.constants.AU2CM * freq, DIFFERENCE_TOLERANCE);

    for (freqs[7..]) |freq| try std.testing.expect(zinq.constants.AU2CM * freq > 1000);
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

/// Solves the HF/STO-3G equations with the Hessian and the harmonic frequencies.
fn solve(atoms: []const zinq.molecular_system.Atom) !zinq.hartree_fock.Result(f64) {
    const opt = zinq.hartree_fock.Options{
        .system = .{ .atoms = atoms },
        .basis = "builtin:sto-3g",
        .frequency = .{},
        .hessian = .{ .seminumeric = .{ .threshold = 1e-12 } },
        .threshold = 1e-12,
    };

    return try run(opt);
}
