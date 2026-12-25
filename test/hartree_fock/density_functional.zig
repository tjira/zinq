//! Tests of density functional theory: the analytic exchange energy, reference values, equivalent algorithms, and invariance to rotations.

const std = @import("std");
const zinq = @import("zinq");

const gpa = std.testing.allocator;

const energyOf = @import("../support.zig").energyOf;
const hydrogen = @import("../molecules.zig").hydrogen;
const tmpPath = @import("../support.zig").tmpPath;

/// Largest accepted deviation in Eh of energies that are equal in exact arithmetic.
const TOLERANCE = 1e-11;

/// Largest accepted deviation in Eh from the exact integral of the exchange energy, given by the error of the grid.
const GRID_TOLERANCE = 1e-8;

/// Largest accepted change in Eh of the energy under a rotation, which moves the points of the grid relative to the molecule.
const ROTATION_TOLERANCE = 1e-8;

/// Largest accepted deviation in Eh from the reference values, given by the error of the fine grid.
const REFERENCE_TOLERANCE = 1e-11;

/// Water with one hydrogen atom on an axis in angstrom.
const water = [_]zinq.molecular_system.Atom{
    // zig fmt: off
    .{ .element = "O", .coordinates = .{  0.00, 0.00, 0.00 } },
    .{ .element = "H", .coordinates = .{  0.96, 0.00, 0.00 } },
    .{ .element = "H", .coordinates = .{ -0.24, 0.93, 0.00 } },
    // zig fmt: on
};

/// Hybrid functionals that depend on the density and its gradient, the last one also on the kinetic energy density.
const functionals = [_][]const u8{ "hyb_gga_xc_b3lyp", "hyb_gga_xc_pbeh", "hyb_mgga_xc_tpssh" };

// Compares the exchange energy of helium with a single Gaussian function with the exact integral. The orbital cannot change, so the energies with the Slater exchange and with the Hartree-Fock exchange differ only by the two exchange energies. Both are known for the density 2 (2a/pi)^(3/2) exp(-2ar^2): the Hartree-Fock one is minus half of the repulsion of the density with itself, which is 4 sqrt(a/pi), and the Slater one is the integral of the density to the power 4/3.
test "Slater Exchange of a Gaussian Density Equals the Analytic Integral" {
    var tmp = std.testing.tmpDir(.{});
    defer tmp.cleanup();

    try tmp.dir.writeFile(std.testing.io, .{ .sub_path = "he.g94", .data = "****\nHe 0\nS 1 1.00\n  0.8 1.0\n****\n" });

    const path = try tmpPath(tmp, "he.g94", gpa);
    defer gpa.free(path);

    const helium = [_]zinq.molecular_system.Atom{.{ .element = "He", .coordinates = .{ 0, 0, 0 } }};

    var opt = zinq.hartree_fock.Options{ .system = .{ .atoms = &helium }, .basis = path };

    const exact = try energyOf(opt);

    opt.dft = .{ .exchange = "lda_x" };

    const pi = std.math.pi;

    const slater = -0.75 * std.math.cbrt(@as(f64, 3.0 / pi)) * std.math.pow(f64, 2, 4.0 / 3.0) * (1.6 / pi) * (1.6 / pi) *
        std.math.pow(f64, 3 * pi / 6.4, 1.5);

    try std.testing.expectApproxEqAbs(slater + 2 * @sqrt(0.8 / pi), try energyOf(opt) - exact, GRID_TOLERANCE);
}

// Compares the energies of H2 with numbers from a separate program for exchange functionals of the density, of its gradient, and of the kinetic energy density. That program does not use the potential of the functional or the atomic grid as Zinq does, but minimizes the energy directly with respect to the only free parameter of the orbital and integrates it in spheroidal coordinates. The energies therefore agree only if the potential is the exact derivative of the energy, because a wrong one converges to another orbital with a higher energy.
test "Energies of H2 with Three Exchange Functionals Match Independent Reference Values (6-31G)" {
    const references = [_]struct { []const u8, f64 }{
        .{ "lda_x", -1.03861778675869 },

        .{ "gga_x_pbe", -1.11876521378282 },

        .{ "mgga_x_tpss", -1.13356556368956 },
    };

    const atoms = hydrogen(1.4);

    for (references) |reference| {
        const functional, const energy = reference;

        var opt = inputOf(&atoms, functional);

        opt.dft = .{ .exchange = functional, .grid = .{ .radial = 150, .angular = 974 } };

        try std.testing.expectApproxEqAbs(energy, try energyOf(opt), REFERENCE_TOLERANCE);
    }
}

// Compares energies with integrals recomputed in every iteration with the ones with stored integrals for three hybrid functionals. The exchange-correlation part is the same, and the exact exchange with its fraction must not depend on the way the integrals are handled.
test "Integral-Direct Energy of Water Equals the In-Core Energy for Hybrid Functionals (6-31G)" {
    for (functionals) |functional| {
        var opt = inputOf(&water, functional);

        const stored = try energyOf(opt);

        opt.integral_direct = .{};

        try std.testing.expectApproxEqAbs(stored, try energyOf(opt), TOLERANCE);
    }
}

// Rotates water by an angle that is not a symmetry of the angular grids. The energy of a molecule does not depend on its orientation, and only the finite grid breaks this symmetry slightly, so a finer grid than the default one is used. Wrong density gradients or kinetic energy densities, which use the derivatives of the functions, would change the energy much more.
test "Energy of Water Does Not Change Under a Rotation for Hybrid Functionals (6-31G)" {
    const c, const s = .{ @cos(0.7), @sin(0.7) };

    var rotated = water;

    for (&rotated) |*atom| {
        const x, const y, const z = atom.coordinates;

        atom.coordinates = .{ c * x - s * y, c * (s * x + c * y) - s * z, s * (s * x + c * y) + c * z };
    }

    for (functionals) |functional| {
        var opt = inputOf(&water, functional);

        opt.dft.?.grid.angular = 590;

        const energy = try energyOf(opt);

        opt.system.atoms = &rotated;

        try std.testing.expectApproxEqAbs(energy, try energyOf(opt), ROTATION_TOLERANCE);
    }
}

/// Returns the tightly converged calculation of the molecule with the functional.
fn inputOf(atoms: []const zinq.molecular_system.Atom, functional: []const u8) zinq.hartree_fock.Options {
    return .{ .system = .{ .atoms = atoms }, .basis = "builtin:6-31g", .dft = .{ .exchange_correlation = functional }, .threshold = 1e-12 };
}
