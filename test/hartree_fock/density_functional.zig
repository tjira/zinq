//! Tests of density functional theory: the analytic exchange energy, reference values, equivalent algorithms, and invariance to rotations.

const std = @import("std");
const zinq = @import("zinq");

const Atom = @import("../molecules.zig").Atom;
const Files = @import("../support.zig").Files;
const changed = @import("../support.zig").changed;
const energyOf = @import("../support.zig").energyOf;
const expectSameEnergy = @import("../support.zig").expectSameEnergy;
const helium_pair = @import("../molecules.zig").helium_pair;
const hydrogen = @import("../molecules.zig").hydrogen;

/// Largest accepted deviation in Eh of energies that are equal in exact arithmetic.
const TOLERANCE = 1e-11;

/// Largest accepted deviation in Eh from the exact integral of the exchange energy, given by the error of the grid.
const GRID_TOLERANCE = 1e-8;

/// Largest accepted change in Eh of the energy under a rotation, which moves the points of the grid relative to the molecule.
const ROTATION_TOLERANCE = 1e-8;

/// Largest accepted deviation in Eh from the reference values, given by the error of the fine grid.
const REFERENCE_TOLERANCE = 1e-11;

/// Water with one hydrogen atom on an axis in angstrom.
const water = [_]Atom{
    // zig fmt: off
    .{ .element = "O", .coordinates = .{  0.00, 0.00, 0.00 } },
    .{ .element = "H", .coordinates = .{  0.96, 0.00, 0.00 } },
    .{ .element = "H", .coordinates = .{ -0.24, 0.93, 0.00 } },
    // zig fmt: on
};

/// Hybrid functionals that depend on the density and its gradient, the last one also on the kinetic energy density.
const functionals = [_][]const u8{ "hyb_gga_xc_b3lyp", "hyb_gga_xc_pbeh", "hyb_mgga_xc_tpssh" };

// The orbital cannot change, so the energies differ only by the exchange energies of its density, whose integrals are analytic.
test "Slater Exchange of a Gaussian Density Equals the Analytic Integral" {
    var files = Files.init();
    defer files.deinit();

    const exact = zinq.hartree_fock.Options{
        .system = .{ .atoms = helium_pair[0..1] },
        .basis = try files.create("he.g94", "****\nHe 0\nS 1 1.00\n  0.8 1.0\n****\n"),
    };

    const opt = changed(exact, .{ .dft = .{ .exchange = "lda_x" } });

    const pi = std.math.pi;

    const slater = -0.75 * std.math.cbrt(@as(f64, 3.0 / pi)) * std.math.pow(f64, 2, 4.0 / 3.0) * (1.6 / pi) * (1.6 / pi) *
        std.math.pow(f64, 3 * pi / 6.4, 1.5);

    const difference = try energyOf(opt) - try energyOf(exact);

    try std.testing.expectApproxEqAbs(slater + 2 * @sqrt(0.8 / pi), difference, GRID_TOLERANCE);
}

// The separate program minimizes the energy directly without the potential, so the potential must be the exact derivative.
test "Energies of H2 with Three Exchange Functionals Match Independent Reference Values (6-31G)" {
    const references = [_]struct { []const u8, f64 }{
        // zig fmt: off
        .{ "lda_x",       -1.03861778675869 },
        .{ "gga_x_pbe",   -1.11876521378282 },
        .{ "mgga_x_tpss", -1.13356556368956 },
        // zig fmt: on
    };

    const atoms = hydrogen(1.4);

    for (references) |reference| {
        const functional, const energy = reference;

        var opt = inputOf(&atoms, functional);

        opt.dft = .{ .exchange = functional, .grid = .{ .radial = 150, .angular = 974 } };

        try std.testing.expectApproxEqAbs(energy, try energyOf(opt), REFERENCE_TOLERANCE);
    }
}

// The exact exchange with its fraction must not depend on the way the integrals are handled.
test "Integral-Direct Energy of Water Equals the In-Core Energy for Hybrid Functionals (6-31G)" {
    for (functionals) |functional| {
        const opt = inputOf(&water, functional);

        try expectSameEnergy(opt, changed(opt, .{ .integral_direct = .{} }), TOLERANCE);
    }
}

// The angle is not a symmetry of the angular grids, so only the error of the grid may change the energy.
test "Energy of Water Does Not Change Under a Rotation for Hybrid Functionals (6-31G)" {
    const c, const s = .{ @cos(0.7), @sin(0.7) };

    var rotated = water;

    for (&rotated) |*atom| {
        const x, const y, const z = atom.coordinates;

        atom.coordinates = .{ c * x - s * y, c * (s * x + c * y) - s * z, s * (s * x + c * y) + c * z };
    }

    for (functionals) |functional| {
        const opt = changed(inputOf(&water, functional), .{ .dft = .{ .grid = .{ .angular = 590 } } });

        try expectSameEnergy(opt, changed(opt, .{ .system = .{ .atoms = &rotated } }), ROTATION_TOLERANCE);
    }
}

/// Returns the tightly converged calculation of the molecule with the functional.
fn inputOf(atoms: []const Atom, functional: []const u8) zinq.hartree_fock.Options {
    return .{ .system = .{ .atoms = atoms }, .basis = "builtin:6-31g", .dft = .{ .exchange_correlation = functional }, .threshold = 1e-12 };
}
