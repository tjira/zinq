//! Tests that the matrices and the electron density written by a Hartree-Fock calculation are complete.

const std = @import("std");
const zinq = @import("zinq");

const gpa = std.testing.allocator;

const Files = @import("../support.zig").Files;
const h2 = @import("../molecules.zig").h2;
const solve = @import("../support.zig").solve;

/// Largest accepted deviation of numbers read from a file, which holds 14 decimals.
const TOLERANCE = 1e-13;

/// Largest accepted deviation of the number of electrons, given by the spacing of the grid.
const ELECTRON_TOLERANCE = 1e-4;

// The density summed over the grid and multiplied by the volume of a point gives the number of electrons.
test "Written Matrices Match the Result and the Written Density of H2 Contains Two Electrons (6-31G)" {
    var files = Files.init();
    defer files.deinit();

    const cube = zinq.cube.CubeWrite{ .density = try files.path("density.cube") };

    const paths = .{ try files.path("C.mat"), try files.path("P.mat"), try files.path("F.mat") };

    const opt = zinq.hartree_fock.Options{
        .system = .{ .atoms = &h2 },
        .basis = "builtin:6-31g",
        .write = .{ .coefficients = paths[0], .density = paths[1], .fock = paths[2], .cube = cube },
    };

    var res = try solve(opt);
    defer res.deinit(gpa);

    inline for (.{ res.C_mo, res.P_ao, res.F_ao }, paths) |expected, path| try files.expectTensor(expected, path, TOLERANCE);

    const text = try std.Io.Dir.cwd().readFileAlloc(std.testing.io, cube.density.?, files.arena.allocator(), .unlimited);

    var lines = std.mem.splitScalar(u8, text, '\n');

    for (0..6 + h2.len) |_| _ = lines.next();

    var values = std.mem.tokenizeAny(u8, lines.rest(), " \n");

    var sum: f64 = 0;

    while (values.next()) |value| sum += try std.fmt.parseFloat(f64, value);

    try std.testing.expectApproxEqAbs(2, sum * std.math.pow(f64, cube.spacing, 3), ELECTRON_TOLERANCE);
}
