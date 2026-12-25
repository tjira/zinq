//! Tests that the matrices and the electron density written by a Hartree-Fock calculation are complete.

const std = @import("std");
const zinq = @import("zinq");

const gpa = std.testing.allocator;

const expectClose = @import("../support.zig").expectClose;
const solve = @import("../support.zig").solve;
const tmpPath = @import("../support.zig").tmpPath;

/// Largest accepted deviation of numbers read from a file, which holds 14 decimals.
const TOLERANCE = 1e-13;

/// Largest accepted deviation of the number of electrons, given by the spacing of the grid.
const ELECTRON_TOLERANCE = 1e-4;

/// Hydrogen molecule close to its equilibrium geometry in angstrom.
const h2 = [_]zinq.molecular_system.Atom{
    // zig fmt: off
    .{ .element = "H", .coordinates = .{ 0.00, 0.00, 0.00 } },
    .{ .element = "H", .coordinates = .{ 0.00, 0.00, 0.74 } },
    // zig fmt: on
};

// Writes the orbitals, the density matrix, the Fock matrix, and the electron density of H2. The matrices read from the files must be the returned ones. The density on the grid summed over all points and multiplied by the volume of one of them must give the two electrons, which holds only if the density, the grid, and the order of the file are complete.
test "Written Matrices Match the Result and the Written Density of H2 Contains Two Electrons (6-31G)" {
    var tmp = std.testing.tmpDir(.{});
    defer tmp.cleanup();

    var arena = std.heap.ArenaAllocator.init(gpa);
    defer arena.deinit();

    var paths: [4][]const u8 = undefined;

    for (&paths, [_][]const u8{ "C.mat", "P.mat", "F.mat", "density.cube" }) |*path, name| {
        path.* = try tmpPath(tmp, name, arena.allocator());
    }

    const cube = zinq.cube.CubeWrite{ .density = paths[3] };

    var res = try solve(zinq.hartree_fock.Options{
        .system = .{ .atoms = &h2 },
        .basis = "builtin:6-31g",
        .write = .{ .coefficients = paths[0], .density = paths[1], .fock = paths[2], .cube = cube },
    });

    defer res.deinit(gpa);

    for ([_]zinq.tensor.Matrix(f64){ res.C_mo, res.P_ao, res.F_ao }, paths[0..3]) |expected, path| {
        const written = try zinq.read_write.readMatrix(f64, std.testing.io, path, arena.allocator());

        try std.testing.expectEqual(expected.shape, written.shape);

        try expectClose(expected.data, written.data, TOLERANCE);
    }

    const text = try tmp.dir.readFileAlloc(std.testing.io, "density.cube", arena.allocator(), .unlimited);

    var lines = std.mem.splitScalar(u8, text, '\n');

    for (0..6 + h2.len) |_| _ = lines.next();

    var values = std.mem.tokenizeAny(u8, lines.rest(), " \n");

    var sum: f64 = 0;

    while (values.next()) |value| sum += try std.fmt.parseFloat(f64, value);

    try std.testing.expectApproxEqAbs(2, sum * std.math.pow(f64, cube.spacing, 3), ELECTRON_TOLERANCE);
}
