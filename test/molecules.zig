//! Molecular geometries in angstrom shared by the tests and the rigid motions that leave their properties unchanged.

const zinq = @import("zinq");

/// Element and position in angstrom of an atom.
pub const Atom = zinq.molecular_system.Atom;

/// Hydrogen molecule close to its equilibrium geometry.
pub const h2 = [_]Atom{
    // zig fmt: off
    .{ .element = "H", .coordinates = .{ 0.00, 0.00, 0.00 } },
    .{ .element = "H", .coordinates = .{ 0.00, 0.00, 0.74 } },
    // zig fmt: on
};

/// Hydrogen molecule stretched until its atoms no longer interact.
pub const stretched_h2 = [_]Atom{
    // zig fmt: off
    .{ .element = "H", .coordinates = .{ 0.00, 0.00, 0.00 } },
    .{ .element = "H", .coordinates = .{ 0.00, 0.00, 8.00 } },
    // zig fmt: on
};

/// Two helium atoms so far apart that they do not interact.
pub const helium_pair = [_]Atom{
    // zig fmt: off
    .{ .element = "He", .coordinates = .{ 0.00, 0.00,  0.00 } },
    .{ .element = "He", .coordinates = .{ 0.00, 0.00, 50.00 } },
    // zig fmt: on
};

/// Nitrogen molecule close to its equilibrium geometry.
pub const nitrogen = [_]Atom{
    // zig fmt: off
    .{ .element = "N", .coordinates = .{ 0.00, 0.00, 0.00 } },
    .{ .element = "N", .coordinates = .{ 0.00, 0.00, 1.10 } },
    // zig fmt: on
};

/// Hydroxyl radical close to its equilibrium geometry.
pub const hydroxyl = [_]Atom{
    // zig fmt: off
    .{ .element = "O", .coordinates = .{ 0.00, 0.00, 0.00 } },
    .{ .element = "H", .coordinates = .{ 0.00, 0.00, 0.97 } },
    // zig fmt: on
};

/// Water at the minimum of the HF/STO-3G energy in a general orientation.
pub const minimum_water = [_]Atom{
    // zig fmt: off
    .{ .element = "O", .coordinates = .{ -0.04258450997111, -0.01476388998998, -0.01697828998848 } },
    .{ .element = "H", .coordinates = .{  0.65343267955670, -0.51640034964967,  0.47581993967720 } },
    .{ .element = "H", .coordinates = .{  0.38535181973857,  0.87626423940553, -0.06024164995913 } },
    // zig fmt: on
};

/// The same water with another order of its atoms.
pub const reordered_water = [_]Atom{ minimum_water[2], minimum_water[0], minimum_water[1] };

/// Water with unequal bonds in a general orientation, on which no gradient component vanishes and no spatial orbitals are degenerate.
pub const distorted_water = [_]Atom{
    // zig fmt: off
    .{ .element = "O", .coordinates = .{  0.00, 0.00,  0.10 } },
    .{ .element = "H", .coordinates = .{  0.80, 0.10, -0.40 } },
    .{ .element = "H", .coordinates = .{ -0.30, 0.85,  0.30 } },
    // zig fmt: on
};

/// Water with slightly unequal bonds in a general orientation with the oxygen atom at the origin.
pub const centered_water = [_]Atom{
    // zig fmt: off
    .{ .element = "O", .coordinates = .{ 0.00,  0.00, 0.00 } },
    .{ .element = "H", .coordinates = .{ 0.80,  0.10, 0.50 } },
    .{ .element = "H", .coordinates = .{ 0.30, -0.85, 0.20 } },
    // zig fmt: on
};

/// Water with two equal bonds, whose twofold axis is the z axis.
pub const symmetric_water = [_]Atom{
    // zig fmt: off
    .{ .element = "O", .coordinates = .{ 0.000,  0.000,  0.117 } },
    .{ .element = "H", .coordinates = .{ 0.000,  0.757, -0.470 } },
    .{ .element = "H", .coordinates = .{ 0.000, -0.757, -0.470 } },
    // zig fmt: on
};

/// Planar formaldehyde with the C-O bond along the z axis.
pub const formaldehyde = [_]Atom{
    // zig fmt: off
    .{ .element = "C", .coordinates = .{  0.00, 0.00,  0.00 } },
    .{ .element = "O", .coordinates = .{  0.00, 0.00,  1.25 } },
    .{ .element = "H", .coordinates = .{  0.94, 0.00, -0.59 } },
    .{ .element = "H", .coordinates = .{ -0.94, 0.00, -0.59 } },
    // zig fmt: on
};

/// Returns the hydrogen molecule with the bond length in Bohr along the z axis.
pub fn hydrogen(length: f64) [2]Atom {
    return .{
        // zig fmt: off
        .{ .element = "H", .coordinates = .{ 0, 0,                              0 } },
        .{ .element = "H", .coordinates = .{ 0, 0, length / zinq.constants.A2BOHR } },
        // zig fmt: on
    };
}

/// Returns the molecule after a rotation and a translation, neither of which changes the distances between its atoms.
pub fn moved(atoms: anytype) @TypeOf(atoms) {
    var result = rotated(atoms);

    for (&result) |*atom| for (&atom.coordinates, [_]f64{ 1.5, -2.5, 0.5 }) |*x, shift| {
        x.* += shift;
    };

    return result;
}

/// Rotates a vector by fixed angles about the z axis and then about the x axis.
pub fn rotate(r: [3]f64) [3]f64 {
    const x, const y = .{ @cos(0.4) * r[0] - @sin(0.4) * r[1], @sin(0.4) * r[0] + @cos(0.4) * r[1] };

    return .{ x, @cos(1.1) * y - @sin(1.1) * r[2], @sin(1.1) * y + @cos(1.1) * r[2] };
}

/// Returns the molecule rotated about the origin.
pub fn rotated(atoms: anytype) @TypeOf(atoms) {
    var result = atoms;

    for (&result) |*atom| atom.coordinates = rotate(atom.coordinates);

    return result;
}
