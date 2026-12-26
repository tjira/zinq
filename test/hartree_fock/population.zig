//! Tests of the Mulliken and Löwdin atomic charges and the Mayer and Wiberg bond orders of the Hartree-Fock density.

const std = @import("std");
const zinq = @import("zinq");

const gpa = std.testing.allocator;

const Atom = @import("../molecules.zig").Atom;
const h2 = @import("../molecules.zig").h2;
const minimum_water = @import("../molecules.zig").minimum_water;
const nitrogen = @import("../molecules.zig").nitrogen;
const run = @import("../support.zig").solve;
const symmetric_water = @import("../molecules.zig").symmetric_water;

/// Largest accepted deviation of charges and bond orders that are equal in exact arithmetic.
const TOLERANCE = 1e-12;

// The numbers are stored from Zinq and were reproduced by a separate program with its own integral code.
test "Mulliken and Löwdin Charges and Mayer and Wiberg Bond Orders of Water Match Stored Reference Values (STO-3G)" {
    var res = try solve(&minimum_water, 0, 1, false);
    defer res.deinit(gpa);

    try std.testing.expectApproxEqAbs(-0.33052988478523, res.properties.mulliken.?.at(0), TOLERANCE);

    try std.testing.expectApproxEqAbs(0.96418560214093, res.properties.mayer.?.at(0, 1), TOLERANCE);
    try std.testing.expectApproxEqAbs(0.00850179142934, res.properties.mayer.?.at(1, 2), TOLERANCE);

    try std.testing.expectApproxEqAbs(0.98636998559208, res.properties.wiberg.?.at(0, 1), TOLERANCE);
    try std.testing.expectApproxEqAbs(0.00022582727175, res.properties.wiberg.?.at(1, 2), TOLERANCE);

    try std.testing.expectApproxEqAbs(-0.23155257828572, res.properties.lowdin.?.at(0), TOLERANCE);
}

// Both analyses only divide the electrons among the atoms.
test "Mulliken and Löwdin Charges Sum to 0 for Water and to 1 for Its Cation (STO-3G)" {
    for ([_]i32{ 0, 1 }, [_]u32{ 1, 2 }) |charge, multiplicity| {
        var res = try solve(&minimum_water, charge, multiplicity, true);
        defer res.deinit(gpa);

        for ([_]zinq.tensor.Vector(f64){ res.properties.mulliken.?, res.properties.lowdin.? }) |charges| {
            var sum: f64 = 0;

            for (charges.data) |value| sum += value;

            try std.testing.expectApproxEqAbs(@as(f64, @floatFromInt(charge)), sum, TOLERANCE);
        }
    }
}

// The mirror symmetry exchanges the hydrogen atoms, and oxygen attracts electrons.
test "Symmetric Water Has a Negative Oxygen, Equal Hydrogen Charges, and Equal O-H Bond Orders (STO-3G)" {
    var res = try solve(&symmetric_water, 0, 1, false);
    defer res.deinit(gpa);

    for ([_]zinq.tensor.Vector(f64){ res.properties.mulliken.?, res.properties.lowdin.? }) |charges| {
        try std.testing.expect(charges.at(0) < 0);

        try std.testing.expectApproxEqAbs(charges.at(1), charges.at(2), TOLERANCE);
    }

    for ([_]zinq.tensor.Matrix(f64){ res.properties.mayer.?, res.properties.wiberg.? }) |orders| {
        try std.testing.expectApproxEqAbs(orders.at(0, 1), orders.at(0, 2), TOLERANCE);
    }
}

// The coefficients of the bonding orbital follow from the symmetry alone at any bond length.
test "H2 Has Mayer and Wiberg Bond Orders of Exactly 1 and Zero Atomic Charges (STO-3G)" {
    var res = try solve(&h2, 0, 1, false);
    defer res.deinit(gpa);

    for ([_]zinq.tensor.Matrix(f64){ res.properties.mayer.?, res.properties.wiberg.? }) |orders| {
        try std.testing.expectApproxEqAbs(1, orders.at(0, 1), TOLERANCE);
    }

    for ([_]zinq.tensor.Vector(f64){ res.properties.mulliken.?, res.properties.lowdin.? }) |charges| {
        try std.testing.expectApproxEqAbs(0, charges.at(0), TOLERANCE);
    }
}

// The lone pairs contribute slightly to the sigma bond, so only the rounded value is compared.
test "N2 Has Mayer and Wiberg Bond Orders of a Triple Bond (STO-3G)" {
    var res = try solve(&nitrogen, 0, 1, false);
    defer res.deinit(gpa);

    for ([_]zinq.tensor.Matrix(f64){ res.properties.mayer.?, res.properties.wiberg.? }) |orders| {
        try std.testing.expectEqual(3, @round(orders.at(0, 1)));
    }
}

// The generalized bond orders carry a factor of 2 for the separate sums over the spins.
test "Charges and Bond Orders of Water Are the Same for Generalized and Restricted Hartree-Fock (STO-3G)" {
    var restricted = try solve(&minimum_water, 0, 1, false);
    defer restricted.deinit(gpa);

    var generalized = try solve(&minimum_water, 0, 1, true);
    defer generalized.deinit(gpa);

    inline for (.{ "mulliken", "lowdin", "mayer", "wiberg" }) |name| {
        for (@field(restricted.properties, name).?.data, @field(generalized.properties, name).?.data) |r, g| {
            try std.testing.expectApproxEqAbs(r, g, TOLERANCE);
        }
    }
}

/// Solves the Hartree-Fock equations in the STO-3G basis and requests all population analyses.
fn solve(atoms: []const Atom, charge: i32, multiplicity: u32, generalized: bool) !zinq.hartree_fock.Result(f64) {
    const opt = zinq.hartree_fock.Options{
        .system = .{ .atoms = atoms },
        .basis = "builtin:sto-3g",
        .charge = charge,
        .generalized = if (generalized) .{} else null,
        .lowdin = true,
        .mayer = true,
        .mulliken = true,
        .multiplicity = multiplicity,
        .threshold = 1e-12,
        .wiberg = true,
    };

    return try run(opt);
}
