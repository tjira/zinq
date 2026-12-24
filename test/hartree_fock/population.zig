//! Tests of the Mulliken and Löwdin atomic charges and the Mayer and Wiberg bond orders of the Hartree-Fock density.

const std = @import("std");
const zinq = @import("zinq");

const gpa = std.testing.allocator;

/// Largest accepted deviation of charges and bond orders that are equal in exact arithmetic.
const TOLERANCE = 1e-10;

/// Water at the HF/STO-3G minimum in angstrom.
const water = [_]zinq.molecular_system.Atom{
    // zig fmt: off
    .{ .element = "O", .coordinates = .{ -0.04258450997111, -0.01476388998998, -0.01697828998848 } },
    .{ .element = "H", .coordinates = .{  0.65343267955670, -0.51640034964967,  0.47581993967720 } },
    .{ .element = "H", .coordinates = .{  0.38535181973857,  0.87626423940553, -0.06024164995913 } },
    // zig fmt: on
};

/// Atomic charges and bond orders of all implemented population analyses.
const Populations = struct {
    mulliken: zinq.tensor.Vector(f64),

    lowdin: zinq.tensor.Vector(f64),
    wiberg: zinq.tensor.Matrix(f64),

    mayer: zinq.tensor.Matrix(f64),

    /// Runs the Hartree-Fock calculation in the STO-3G basis and analyses its density.
    fn init(atoms: []const zinq.molecular_system.Atom, charge: i32, multiplicity: u32, generalized: bool) !@This() {
        const opt = zinq.hartree_fock.Options{
            .system = .{ .atoms = atoms },
            .basis = "builtin:sto-3g",
            .charge = charge,
            .generalized = if (generalized) .{} else null,
            .multiplicity = multiplicity,
            .threshold = 1e-12,
        };

        var res = try zinq.electronic_structure.run(f64, std.testing.io, opt, false, gpa);
        defer res.deinit(gpa);

        const sys, const P, const S = .{ res.ints.sys, res.P_ao, res.ints.S.? };

        var mulliken = try zinq.population_analysis.mulliken(f64, sys, P, S, gpa);
        errdefer mulliken.deinit(gpa);

        var lowdin = try zinq.population_analysis.lowdin(f64, sys, P, S, gpa);
        errdefer lowdin.deinit(gpa);

        var mayer = try zinq.population_analysis.mayer(f64, sys, P, S, gpa);
        errdefer mayer.deinit(gpa);

        const wiberg = try zinq.population_analysis.wiberg(f64, sys, P, S, gpa);

        return .{ .mulliken = mulliken, .lowdin = lowdin, .mayer = mayer, .wiberg = wiberg };
    }

    /// Frees the charges and bond orders.
    fn deinit(self: *@This()) void {
        self.mulliken.deinit(gpa);

        self.lowdin.deinit(gpa);
        self.wiberg.deinit(gpa);

        self.mayer.deinit(gpa);
    }
};

// Compares the charges and bond orders of water with numbers stored from Zinq, which a separate Hartree-Fock program with its own integral code reproduced. They are determined uniquely by the density and overlap matrices, so the test notices any change of the formulas, including those that keep the sums and symmetries checked by the other tests.
test "Mulliken and Löwdin Charges and Mayer and Wiberg Bond Orders of Water Match Stored Reference Values (STO-3G)" {
    var pop = try Populations.init(&water, 0, 1, false);
    defer pop.deinit();

    try std.testing.expectApproxEqAbs(-0.33052988478523, pop.mulliken.at(0), TOLERANCE);

    try std.testing.expectApproxEqAbs(0.96418560214093, pop.mayer.at(0, 1), TOLERANCE);
    try std.testing.expectApproxEqAbs(0.00850179142934, pop.mayer.at(1, 2), TOLERANCE);

    try std.testing.expectApproxEqAbs(0.98636998559208, pop.wiberg.at(0, 1), TOLERANCE);
    try std.testing.expectApproxEqAbs(0.00022582727175, pop.wiberg.at(1, 2), TOLERANCE);

    try std.testing.expectApproxEqAbs(-0.23155257828572, pop.lowdin.at(0), TOLERANCE);
}

// Sums the atomic charges of water and of its cation. Both analyses only divide the electrons among the atoms without losing any of them, so the sum of the nuclear charges minus the electrons must equal the total charge of the molecule, whatever the density is.
test "Mulliken and Löwdin Charges Sum to 0 for Water and to 1 for Its Cation (STO-3G)" {
    for ([_]i32{ 0, 1 }, [_]u32{ 1, 2 }) |charge, multiplicity| {
        var pop = try Populations.init(&water, charge, multiplicity, true);
        defer pop.deinit();

        for ([_]zinq.tensor.Vector(f64){ pop.mulliken, pop.lowdin }) |charges| {
            var sum: f64 = 0;

            for (charges.data) |value| sum += value;

            try std.testing.expectApproxEqAbs(@as(f64, @floatFromInt(charge)), sum, TOLERANCE);
        }
    }
}

// Analyses water with two equivalent hydrogen atoms. The mirror symmetry exchanges them, so their charges and their bonds to oxygen must be equal, and oxygen is much more electronegative than hydrogen and attracts electrons, so its charge must be negative.
test "Symmetric Water Has a Negative Oxygen, Equal Hydrogen Charges, and Equal O-H Bond Orders (STO-3G)" {
    const symmetric = [_]zinq.molecular_system.Atom{
        // zig fmt: off
        .{ .element = "O", .coordinates = .{ 0.000,  0.000,  0.117 } },
        .{ .element = "H", .coordinates = .{ 0.000,  0.757, -0.470 } },
        .{ .element = "H", .coordinates = .{ 0.000, -0.757, -0.470 } },
        // zig fmt: on
    };

    var pop = try Populations.init(&symmetric, 0, 1, false);
    defer pop.deinit();

    for ([_]zinq.tensor.Vector(f64){ pop.mulliken, pop.lowdin }) |charges| {
        try std.testing.expect(charges.at(0) < 0);

        try std.testing.expectApproxEqAbs(charges.at(1), charges.at(2), TOLERANCE);
    }

    for ([_]zinq.tensor.Matrix(f64){ pop.mayer, pop.wiberg }) |orders| {
        try std.testing.expectApproxEqAbs(orders.at(0, 1), orders.at(0, 2), TOLERANCE);
    }
}

// Analyses H2 with one basis function on each atom. The two electrons occupy the symmetric combination of the two functions, whose coefficients follow from the symmetry alone, and inserting them into the formulas gives a bond order of exactly 1 at any bond length, as expected for a single bond. The atoms are identical, so each must hold exactly one electron and be neutral.
test "H2 Has Mayer and Wiberg Bond Orders of Exactly 1 and Zero Atomic Charges (STO-3G)" {
    const hydrogen = [_]zinq.molecular_system.Atom{
        // zig fmt: off
        .{ .element = "H", .coordinates = .{ 0.00, 0.00, 0.00 } },
        .{ .element = "H", .coordinates = .{ 0.00, 0.00, 0.74 } },
        // zig fmt: on
    };

    var pop = try Populations.init(&hydrogen, 0, 1, false);
    defer pop.deinit();

    for ([_]zinq.tensor.Matrix(f64){ pop.mayer, pop.wiberg }) |orders| try std.testing.expectApproxEqAbs(1, orders.at(0, 1), TOLERANCE);

    for ([_]zinq.tensor.Vector(f64){ pop.mulliken, pop.lowdin }) |charges| try std.testing.expectApproxEqAbs(0, charges.at(0), TOLERANCE);
}

// Rounds the bond orders of N2 to whole numbers. Its electronic structure contains one sigma and two pi bonds, so the bond order must be close to 3. The value does not have to be a whole number because the lone pairs contribute slightly to the sigma bond order, therefore only the rounded value is compared.
test "N2 Has Mayer and Wiberg Bond Orders of a Triple Bond (STO-3G)" {
    const nitrogen = [_]zinq.molecular_system.Atom{
        // zig fmt: off
        .{ .element = "N", .coordinates = .{ 0.00, 0.00, 0.00 } },
        .{ .element = "N", .coordinates = .{ 0.00, 0.00, 1.10 } },
        // zig fmt: on
    };

    var pop = try Populations.init(&nitrogen, 0, 1, false);
    defer pop.deinit();

    for ([_]zinq.tensor.Matrix(f64){ pop.mayer, pop.wiberg }) |orders| try std.testing.expectEqual(3, @round(orders.at(0, 1)));
}

// Compares all charges and bond orders from the spatial density of the restricted method with those from the spin-orbital density of the generalized method. Both describe the same closed-shell state, and the generalized bond orders carry a factor of 2 for the separate sums over the spins, so the test confirms that the populations do not depend on the representation.
test "Charges and Bond Orders of Water Are the Same for Generalized and Restricted Hartree-Fock (STO-3G)" {
    var restricted = try Populations.init(&water, 0, 1, false);
    defer restricted.deinit();

    var generalized = try Populations.init(&water, 0, 1, true);
    defer generalized.deinit();

    inline for (.{ "mulliken", "lowdin", "mayer", "wiberg" }) |name| {
        for (@field(restricted, name).data, @field(generalized, name).data) |r, g| try std.testing.expectApproxEqAbs(r, g, TOLERANCE);
    }
}
