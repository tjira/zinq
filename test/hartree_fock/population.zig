//! Tests of the Mulliken and Löwdin atomic charges and the Mayer and Wiberg bond orders of the Hartree-Fock density.

const std = @import("std");
const zinq = @import("zinq");

const gpa = std.testing.allocator;

/// Largest accepted deviation of charges and bond orders that are equal in exact arithmetic.
const TOLERANCE = 1e-8;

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

test "Mulliken and Löwdin Charges and Mayer and Wiberg Bond Orders of Water Match Stored Zinq Values (STO-3G)" {
    var pop = try Populations.init(&water, 0, 1, false);
    defer pop.deinit();

    try std.testing.expectApproxEqAbs(-0.3305298848381675, pop.mulliken.at(0), TOLERANCE);

    try std.testing.expectApproxEqAbs(0.9641856021324611, pop.mayer.at(0, 1), TOLERANCE);
    try std.testing.expectApproxEqAbs(0.0085017914290628, pop.mayer.at(1, 2), TOLERANCE);

    try std.testing.expectApproxEqAbs(0.9863699855869255, pop.wiberg.at(0, 1), TOLERANCE);
    try std.testing.expectApproxEqAbs(0.0002258272716871, pop.wiberg.at(1, 2), TOLERANCE);

    try std.testing.expectApproxEqAbs(-0.2315525783308345, pop.lowdin.at(0), TOLERANCE);
}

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

test "Charges and Bond Orders of Water Are the Same for Generalized and Restricted Hartree-Fock (STO-3G)" {
    var restricted = try Populations.init(&water, 0, 1, false);
    defer restricted.deinit();

    var generalized = try Populations.init(&water, 0, 1, true);
    defer generalized.deinit();

    inline for (.{ "mulliken", "lowdin", "mayer", "wiberg" }) |name| {
        for (@field(restricted, name).data, @field(generalized, name).data) |r, g| try std.testing.expectApproxEqAbs(r, g, TOLERANCE);
    }
}
