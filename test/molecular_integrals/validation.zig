//! Tests that inconsistent integral inputs are rejected with the message naming their cause and that written files are complete.

const std = @import("std");
const zinq = @import("zinq");

const Calculate = zinq.molecular_integrals.Calculate;
const Options = zinq.molecular_integrals.Options;

const gpa = std.testing.allocator;

const Files = @import("../support.zig").Files;
const changed = @import("../support.zig").changed;
const expectFailure = @import("../support.zig").expectFailure;
const expectFailures = @import("../support.zig").expectFailures;
const h2 = @import("../molecules.zig").h2;
const solve = @import("../support.zig").solve;

/// Largest accepted deviation of integrals read from a file, which holds 14 decimals.
const TOLERANCE = 1e-14;

/// Valid input from which every rejected input differs in the tested options only.
const valid = Options{ .system = .{ .atoms = &h2 }, .basis = "builtin:sto-3g" };

/// Calculation of every available integral and derivative.
const everything = Calculate{
    .coulomb_2c = true,
    .coulomb_3c = true,
    .coulomb_ri = true,
    .overlap_d1 = true,
    .kinetic_d1 = true,
    .nuclear_d1 = true,
    .coulomb_d1 = true,

    .hamiltonian_d1 = true,

    .coulomb_2c_d1 = true,
    .coulomb_3c_d1 = true,
    .coulomb_ri_d1 = true,
};

// Integrals that are not requested must be null.
test "Only the Requested Integrals Are Returned" {
    for ([_]Calculate{ .{}, everything }) |calculate| {
        var res = try solve(changed(valid, .{ .calculate = calculate, .aux_basis = "builtin:cc-pvdz-rifit" }));
        defer res.deinit(gpa);

        inline for (zinq.molecular_integrals.integral_table) |entry| {
            try std.testing.expectEqual(@field(calculate, entry.name), @field(res, entry.field) != null);
        }
    }
}

// An exchanged name in the table of integrals would be noticed.
test "Every Written File Holds the Returned Integrals" {
    var files = Files.init();
    defer files.deinit();

    var opt = changed(valid, .{ .calculate = everything, .aux_basis = "builtin:cc-pvdz-rifit" });

    inline for (zinq.molecular_integrals.integral_table) |entry| {
        @field(opt.write, entry.name) = try files.path(entry.file);
    }

    var res = try solve(opt);
    defer res.deinit(gpa);

    inline for (zinq.molecular_integrals.integral_table) |entry| {
        try files.expectTensor(@field(res, entry.field).?, @field(opt.write, entry.name).?, TOLERANCE);
    }
}

// Each of the sixteen kinds has its own option in three places of the input.
test "Printing or Writing Integrals That Are Not Calculated Is Rejected" {
    const names = [_][]const u8{
        "OVERLAP INTEGRALS",
        "KINETIC INTEGRALS",
        "NUCLEAR INTEGRALS",
        "HAMILTONIAN INTEGRALS",
        "COULOMB INTEGRALS",
        "COULOMB 2-CENTER INTEGRALS",
        "COULOMB 3-CENTER INTEGRALS",
        "FITTING INTEGRALS",
        "OVERLAP DERIVATIVE",
        "KINETIC DERIVATIVE",
        "NUCLEAR DERIVATIVE",
        "HAMILTONIAN DERIVATIVE",
        "COULOMB DERIVATIVE",
        "COULOMB 2-CENTER DERIVATIVE",
        "COULOMB 3-CENTER DERIVATIVE",
        "FITTING DERIVATIVE",
    };

    inline for (zinq.molecular_integrals.integral_table, names) |entry, name| {
        var opt = valid;

        @field(opt.calculate, entry.name), @field(opt.log, entry.name) = .{ false, true };

        try expectFailure(opt, name ++ " PRINT REQUESTED BUT " ++ name ++ " ARE NOT CALCULATED");

        @field(opt.log, entry.name), @field(opt.write, entry.name) = .{ false, "integrals.mat" };

        try expectFailure(opt, name ++ " WRITE REQUESTED BUT " ++ name ++ " ARE NOT CALCULATED");
    }
}

// An auxiliary basis has no reasonable default, because it has to fit to the orbital basis.
test "Missing Auxiliary Basis, Empty Basis Path, and Zero Threads Are Rejected" {
    try expectFailures(valid, .{
        .{ "DENSITY FITTING REQUIRES AN AUXILIARY BASIS", .{ .calculate = .{ .coulomb_2c = true } } },
        .{ "DENSITY FITTING REQUIRES AN AUXILIARY BASIS", .{ .calculate = .{ .coulomb_3c = true } } },
        .{ "DENSITY FITTING REQUIRES AN AUXILIARY BASIS", .{ .calculate = .{ .coulomb_ri = true } } },
        .{ "DENSITY FITTING REQUIRES AN AUXILIARY BA", .{ .calculate = .{ .coulomb_2c_d1 = true } } },
        .{ "DENSITY FITTING REQUIRES AN AUXILIARY BA", .{ .calculate = .{ .coulomb_3c_d1 = true } } },
        .{ "DENSITY FITTING REQUIRES AN AUXILIARY BA", .{ .calculate = .{ .coulomb_ri_d1 = true } } },

        .{ "AUXILIARY BASIS SET 'missing.g94' PROVIDES NO FUNCTIO", .{ .calculate = .{ .coulomb_ri = true }, .aux_basis = "missing.g94" } },

        .{ "BASIS SET G94 PATH IS EMPTY", .{ .basis = "" } },
        .{ "THREAD COUNT MUST BE GREA", .{ .nthreads = 0 } },
    });
}

// The integrals do not depend on the electrons, but a wrong charge or multiplicity shows that another molecule was intended.
test "Invalid Molecules, Basis Sets, Charges, and Multiplicities Are Rejected" {
    const uranium = [_]zinq.molecular_system.Atom{.{ .element = "U", .coordinates = .{ 0, 0, 0 } }};

    try expectFailures(valid, .{
        .{ "MOLECULAR SYSTEM CONTAINS", .{ .system = .{ .atoms = &.{} } } },
        .{ "BUILTIN BASIS SET 'sto-9g' N", .{ .basis = "builtin:sto-9g" } },
        .{ "NUMBER OF ELECTRONS MUST BE GREATER THAN 0", .{ .charge = 2 } },
        .{ "CHARGE AND MULTIPLICITY ARE INCOMPAT", .{ .multiplicity = 2 } },
        .{ "MULTIPLICITY IS INCOMPATIBLE WITH TH", .{ .multiplicity = 5 } },

        .{ "UNKNOWN ELEMENT 'Xx' IN MOLECULAR SYSTEM", .{ .system = .{ .atoms = &.{.{ .element = "Xx", .coordinates = .{ 0, 0, 0 } }} } } },
        .{ "BASIS SET 'builtin:6-311g' PROVIDES NO FUNCTIONS FOR THE '", .{ .system = .{ .atoms = &uranium }, .basis = "builtin:6-311g" } },
    });
}
