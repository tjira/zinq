//! Tests that inconsistent integral inputs are rejected with the message naming their cause and that written files are complete.

const std = @import("std");
const zinq = @import("zinq");

const Calculate = zinq.molecular_integrals.Calculate;
const Options = zinq.molecular_integrals.Options;

const gpa = std.testing.allocator;

const expectClose = @import("../support.zig").expectClose;
const expectFailure = @import("../support.zig").expectFailure;
const run = @import("../support.zig").solve;
const tmpPath = @import("../support.zig").tmpPath;

/// Largest accepted deviation of integrals read from a file, which holds 14 decimals.
const TOLERANCE = 1e-14;

/// Hydrogen molecule close to its equilibrium geometry in angstrom.
const h2 = [_]zinq.molecular_system.Atom{
    // zig fmt: off
    .{ .element = "H", .coordinates = .{ 0.00, 0.00, 0.00 } },
    .{ .element = "H", .coordinates = .{ 0.00, 0.00, 0.74 } },
    // zig fmt: on
};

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

// Runs a calculation of the default integrals and one of all integrals and derivatives, and checks which of them are returned. The default ones are the one-electron matrices and the repulsion integrals, and everything else must be null, while the second calculation must return every item.
test "Only the Requested Integrals Are Returned" {
    for ([_]Calculate{ .{}, everything }) |calculate| {
        var opt = valid;

        opt.calculate, opt.aux_basis = .{ calculate, "builtin:cc-pvdz-rifit" };

        var res = try run(opt);
        defer res.deinit(gpa);

        inline for (zinq.molecular_integrals.integral_table) |entry| {
            try std.testing.expectEqual(@field(calculate, entry.name), @field(res, entry.field) != null);
        }
    }
}

// Writes every integral and derivative to its own file and reads all of them back. Each file must have the dimensions and the numbers of the returned tensor, so an exchanged name in the table of integrals would be noticed.
test "Every Written File Holds the Returned Integrals" {
    var tmp = std.testing.tmpDir(.{});
    defer tmp.cleanup();

    var arena = std.heap.ArenaAllocator.init(gpa);
    defer arena.deinit();

    var opt = valid;

    opt.calculate, opt.aux_basis = .{ everything, "builtin:cc-pvdz-rifit" };

    inline for (zinq.molecular_integrals.integral_table) |entry| {
        @field(opt.write, entry.name) = try tmpPath(tmp, entry.file, arena.allocator());
    }

    var res = try run(opt);
    defer res.deinit(gpa);

    inline for (zinq.molecular_integrals.integral_table) |entry| {
        const expected = @field(res, entry.field).?;

        const path = @field(opt.write, entry.name).?;

        const written = try zinq.read_write.readTensor(f64, expected.shape.len, std.testing.io, path, arena.allocator());

        try std.testing.expectEqual(expected.shape, written.shape);

        try expectClose(expected.data, written.data, TOLERANCE);
    }
}

// Rejects every integral and derivative that should be printed or written although it is not calculated. The message must name the missing integral, and all sixteen kinds are tested, because each has its own option in three places of the input.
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

// Rejects all integrals over auxiliary functions when no auxiliary basis is given or its file does not exist, zero threads, and an empty name of the basis. An auxiliary basis has no reasonable default, because it has to fit to the orbital basis.
test "Missing Auxiliary Basis, Empty Basis Path, and Zero Threads Are Rejected" {
    inline for (.{ "coulomb_2c", "coulomb_3c", "coulomb_ri", "coulomb_2c_d1", "coulomb_3c_d1", "coulomb_ri_d1" }) |name| {
        var opt = valid;

        @field(opt.calculate, name) = true;

        try expectFailure(opt, "DENSITY FITTING REQUIRES AN AUXILIARY BASIS");
    }

    var opt = valid;

    opt.calculate.coulomb_ri, opt.aux_basis = .{ true, "missing.g94" };

    try expectFailure(opt, "AUXILIARY BASIS SET 'missing.g94' PROVIDES NO FUNCTIONS OR COULD NOT BE READ");

    opt = valid;

    opt.basis = "";

    try expectFailure(opt, "BASIS SET G94 PATH IS EMPTY");

    opt = valid;

    opt.nthreads = 0;

    try expectFailure(opt, "THREAD COUNT MUST BE GREATER THAN 0");
}

// Rejects molecules and basis sets that do not define a system of electrons: no atoms, an unknown element or basis set, a basis set without functions for an element, no electrons, and a multiplicity that is impossible for the number of electrons. The integrals do not depend on the electrons, but a wrong charge or multiplicity shows that another molecule was intended.
test "Invalid Molecules, Basis Sets, Charges, and Multiplicities Are Rejected" {
    var opt = valid;

    opt.system.atoms = &.{};

    try expectFailure(opt, "MOLECULAR SYSTEM CONTAINS NO ATOMS");

    opt.system.atoms = &.{.{ .element = "Xx", .coordinates = .{ 0, 0, 0 } }};

    try expectFailure(opt, "UNKNOWN ELEMENT 'Xx' IN MOLECULAR SYSTEM");

    opt = valid;

    opt.basis = "builtin:sto-9g";

    try expectFailure(opt, "BUILTIN BASIS SET 'sto-9g' NOT FOUND");

    opt.basis, opt.system.atoms = .{ "builtin:6-311g", &.{.{ .element = "U", .coordinates = .{ 0, 0, 0 } }} };

    try expectFailure(opt, "BASIS SET 'builtin:6-311g' PROVIDES NO FUNCTIONS FOR THE 'inline' SYSTEM");

    opt = valid;

    opt.charge = 2;

    try expectFailure(opt, "NUMBER OF ELECTRONS MUST BE GREATER THAN 0");

    opt.charge, opt.multiplicity = .{ 0, 2 };

    try expectFailure(opt, "CHARGE AND MULTIPLICITY ARE INCOMPATIBLE WITH THE NUMBER OF ELECTRONS");

    opt.multiplicity = 5;

    try expectFailure(opt, "MULTIPLICITY IS INCOMPATIBLE WITH THE NUMBER OF ELECTRONS");
}
