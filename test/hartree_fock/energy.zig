//! Tests of the Hartree-Fock energy: reference values, equivalent algorithms, and invariance to the description of the molecule.

const std = @import("std");
const zinq = @import("zinq");

const gpa = std.testing.allocator;

/// Largest accepted deviation in Eh of energies that are equal in exact arithmetic.
const TOLERANCE = 1e-8;

/// Largest accepted error in Eh of the density-fitted and COSX energies.
const FITTING_TOLERANCE = 5e-5;

/// Water at the HF/STO-3G minimum in angstrom.
const water = [_]zinq.molecular_system.Atom{
    // zig fmt: off
    .{ .element = "O", .coordinates = .{ -0.04258450997111, -0.01476388998998, -0.01697828998848 } },
    .{ .element = "H", .coordinates = .{  0.65343267955670, -0.51640034964967,  0.47581993967720 } },
    .{ .element = "H", .coordinates = .{  0.38535181973857,  0.87626423940553, -0.06024164995913 } },
    // zig fmt: on
};

/// Tightly converged closed-shell calculation of water from which the tested inputs are derived.
const reference = zinq.hartree_fock.Options{ .system = .{ .atoms = &water }, .basis = "builtin:sto-3g", .threshold = 1e-12 };

test "Restricted Energy of Water in STO-3G and cc-pVDZ Matches Stored Zinq Values" {
    try std.testing.expectApproxEqAbs(-74.96590121729719, try energyOf(reference), TOLERANCE);

    var opt = reference;

    opt.basis = "builtin:cc-pvdz";

    try std.testing.expectApproxEqAbs(-76.02312293998779, try energyOf(opt), TOLERANCE);
}

test "Generalized Energy of Closed-Shell Water Equals the Restricted Energy (STO-3G)" {
    var opt = reference;

    opt.generalized = .{};

    try expectSameEnergy(reference, opt, TOLERANCE);
}

test "Integral-Direct Energy of Water Equals the In-Core Energy for RHF and GHF (6-31G)" {
    for ([_]bool{ false, true }) |generalized| {
        var in_core = reference;

        in_core.basis, in_core.generalized = .{ "builtin:6-31g", if (generalized) .{} else null };

        var direct = in_core;

        direct.integral_direct = .{};

        try expectSameEnergy(in_core, direct, TOLERANCE);
    }
}

test "Density-Fitted Energy of Water Is Close to the Exact Energy for RHF and GHF (cc-pVDZ)" {
    for ([_]bool{ false, true }) |generalized| {
        var exact = reference;

        exact.basis, exact.generalized = .{ "builtin:cc-pvdz", if (generalized) .{} else null };

        var fitted = exact;

        fitted.aux_basis = "builtin:def2-universal-jkfit";

        try expectSameEnergy(exact, fitted, FITTING_TOLERANCE);
    }
}

test "Four-Center Integrals Are Stored Only In-Core and the Fitted Ones Only with Density Fitting (STO-3G)" {
    var direct, var fitted = .{ reference, reference };

    direct.integral_direct, fitted.aux_basis = .{ .{}, "builtin:def2-universal-jkfit" };

    const expected = [_][2]bool{ .{ true, false }, .{ false, false }, .{ false, true } };

    for ([_]zinq.hartree_fock.Options{ reference, direct, fitted }, expected) |opt, stored| {
        var res = try zinq.electronic_structure.run(f64, std.testing.io, opt, false, gpa);
        defer res.deinit(gpa);

        try std.testing.expectEqual(stored, [2]bool{ res.ints.g != null, res.ints.B != null });
    }
}

test "COSX Energy Error of Water Is Small and Decreases with a Finer Grid (STO-3G)" {
    const exact = try energyOf(reference);

    var opt = reference;

    opt.cosx = .{ .grid = .{ .radial = 15, .angular = 50 } };

    const coarse = @abs(try energyOf(opt) - exact);

    opt.cosx = .{ .grid = .{ .radial = 50, .angular = 110 } };

    const fine = @abs(try energyOf(opt) - exact);

    try std.testing.expect(fine < coarse);

    try std.testing.expect(fine < FITTING_TOLERANCE);
}

test "Core and SAD Initial Guesses Converge to the Same Energy of Water for RHF and GHF (STO-3G)" {
    for ([_]bool{ false, true }) |generalized| {
        var sad = reference;

        sad.generalized = if (generalized) .{} else null;

        var core = sad;

        core.guess = .core;

        try expectSameEnergy(sad, core, TOLERANCE);
    }
}

test "SCF Without DIIS and with a Short DIIS History Converges to the Default Energy of Water (STO-3G)" {
    for ([_]?u32{ null, 0, 3 }) |diis| {
        var opt = reference;

        opt.diis, opt.iterations = .{ diis, 500 };

        try expectSameEnergy(reference, opt, TOLERANCE);
    }
}

test "Core Guess Is Exact for the Hydrogen Atom and Converges in 2 Iterations While SAD Does Not (cc-pVDZ)" {
    var buffer: [256]u8 = undefined;

    var writer = std.Io.Writer.fixed(&buffer);

    zinq.read_write.log_capture = &writer;
    defer zinq.read_write.log_capture = null;

    var opt = reference;

    opt.system = .{ .atoms = &.{.{ .element = "H", .coordinates = .{ 0, 0, 0 } }} };

    opt.basis, opt.generalized, opt.multiplicity = .{ "builtin:cc-pvdz", .{}, 2 };

    opt.guess, opt.iterations = .{ .core, 2 };

    _ = try energyOf(opt);

    opt.guess = .sad;

    try std.testing.expectError(error.ScfDidNotConverge, energyOf(opt));
}

test "SAD Guess of Water Is Better Than the Core Guess and Converges Loosely in Fewer Iterations (6-31G)" {
    var buffer: [256]u8 = undefined;

    var writer = std.Io.Writer.fixed(&buffer);

    zinq.read_write.log_capture = &writer;
    defer zinq.read_write.log_capture = null;

    var opt = reference;

    opt.basis, opt.threshold, opt.iterations = .{ "builtin:6-31g", 1e-4, 7 };

    _ = try energyOf(opt);

    opt.guess = .core;

    try std.testing.expectError(error.ScfDidNotConverge, energyOf(opt));
}

test "SCF of Water Converges Within 18 Iterations with DIIS but Not Without It (STO-3G)" {
    var buffer: [256]u8 = undefined;

    var writer = std.Io.Writer.fixed(&buffer);

    zinq.read_write.log_capture = &writer;
    defer zinq.read_write.log_capture = null;

    var opt = reference;

    opt.iterations = 18;

    _ = try energyOf(opt);

    opt.diis = null;

    try std.testing.expectError(error.ScfDidNotConverge, energyOf(opt));
}

test "Integral-Direct Energy of Water Is the Same with One and Three Threads (STO-3G)" {
    for ([_]u32{ 1, 3 }) |nthreads| {
        var opt = reference;

        opt.nthreads, opt.integral_direct = .{ nthreads, .{} };

        try expectSameEnergy(reference, opt, TOLERANCE);
    }
}

test "Energy of Water Does Not Change When the Molecule Is Rotated and Translated (cc-pVDZ)" {
    var moved = water;

    for (&moved, water) |*atom, original| {
        const x, const y, const z = original.coordinates;

        const u, const v = .{ @cos(0.7) * x - @sin(0.7) * y, @sin(0.7) * x + @cos(0.7) * y };

        atom.coordinates = .{ u + 1.5, @cos(1.1) * v - @sin(1.1) * z - 2.5, @sin(1.1) * v + @cos(1.1) * z + 0.5 };
    }

    var opt = reference;

    opt.system, opt.basis = .{ .{ .atoms = &moved }, "builtin:cc-pvdz" };

    var original = reference;

    original.basis = opt.basis;

    try expectSameEnergy(original, opt, TOLERANCE);
}

test "Energy of Water Does Not Change When Its Atoms Are Reordered (STO-3G)" {
    var opt = reference;

    opt.system = .{ .atoms = &.{ water[2], water[0], water[1] } };

    try expectSameEnergy(reference, opt, TOLERANCE);
}

test "Energy of Two Helium Atoms 50 Angstrom Apart Equals Twice the Energy of One Atom (STO-3G)" {
    const near = [_]zinq.molecular_system.Atom{
        // zig fmt: off
        .{ .element = "He", .coordinates = .{ 0.00, 0.00,  0.00 } },
        .{ .element = "He", .coordinates = .{ 0.00, 0.00, 50.00 } },
        // zig fmt: on
    };

    var single, var pair = .{ reference, reference };

    single.system, pair.system = .{ .{ .atoms = near[0..1] }, .{ .atoms = &near } };

    try std.testing.expectApproxEqAbs(2 * try energyOf(single), try energyOf(pair), TOLERANCE);
}

test "SCF Stopped After 2 Iterations Returns the Convergence Error with Its Message" {
    var buffer: [256]u8 = undefined;

    var writer = std.Io.Writer.fixed(&buffer);

    zinq.read_write.log_capture = &writer;
    defer zinq.read_write.log_capture = null;

    var opt = reference;

    opt.iterations = 2;

    try std.testing.expectError(error.ScfDidNotConverge, energyOf(opt));

    try std.testing.expectEqualStrings("SELF CONSISTENT FIELD DID NOT CONVERGE WITHIN 2 ITERATIONS", writer.buffered());
}

/// Returns the total Hartree-Fock energy of the input in Eh.
fn energyOf(opt: zinq.hartree_fock.Options) !f64 {
    var res = try zinq.electronic_structure.run(f64, std.testing.io, opt, false, gpa);
    defer res.deinit(gpa);

    return res.energy[0];
}

/// Expects two inputs to give the same total energy within the tolerance in Eh.
fn expectSameEnergy(expected: zinq.hartree_fock.Options, actual: zinq.hartree_fock.Options, tolerance: f64) !void {
    try std.testing.expectApproxEqAbs(try energyOf(expected), try energyOf(actual), tolerance);
}
