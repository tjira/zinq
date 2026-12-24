//! Tests of the analytic nuclear gradient against finite differences of the energy and its behavior under rigid motion.

const std = @import("std");
const zinq = @import("zinq");

const gpa = std.testing.allocator;

/// Largest accepted deviation in Eh/Bohr of a gradient element.
const TOLERANCE = 1e-8;

/// Largest accepted deviation in Eh/Bohr with density fitting, whose energies carry more round-off into the finite differences.
const FITTING_TOLERANCE = 5e-7;

/// Water with unequal bonds in a general orientation in angstrom, on which no gradient component vanishes.
const water = [_]zinq.molecular_system.Atom{
    // zig fmt: off
    .{ .element = "O", .coordinates = .{  0.00, 0.00,  0.10 } },
    .{ .element = "H", .coordinates = .{  0.80, 0.10, -0.40 } },
    .{ .element = "H", .coordinates = .{ -0.30, 0.85,  0.30 } },
    // zig fmt: on
};

/// Tightly converged closed-shell calculation of the analytic gradient of water.
const reference = zinq.hartree_fock.Options{
    .system = .{ .atoms = &water },
    .basis = "builtin:sto-3g",
    .gradient = .{ .analytic = .{} },
    .threshold = 1e-12,
};

test "Analytic RHF and GHF Gradients of Water with an In-Core SCF Match Finite Differences (STO-3G)" {
    try expectNumericGradient(reference, TOLERANCE);
}

test "Analytic RHF and GHF Gradients of Water with Integral-Direct Evaluation Match Finite Differences (STO-3G)" {
    var opt = reference;

    opt.integral_direct = .{};

    try expectNumericGradient(opt, TOLERANCE);
}

test "Analytic RHF and GHF Gradients of Water with Stored Integral Derivatives Match Finite Differences (STO-3G)" {
    var opt = reference;

    opt.response = .{};

    try expectNumericGradient(opt, TOLERANCE);
}

test "Analytic RHF and GHF Gradients of Water with Density Fitting Match Finite Differences (STO-3G)" {
    var opt = reference;

    opt.aux_basis = "builtin:def2-universal-jkfit";

    try expectNumericGradient(opt, FITTING_TOLERANCE);
}

test "Analytic RHF and GHF Gradients of Water with COSX Exchange Match Finite Differences (STO-3G)" {
    var opt = reference;

    opt.cosx = .{ .grid = .{ .radial = 20, .angular = 50 } };

    try expectNumericGradient(opt, TOLERANCE);
}

test "Analytic RHF and GHF Gradients of Water with d Functions Match Finite Differences (cc-pVDZ)" {
    var opt = reference;

    opt.basis, opt.integral_direct = .{ "builtin:cc-pvdz", .{} };

    try expectNumericGradient(opt, TOLERANCE);
}

test "Analytic Gradient of Quintet Water with an Occupied Orbital Above an Empty One Matches Finite Differences (6-31G)" {
    var opt = reference;

    opt.basis, opt.generalized, opt.multiplicity = .{ "builtin:6-31g", .{}, 5 };

    var res = try solve(opt);
    defer res.deinit(gpa);

    try std.testing.expect(std.mem.max(f64, res.e_mo.data[0..10]) > std.mem.min(f64, res.e_mo.data[10..]));

    opt.gradient = .{ .numeric = .{ .threshold = 1e-12 } };

    var numeric = try solve(opt);
    defer numeric.deinit(gpa);

    try expectSameGradient(numeric, res, TOLERANCE);
}

test "Analytic Gradient of the OH Doublet Matches Finite Differences (STO-3G)" {
    const hydroxyl = [_]zinq.molecular_system.Atom{
        // zig fmt: off
        .{ .element = "O", .coordinates = .{ 0.00, 0.00, 0.00 } },
        .{ .element = "H", .coordinates = .{ 0.30, 0.40, 0.90 } },
        // zig fmt: on
    };

    var opt = reference;

    opt.system, opt.generalized, opt.multiplicity = .{ .{ .atoms = &hydroxyl }, .{}, 2 };

    var res = try solve(opt);
    defer res.deinit(gpa);

    opt.gradient = .{ .numeric = .{ .threshold = 1e-12 } };

    var numeric = try solve(opt);
    defer numeric.deinit(gpa);

    try expectSameGradient(numeric, res, TOLERANCE);
}

test "Net Force and Torque on Water Vanish in the Analytic RHF and GHF Gradients (STO-3G)" {
    for ([_]bool{ false, true }) |generalized| {
        var opt = reference;

        opt.generalized = if (generalized) .{} else null;

        var res = try solve(opt);
        defer res.deinit(gpa);

        const g, const x = .{ res.grad[0].data, res.ints.sys.coors };

        for (0..3) |i| {
            const j, const k = .{ (i + 1) % 3, (i + 2) % 3 };

            var force: f64, var torque: f64 = .{ 0, 0 };

            for (0..water.len) |A| {
                force += g[3 * A + i];

                torque += x[3 * A + j] * g[3 * A + k] - x[3 * A + k] * g[3 * A + j];
            }

            try std.testing.expectApproxEqAbs(0, force, TOLERANCE);
            try std.testing.expectApproxEqAbs(0, torque, TOLERANCE);
        }
    }
}

test "Analytic Gradient of Rotated Water Equals the Rotated Gradient of Water (STO-3G)" {
    var rotated = water;

    for (&rotated, water) |*atom, original| atom.coordinates = rotate(original.coordinates);

    var opt = reference;

    opt.system = .{ .atoms = &rotated };

    var res = try solve(reference);
    defer res.deinit(gpa);

    var res_rotated = try solve(opt);
    defer res_rotated.deinit(gpa);

    for (0..water.len) |A| {
        const expected = rotate(res.grad[0].rowSlice(A)[0..3].*);

        for (expected, res_rotated.grad[0].rowSlice(A)) |e, a| try std.testing.expectApproxEqAbs(e, a, TOLERANCE);
    }
}

test "Analytic Gradient of a Single Neon Atom Vanishes (cc-pVDZ)" {
    var opt = reference;

    opt.system, opt.basis = .{ .{ .atoms = &.{.{ .element = "Ne", .coordinates = .{ 0.1, 0.2, 0.3 } }} }, "builtin:cc-pvdz" };

    var res = try solve(opt);
    defer res.deinit(gpa);

    try std.testing.expectApproxEqAbs(0, res.grad[0].maxAbs(), TOLERANCE);
}

test "Analytic Gradient of H2 Pushes a Short Bond Apart and Pulls a Long Bond Together (STO-3G)" {
    for ([_]f64{ 0.5, 1.2 }) |length| {
        const h2 = [_]zinq.molecular_system.Atom{
            // zig fmt: off
            .{ .element = "H", .coordinates = .{ 0, 0,      0 } },
            .{ .element = "H", .coordinates = .{ 0, 0, length } },
            // zig fmt: on
        };

        var opt = reference;

        opt.system = .{ .atoms = &h2 };

        var res = try solve(opt);
        defer res.deinit(gpa);

        try std.testing.expectEqual(length > 0.8, res.grad[0].at(1, 2) > 0);
    }
}

/// Expects the restricted and generalized analytic gradients to match finite differences of the energy.
fn expectNumericGradient(opt: zinq.hartree_fock.Options, tolerance: f64) !void {
    var numeric_opt = opt;

    numeric_opt.gradient = .{ .numeric = .{ .threshold = 1e-12 } };

    var numeric = try solve(numeric_opt);
    defer numeric.deinit(gpa);

    for ([_]bool{ false, true }) |generalized| {
        var analytic_opt = opt;

        analytic_opt.generalized = if (generalized) .{} else null;

        var analytic = try solve(analytic_opt);
        defer analytic.deinit(gpa);

        try expectSameGradient(numeric, analytic, tolerance);
    }
}

/// Expects the gradients of two calculations to agree element-wise.
fn expectSameGradient(expected: zinq.hartree_fock.Result(f64), actual: zinq.hartree_fock.Result(f64), tolerance: f64) !void {
    for (expected.grad[0].data, actual.grad[0].data) |e, a| try std.testing.expectApproxEqAbs(e, a, tolerance);
}

/// Rotates a vector by fixed angles about the z axis and then about the x axis.
fn rotate(r: [3]f64) [3]f64 {
    const x, const y = .{ @cos(0.4) * r[0] - @sin(0.4) * r[1], @sin(0.4) * r[0] + @cos(0.4) * r[1] };

    return .{ x, @cos(1.1) * y - @sin(1.1) * r[2], @sin(1.1) * y + @cos(1.1) * r[2] };
}

/// Runs the Hartree-Fock calculation of the input.
fn solve(opt: zinq.hartree_fock.Options) !zinq.hartree_fock.Result(f64) {
    return try zinq.electronic_structure.run(f64, std.testing.io, opt, false, gpa);
}
