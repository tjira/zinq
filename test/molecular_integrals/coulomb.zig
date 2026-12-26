//! Tests of the electron repulsion integrals: the limit of point charges, permutation symmetry, spin blocks, and density fitting.

const std = @import("std");
const zinq = @import("zinq");

const Options = zinq.molecular_integrals.Options;

const gpa = std.testing.allocator;

const Files = @import("../support.zig").Files;
const changed = @import("../support.zig").changed;
const solve = @import("../support.zig").solve;
const water = @import("../molecules.zig").centered_water;

/// Largest accepted deviation in Eh of integrals that are equal in exact arithmetic.
const TOLERANCE = 1e-14;

/// Largest accepted deviation in Eh of the repulsion of a compact density from the attraction to a point charge.
const POINT_TOLERANCE = 7e-9;

/// Largest accepted error in Eh of an integral with density fitting in the largest auxiliary basis.
const FITTING_TOLERANCE = 3e-5;

/// Largest accepted deviation in atomic units of the squares of three-center integrals restored with the metric.
const METRIC_TOLERANCE = 1e-10;

/// Repulsion integrals of water in a minimal basis.
const reference = Options{ .system = .{ .atoms = &water }, .basis = "builtin:sto-3g" };

/// Basis with an extremely compact s function followed by diffuse s, p, and d functions on oxygen or an s function on hydrogen.
const compact =
    \\****
    \\O 0
    \\S 1 1.00
    \\  1.0E+09 1.0
    \\S 1 1.00
    \\  0.9 1.0
    \\P 1 1.00
    \\  0.7 1.0
    \\D 1 1.00
    \\  0.8 1.0
    \\****
    \\H 0
    \\S 1 1.00
    \\  1.0E+09 1.0
    \\S 1 1.00
    \\  0.4 1.0
    \\****
    \\
;

// An extremely compact s function is practically a point charge, so its repulsion is the attraction to a nucleus with the opposite sign.
test "Repulsion by Point-Like Densities at the Nuclei Equals the Nuclear Attraction for Functions up to d" {
    var files = Files.init();
    defer files.deinit();

    var res = try solve(changed(reference, .{ .basis = try files.create("compact.g94", compact) }));
    defer res.deinit(gpa);

    const points = [_]usize{ 0, 10, 12 };

    try std.testing.expectEqual(14, res.sys.nbf);

    for (0..14) |i| for (0..14) |j| {
        if (std.mem.indexOfScalar(usize, &points, i) != null or std.mem.indexOfScalar(usize, &points, j) != null) continue;

        var attraction: f64 = 0;

        for (points, [_]f64{ 8, 1, 1 }) |c, charge| attraction -= charge * res.g.?.at(.{ i, c, j, c });

        try std.testing.expectApproxEqAbs(res.V.?.at(i, j), attraction, POINT_TOLERANCE);
    };
}

// In <pq|rs> the first and the third index belong to one electron and the other two to the second one.
test "Repulsion Integrals Have the Eightfold Permutation Symmetry (STO-3G)" {
    var res = try solve(reference);
    defer res.deinit(gpa);

    const g, const n = .{ res.g.?, res.sys.nbf };

    for (0..n) |p| for (0..n) |q| for (0..n) |r| for (0..n) |s| {
        const permutations = [_][4]usize{
            .{ r, q, p, s }, .{ p, s, r, q }, .{ r, s, p, q },
            .{ q, p, s, r }, .{ s, p, q, r }, .{ q, r, s, p },

            .{ s, r, q, p },
        };

        for (permutations) |index| try std.testing.expectApproxEqAbs(g.at(.{ p, q, r, s }), g.at(index), TOLERANCE);

        if (p == q and r == s) try std.testing.expect(g.at(.{ p, q, r, s }) > 0);
    };
}

// The repulsion does not act on the spin.
test "Spin-Orbital Repulsion Integrals Vanish Unless Both Electrons Keep Their Spin (STO-3G)" {
    var spatial = try solve(reference);
    defer spatial.deinit(gpa);

    var spin = try solve(changed(reference, .{ .generalized = true, .nthreads = 4 }));
    defer spin.deinit(gpa);

    const n = spatial.sys.nbf;

    for (0..2 * n) |p| for (0..2 * n) |q| for (0..2 * n) |r| for (0..2 * n) |s| {
        const allowed = p / n == r / n and q / n == s / n;

        const expected = if (allowed) spatial.g.?.at(.{ p % n, q % n, r % n, s % n }) else 0;

        try std.testing.expectApproxEqAbs(expected, spin.g.?.at(.{ p, q, r, s }), TOLERANCE);
    };
}

// The product of two s functions with the exponent a is a Gaussian with the exponent 2a, and its self-repulsion is sqrt(4a/pi).
test "Fitting Is Exact When the Auxiliary Basis Contains the Product of the Orbitals" {
    var files = Files.init();
    defer files.deinit();

    const opt = Options{
        .system = .{ .atoms = &.{.{ .element = "He", .coordinates = .{ 0, 0, 0 } }} },
        .basis = try files.create("orbital.g94", "****\nHe 0\nS 1 1.00\n  0.8 1.0\n****\n"),
        .aux_basis = try files.create("auxiliary.g94", "****\nHe 0\nS 1 1.00\n  1.6 1.0\n****\n"),
        .calculate = .{ .coulomb_ri = true },
    };

    var res = try solve(opt);
    defer res.deinit(gpa);

    const expected = @sqrt(3.2 / std.math.pi);

    try std.testing.expectApproxEqAbs(expected, res.g.?.at(.{ 0, 0, 0, 0 }), TOLERANCE);

    try std.testing.expectApproxEqAbs(expected, res.B.?.at(.{ 0, 0, 0 }) * res.B.?.at(.{ 0, 0, 0 }), TOLERANCE);
}

// The fit leaves out a part of every density.
test "Fitted Self-Repulsion Never Exceeds the Exact One and Large Auxiliary Bases Reproduce All Integrals (cc-pVDZ)" {
    for ([_][]const u8{ "builtin:cc-pvdz-rifit", "builtin:cc-pv5z-rifit" }) |aux_basis| {
        const change = .{
            .basis = "builtin:cc-pvdz",
            .aux_basis = aux_basis,
            .calculate = .{ .coulomb_ri = true },
        };

        var res = try solve(changed(reference, change));
        defer res.deinit(gpa);

        const B, const n = .{ res.B.?, res.sys.nbf };

        for (0..n) |p| for (0..p + 1) |q| for (0..p + 1) |r| for (0..r + 1) |s| {
            const exact, var fitted: f64 = .{ res.g.?.at(.{ p, r, q, s }), 0 };

            for (B.slice(p).slice(q).data, B.slice(r).slice(s).data) |a, b| fitted += a * b;

            if (p == r and q == s) try std.testing.expect(fitted < exact + TOLERANCE);

            if (std.mem.endsWith(u8, aux_basis, "5z-rifit")) try std.testing.expectApproxEqAbs(exact, fitted, FITTING_TOLERANCE);
        };
    }
}

// The two factors J^-1/2 in the fitted integrals cancel the metric J, so this tests them without the error of the fit.
test "Fitted Integrals Multiplied with the Metric Give Back the Three-Center Integrals (STO-3G)" {
    const calculate = zinq.molecular_integrals.Calculate{ .coulomb_2c = true, .coulomb_3c = true, .coulomb_ri = true };

    var res = try solve(changed(reference, .{ .aux_basis = "builtin:def2-universal-jkfit", .calculate = calculate }));
    defer res.deinit(gpa);

    for (0..res.sys.nbf) |p| for (0..res.sys.nbf) |q| {
        const fitted, const exact = .{ res.B.?.slice(p).slice(q).data, res.I.?.slice(p).slice(q).data };

        var product: f64, var squares: f64 = .{ 0, 0 };

        for (exact, fitted, 0..) |x, b, P| {
            squares += x * x;

            for (fitted, res.J.?.rowSlice(P)) |c, metric| product += b * metric * c;
        }

        try std.testing.expectApproxEqAbs(squares, product, METRIC_TOLERANCE);
    };
}
