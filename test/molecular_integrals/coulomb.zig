//! Tests of the electron repulsion integrals: the limit of point charges, permutation symmetry, spin blocks, and density fitting.

const std = @import("std");
const zinq = @import("zinq");

const Options = zinq.molecular_integrals.Options;
const Result = zinq.molecular_integrals.Result(f64);

const gpa = std.testing.allocator;

/// Largest accepted deviation in Eh of integrals that are equal in exact arithmetic.
const TOLERANCE = 1e-15;

/// Largest accepted deviation in Eh of the repulsion of a compact density from the attraction to a point charge.
const POINT_TOLERANCE = 7e-9;

/// Largest accepted error in Eh of an integral with density fitting in the largest auxiliary basis.
const FITTING_TOLERANCE = 3e-5;

/// Largest accepted deviation in atomic units of the squares of three-center integrals restored with the metric.
const METRIC_TOLERANCE = 1e-10;

/// Water in a general orientation in angstrom.
const water = [_]zinq.molecular_system.Atom{
    // zig fmt: off
    .{ .element = "O", .coordinates = .{ 0.00,  0.00, 0.00 } },
    .{ .element = "H", .coordinates = .{ 0.80,  0.10, 0.50 } },
    .{ .element = "H", .coordinates = .{ 0.30, -0.85, 0.20 } },
    // zig fmt: on
};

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

// Compares repulsion integrals with nuclear integrals in a basis where every atom has an s function so compact that its density is practically a point charge. The repulsion between this charge and the product of two other functions must be the attraction of the product to a nucleus with the charge one and the opposite sign, so the sum over all atoms with their charges gives the nuclear integral. This tests the repulsion of s, p, and d functions against another operator without any reference value.
test "Repulsion by Point-Like Densities at the Nuclei Equals the Nuclear Attraction for Functions up to d" {
    var tmp = std.testing.tmpDir(.{});
    defer tmp.cleanup();

    try tmp.dir.writeFile(std.testing.io, .{ .sub_path = "compact.g94", .data = compact });

    const path = try std.fmt.allocPrint(gpa, ".zig-cache/tmp/{s}/compact.g94", .{tmp.sub_path});
    defer gpa.free(path);

    var res = try run(.{ .system = .{ .atoms = &water }, .basis = path });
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

// Compares the integrals <pq|rs> of real functions with their seven permutations. The first and the third index belong to one electron and the second and the fourth to the other one. The functions of one electron and the electrons themselves can be exchanged without a change, so eight integrals are equal. The repulsion of a density with itself must be positive.
test "Repulsion Integrals Have the Eightfold Permutation Symmetry (STO-3G)" {
    var res = try run(reference);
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

// Calculates the integrals for spin orbitals and with several threads. The repulsion does not act on the spin, so an integral <pq|rs> must be the spatial one if p and r have the same spin and q and s have the same spin, and must vanish otherwise.
test "Spin-Orbital Repulsion Integrals Vanish Unless Both Electrons Keep Their Spin (STO-3G)" {
    var spatial = try run(reference);
    defer spatial.deinit(gpa);

    var opt = reference;

    opt.generalized, opt.nthreads = .{ true, 4 };

    var spin = try run(opt);
    defer spin.deinit(gpa);

    const n = spatial.sys.nbf;

    for (0..2 * n) |p| for (0..2 * n) |q| for (0..2 * n) |r| for (0..2 * n) |s| {
        const allowed = p / n == r / n and q / n == s / n;

        const expected = if (allowed) spatial.g.?.at(.{ p % n, q % n, r % n, s % n }) else 0;

        try std.testing.expectApproxEqAbs(expected, spin.g.?.at(.{ p, q, r, s }), TOLERANCE);
    };
}

// Compares the repulsion integral of helium with one s function of the exponent a = 0.8 with the closed formula sqrt(4a/pi) and with its value from density fitting. The product of the function with itself is a Gaussian with the exponent 2a. The auxiliary basis contains exactly this function, so the fit is not an approximation here, and the fitted integral must be exact.
test "Fitting Is Exact When the Auxiliary Basis Contains the Product of the Orbitals" {
    var tmp = std.testing.tmpDir(.{});
    defer tmp.cleanup();

    var paths: [2][]const u8 = undefined;

    for (&paths, [_][]const u8{ "0.8", "1.6" }) |*path, exponent| {
        var buffer: [64]u8 = undefined;

        const text = try std.fmt.bufPrint(&buffer, "****\nHe 0\nS 1 1.00\n  {s} 1.0\n****\n", .{exponent});

        try tmp.dir.writeFile(std.testing.io, .{ .sub_path = exponent, .data = text });

        path.* = try std.fmt.allocPrint(gpa, ".zig-cache/tmp/{s}/{s}", .{ tmp.sub_path, exponent });
    }

    defer for (paths) |path| gpa.free(path);

    var res = try run(.{
        .system = .{ .atoms = &.{.{ .element = "He", .coordinates = .{ 0, 0, 0 } }} },
        .basis = paths[0],
        .aux_basis = paths[1],
        .calculate = .{ .coulomb_ri = true },
    });

    defer res.deinit(gpa);

    const expected = @sqrt(3.2 / std.math.pi);

    try std.testing.expectApproxEqAbs(expected, res.g.?.at(.{ 0, 0, 0, 0 }), TOLERANCE);

    try std.testing.expectApproxEqAbs(expected, res.B.?.at(.{ 0, 0, 0 }) * res.B.?.at(.{ 0, 0, 0 }), TOLERANCE);
}

// Builds the repulsion integrals of water from the fitted ones, (pq|rs) as the sum of the products B(pq,P) B(rs,P) over the auxiliary functions P. The fit leaves out a part of every density, so the fitted repulsion of a density with itself must never exceed the exact one, whatever the auxiliary basis is. The largest auxiliary basis describes the products of the orbitals almost completely, so all its fitted integrals must be close to the exact ones.
test "Fitted Self-Repulsion Never Exceeds the Exact One and Large Auxiliary Bases Reproduce All Integrals (cc-pVDZ)" {
    for ([_][]const u8{ "builtin:cc-pvdz-rifit", "builtin:cc-pv5z-rifit" }) |aux_basis| {
        const calculate = zinq.molecular_integrals.Calculate{ .coulomb_ri = true };

        var res = try run(.{ .system = reference.system, .basis = "builtin:cc-pvdz", .aux_basis = aux_basis, .calculate = calculate });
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

// Multiplies the fitted integrals B = I J^-1/2 of every product of two orbitals with the metric J from both sides. The two factors J^-1/2 cancel the metric, so the result must be the sum of the squares of the three-center integrals I. This tests the inverse square root of the metric without any error of the fit.
test "Fitted Integrals Multiplied with the Metric Give Back the Three-Center Integrals (STO-3G)" {
    var res = try run(.{
        .system = reference.system,
        .basis = reference.basis,
        .aux_basis = "builtin:def2-universal-jkfit",
        .calculate = .{ .coulomb_2c = true, .coulomb_3c = true, .coulomb_ri = true },
    });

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

/// Calculates the integrals of the input.
fn run(opt: Options) !Result {
    return try zinq.molecular_integrals.run(f64, std.testing.io, opt, false, gpa);
}
