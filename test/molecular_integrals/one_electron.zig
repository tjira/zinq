//! Tests of the overlap, kinetic, and nuclear integrals: closed formulas, relations between the operators, and invariance to motion.

const std = @import("std");
const zinq = @import("zinq");

const Matrix = zinq.tensor.Matrix(f64);
const Options = zinq.molecular_integrals.Options;
const Result = zinq.molecular_integrals.Result(f64);

const gpa = std.testing.allocator;

/// Largest accepted deviation in atomic units of integrals that are equal in exact arithmetic.
const TOLERANCE = 2e-15;

/// Largest accepted deviation in atomic units of the eigenvalues of integral matrices, which reach tens of atomic units.
const EIGENVALUE_TOLERANCE = 9e-14;

/// Largest accepted deviation of kinetic integrals from second derivatives of the overlap, given by the finite differences.
const DIFFERENCE_TOLERANCE = 6e-9;

/// Exponents of the hydrogen 1s function in the STO-3G basis in inverse square Bohr.
const exponents = [_]f64{ 3.42525091400000, 0.62391372980000, 0.16885540400000 };

/// Coefficients of the hydrogen 1s function in the STO-3G basis for normalized Gaussians.
const coefficients = [_]f64{ 0.15432896730000, 0.53532814230000, 0.44463454220000 };

/// Three hydrogen atoms in a general triangle in angstrom.
const h3 = [_]zinq.molecular_system.Atom{
    // zig fmt: off
    .{ .element = "H", .coordinates = .{ 0.00, 0.10,  0.00 } },
    .{ .element = "H", .coordinates = .{ 0.70, 0.00,  0.30 } },
    .{ .element = "H", .coordinates = .{ 0.20, 0.90, -0.50 } },
    // zig fmt: on
};

/// Water in a general orientation in angstrom.
const water = [_]zinq.molecular_system.Atom{
    // zig fmt: off
    .{ .element = "O", .coordinates = .{ 0.00,  0.00, 0.00 } },
    .{ .element = "H", .coordinates = .{ 0.80,  0.10, 0.50 } },
    .{ .element = "H", .coordinates = .{ 0.30, -0.85, 0.20 } },
    // zig fmt: on
};

/// One-electron integrals of water in a basis with d functions.
const reference = Options{ .system = .{ .atoms = &water }, .basis = "builtin:cc-pvdz", .calculate = .{ .coulomb = false } };

// Compares the integrals of three hydrogen atoms with the closed formulas for contracted s functions, which are evaluated here from the exponents and coefficients of the basis set. The product of two Gaussians is a Gaussian at a point between them, so the overlap and kinetic integrals are elementary, and the attraction to a nucleus needs only the Boys function. The atoms form a general triangle, so every integral with two and three different centers is tested.
test "Integrals of Three Hydrogen Atoms Match the Closed Formulas for s Functions (STO-3G)" {
    var res = try run(.{ .system = .{ .atoms = &h3 }, .basis = "builtin:sto-3g", .calculate = .{ .coulomb = false }, .charge = 1 });
    defer res.deinit(gpa);

    for (0..3) |i| for (0..3) |j| {
        const expected = contractedIntegrals(i, j);

        for (expected, [_]Matrix{ res.S.?, res.K.?, res.V.?, res.H.? }) |value, A| {
            try std.testing.expectApproxEqAbs(value, A.at(i, j), TOLERANCE);
        }
    };
}

// Compares the kinetic integrals between functions on two atoms with -1/2 times the second derivative of their overlap with respect to the position of one atom, which are equal because a function changes with the position of its atom oppositely to the position of the electron. The second derivatives are finite differences of the analytic first derivatives. This connects both operators for s, p, and d functions without any formula for the integrals.
test "Kinetic Integrals Equal the Second Derivative of the Overlap for Functions up to d (cc-pVDZ)" {
    const step = 1e-4;

    var res = try run(reference);
    defer res.deinit(gpa);

    var laplacian = try Matrix.initZero(res.sys.nbf, res.sys.nbf, gpa);
    defer laplacian.deinit(gpa);

    for (0..3) |c| for ([_]f64{ -1, 1 }) |sign| {
        var atoms = water;

        atoms[0].coordinates[c] += sign * step / zinq.constants.A2BOHR;

        const calculate = zinq.molecular_integrals.Calculate{ .overlap_d1 = true, .coulomb = false };

        var moved = try run(.{ .system = .{ .atoms = &atoms }, .basis = reference.basis, .calculate = calculate });
        defer moved.deinit(gpa);

        for (laplacian.data, moved.dS.?.slice(c).data) |*x, derivative| x.* += sign * derivative / (2 * step);
    };

    for (0..res.sys.nbf) |i| for (0..res.sys.nbf) |j| if (res.sys.bf2at[i] == 0 and res.sys.bf2at[j] != 0) {
        try std.testing.expectApproxEqAbs(-0.5 * laplacian.at(i, j), res.K.?.at(i, j), DIFFERENCE_TOLERANCE);
    };
}

// Checks the properties of all one-electron matrices in a basis with d functions. Every function is normalized, the matrices are symmetric, the overlap and the kinetic energy are positive for every function, the attraction to the nuclei is negative, and the core Hamiltonian is the sum of the kinetic and nuclear integrals.
test "One-Electron Matrices Are Symmetric with a Normalized Diagonal and Add up to the Core Hamiltonian (cc-pVDZ)" {
    var res = try run(reference);
    defer res.deinit(gpa);

    try std.testing.expectEqual(24, res.sys.nbf);

    const S, const K, const V, const H = .{ res.S.?, res.K.?, res.V.?, res.H.? };

    for (0..24) |i| {
        try std.testing.expectApproxEqAbs(1, S.at(i, i), TOLERANCE);

        try std.testing.expect(K.at(i, i) > 0 and V.at(i, i) < 0);

        for (0..24) |j| {
            for ([_]Matrix{ S, K, V, H }) |A| try std.testing.expectApproxEqAbs(A.at(j, i), A.at(i, j), TOLERANCE);

            try std.testing.expectApproxEqAbs(K.at(i, j) + V.at(i, j), H.at(i, j), TOLERANCE);
        }
    }
}

// Moves and rotates the whole molecule and compares the eigenvalues of the matrices. A rotation mixes the p functions and the d functions of an atom among themselves, which changes the individual integrals but not the space of the functions, so the eigenvalues must stay the same. This holds only if all five d functions are correct and equally normalized.
test "Eigenvalues of the Integral Matrices Do Not Change When the Molecule Is Moved and Rotated (cc-pVDZ)" {
    var atoms = water;

    for (&atoms) |*atom| {
        const x, const y, const z = atom.coordinates;

        const u, const v = .{ @cos(0.7) * x - @sin(0.7) * y, @sin(0.7) * x + @cos(0.7) * y };

        atom.coordinates = .{ u + 1.5, @cos(1.1) * v - @sin(1.1) * z - 0.8, @sin(1.1) * v + @cos(1.1) * z + 2.3 };
    }

    var opt = reference;

    var original = try run(opt);
    defer original.deinit(gpa);

    opt.system.atoms = &atoms;

    var rotated = try run(opt);
    defer rotated.deinit(gpa);

    inline for (.{ "S", "K", "V", "H" }) |name| {
        var expected = try eigenvalues(@field(original, name).?);
        defer expected.deinit(gpa);

        var actual = try eigenvalues(@field(rotated, name).?);
        defer actual.deinit(gpa);

        for (expected.data, actual.data) |a, b| try std.testing.expectApproxEqAbs(a, b, EIGENVALUE_TOLERANCE);
    }
}

// Calculates the matrices for spin orbitals and with several threads. The operators do not act on the spin, so the first half of the spin orbitals with spin alpha and the second half with spin beta must have the spatial matrices and all elements between them must vanish. The number of threads must not matter.
test "Spin-Orbital Matrices Consist of Two Spatial Blocks and Do Not Depend on the Number of Threads (cc-pVDZ)" {
    var spatial = try run(reference);
    defer spatial.deinit(gpa);

    var opt = reference;

    opt.generalized, opt.nthreads = .{ true, 4 };

    var spin = try run(opt);
    defer spin.deinit(gpa);

    inline for (.{ "S", "K", "V", "H" }) |name| {
        const A, const B = .{ @field(spatial, name).?, @field(spin, name).? };

        try std.testing.expectEqual([2]usize{ 48, 48 }, B.shape);

        for (0..48) |i| for (0..48) |j| {
            const expected = if (i / 24 == j / 24) A.at(i % 24, j % 24) else 0;

            try std.testing.expectApproxEqAbs(expected, B.at(i, j), TOLERANCE);
        };
    }
}

/// Returns the overlap, kinetic, nuclear, and core Hamiltonian integrals between the 1s functions of two of the hydrogen atoms.
fn contractedIntegrals(i: usize, j: usize) [4]f64 {
    var sums: [4]f64, var norm: f64 = .{ @splat(0), 0 };

    for (exponents, coefficients) |a, c| for (exponents, coefficients) |b, d| {
        const p, const mu, const distance = .{ a + b, a * b / (a + b), squaredDistance(position(h3[i]), position(h3[j])) };

        const factor = c * d * std.math.pow(f64, 4 * a * b / (std.math.pi * std.math.pi), 0.75);

        const volume = std.math.pow(f64, std.math.pi / p, 1.5);

        const overlap = factor * volume * @exp(-mu * distance);

        const kinetic = mu * (3 - 2 * mu * distance) * overlap;

        var center: [3]f64, var nuclear: f64 = .{ undefined, 0 };

        for (&center, position(h3[i]), position(h3[j])) |*x, r, s| x.* = (a * r + b * s) / p;

        for (h3) |atom| nuclear -= 2 * @sqrt(p / std.math.pi) * boys(p * squaredDistance(center, position(atom))) * overlap;

        for (&sums, [_]f64{ overlap, kinetic, nuclear, kinetic + nuclear }) |*sum, value| sum.* += value;

        norm += factor * volume;
    };

    for (&sums) |*sum| sum.* /= norm;

    return sums;
}

/// Returns the Boys function of order zero, the integral of exp(-t x^2) for x from zero to one, by its convergent series.
fn boys(t: f64) f64 {
    var term: f64, var sum: f64, var k: f64 = .{ 1, 1, 1 };

    while (term > 1e-17 * sum) : (k += 1) {
        term *= 2 * t / (2 * k + 1);

        sum += term;
    }

    return @exp(-t) * sum;
}

/// Returns the eigenvalues of a symmetric matrix in ascending order.
fn eigenvalues(A: Matrix) !zinq.tensor.Vector(f64) {
    var W = try zinq.tensor.Vector(f64).init(A.nrow(), gpa);
    errdefer W.deinit(gpa);

    var U = try Matrix.init(A.nrow(), A.ncol(), gpa);
    defer U.deinit(gpa);

    try zinq.linear_algebra.syevd(f64, &W, &U, A);

    return W;
}

/// Returns the coordinates of an atom in Bohr.
fn position(atom: zinq.molecular_system.Atom) [3]f64 {
    var r = atom.coordinates;

    for (&r) |*x| x.* *= zinq.constants.A2BOHR;

    return r;
}

/// Returns the squared distance of two points.
fn squaredDistance(a: [3]f64, b: [3]f64) f64 {
    var sum: f64 = 0;

    for (a, b) |x, y| sum += (x - y) * (x - y);

    return sum;
}

/// Calculates the integrals of the input.
fn run(opt: Options) !Result {
    return try zinq.molecular_integrals.run(f64, std.testing.io, opt, false, gpa);
}
