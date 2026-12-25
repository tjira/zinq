//! Tests of the nuclear derivatives of all integrals: finite differences, invariance to translation, and spin blocks.

const std = @import("std");
const zinq = @import("zinq");

const Options = zinq.molecular_integrals.Options;
const Result = zinq.molecular_integrals.Result(f64);

const gpa = std.testing.allocator;

/// Largest accepted deviation in atomic units of derivatives that are equal in exact arithmetic.
const TOLERANCE = 1e-15;

/// Largest accepted deviation in atomic units from finite differences.
const DIFFERENCE_TOLERANCE = 9e-9;

/// Displacement of an atom for the finite differences in Bohr.
const STEP = 1e-4;

/// Lithium hydride, whose lithium atom has p functions, in a general orientation in angstrom.
const molecule = [_]zinq.molecular_system.Atom{
    // zig fmt: off
    .{ .element = "Li", .coordinates = .{ 0.00, 0.00, 0.00 } },
    .{ .element = "H",  .coordinates = .{ 0.90, 0.50, 1.20 } },
    // zig fmt: on
};

/// All integrals and all their derivatives of lithium hydride.
const reference = Options{
    .system = .{ .atoms = &molecule },
    .basis = "builtin:6-31g",
    .aux_basis = "builtin:def2-universal-jkfit",
    .calculate = .{
        .coulomb_2c = true,
        .coulomb_3c = true,
        .coulomb_ri = true,
        .overlap_d1 = true,
        .kinetic_d1 = true,
        .nuclear_d1 = true,
        .hamiltonian_d1 = true,
        .coulomb_d1 = true,
        .coulomb_2c_d1 = true,
        .coulomb_3c_d1 = true,
        .coulomb_ri_d1 = true,
    },
};

/// Names of the integrals in the result, whose derivatives have the same names with the prefix d.
const fields = [_][]const u8{ "S", "K", "V", "H", "g", "J", "I", "B" };

// Compares the analytic derivatives of all eight kinds of integrals with central differences of the integrals for a displacement of every atom in every direction. The nuclear integrals change also through the moving nuclei, and the fitted integrals through the inverse square root of the metric, whose derivative needs its eigenvectors, so every contribution to the derivatives is tested.
test "Analytic Derivatives of All Integrals Match Finite Differences (6-31G)" {
    var res = try run(reference);
    defer res.deinit(gpa);

    var opt = reference;

    opt.calculate = .{ .coulomb_2c = true, .coulomb_3c = true, .coulomb_ri = true };

    for (0..6) |coordinate| {
        var displaced: [2]Result = undefined;

        for (&displaced, [_]f64{ 1, -1 }) |*result, sign| {
            var atoms = molecule;

            atoms[coordinate / 3].coordinates[coordinate % 3] += sign * STEP / zinq.constants.A2BOHR;

            opt.system.atoms = &atoms;

            result.* = try run(opt);
        }

        defer for (&displaced) |*result| result.deinit(gpa);

        inline for (fields) |name| {
            const plus, const minus = .{ @field(displaced[0], name).?.data, @field(displaced[1], name).?.data };

            for (@field(res, "d" ++ name).?.slice(coordinate).data, plus, minus) |derivative, a, b| {
                try std.testing.expectApproxEqAbs((a - b) / (2 * STEP), derivative, DIFFERENCE_TOLERANCE);
            }
        }
    }
}

// Adds the derivatives with respect to the positions of all atoms in every direction. Their sum is the change of an integral when the whole molecule is moved, which does not change any distance, so it must vanish for every integral. This holds to round-off and is therefore a much more accurate test than finite differences.
test "Derivatives of All Integrals with Respect to All Atoms Add up to Zero (6-31G)" {
    var res = try run(reference);
    defer res.deinit(gpa);

    inline for (fields) |name| for (0..3) |c| {
        const derivatives = @field(res, "d" ++ name).?;

        for (derivatives.slice(c).data, derivatives.slice(3 + c).data) |a, b| try std.testing.expectApproxEqAbs(0, a + b, TOLERANCE);
    };
}

// Calculates the derivatives for spin orbitals and with several threads. They must have the same blocks as the integrals: one-electron derivatives between functions of different spin vanish, and the repulsion derivatives <pq|rs> vanish unless p and r have the same spin and q and s have the same spin.
test "Spin-Orbital Derivatives Have the Spin Blocks of the Integrals (6-31G)" {
    var opt = reference;

    opt.calculate = .{ .overlap_d1 = true, .hamiltonian_d1 = true, .coulomb_d1 = true };

    var spatial = try run(opt);
    defer spatial.deinit(gpa);

    opt.generalized, opt.nthreads = .{ true, 4 };

    var spin = try run(opt);
    defer spin.deinit(gpa);

    const n = spatial.sys.nbf;

    for (0..6) |c| for (0..2 * n) |p| for (0..2 * n) |q| {
        inline for (.{ "dS", "dH" }) |name| {
            const expected = if (p / n == q / n) @field(spatial, name).?.at(.{ c, p % n, q % n }) else 0;

            try std.testing.expectApproxEqAbs(expected, @field(spin, name).?.at(.{ c, p, q }), TOLERANCE);
        }

        for (0..2 * n) |r| for (0..2 * n) |s| {
            const allowed = p / n == r / n and q / n == s / n;

            const expected = if (allowed) spatial.dg.?.at(.{ c, p % n, q % n, r % n, s % n }) else 0;

            try std.testing.expectApproxEqAbs(expected, spin.dg.?.at(.{ c, p, q, r, s }), TOLERANCE);
        };
    };
}

/// Calculates the integrals of the input.
fn run(opt: Options) !Result {
    return try zinq.molecular_integrals.run(f64, std.testing.io, opt, false, gpa);
}
