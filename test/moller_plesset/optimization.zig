//! Tests that geometry optimizations on the Møller-Plesset energy surface reach its minimum, at which the gradient vanishes.

const std = @import("std");
const zinq = @import("zinq");

const gpa = std.testing.allocator;

/// Largest accepted deviation in atomic units of the bonds of the same minimum and of its vanishing gradient.
const TOLERANCE = 5e-8;

/// Largest accepted deviation in Eh of the energies of the same minimum, to which small errors of the bonds contribute only quadratically.
const ENERGY_TOLERANCE = 1e-11;

/// Largest accepted deviation in Bohr of the bonds optimized with density fitting.
const FITTING_TOLERANCE = 5e-5;

/// Energy in Eh, largest gradient component in Eh/Bohr, and distances of both hydrogen atoms from oxygen in Bohr.
const Minimum = struct {
    energy: f64,
    gradient: f64,
    bonds: [2]f64,
};

/// Water distorted from its minimum in angstrom.
const water = [_]zinq.molecular_system.Atom{
    // zig fmt: off
    .{ .element = "O", .coordinates = .{  0.00, 0.00,  0.10 } },
    .{ .element = "H", .coordinates = .{  0.80, 0.10, -0.40 } },
    .{ .element = "H", .coordinates = .{ -0.30, 0.85,  0.30 } },
    // zig fmt: on
};

/// Optimization of water at the MP2 level by the default BFGS algorithm.
const reference = zinq.moller_plesset.Options{
    .hartree_fock = .{
        .system = .{ .atoms = &water },
        .basis = "builtin:sto-3g",
        .response = .{ .threshold = 1e-12 },
        .threshold = 1e-12,
    },
    .gradient = .{ .analytic = .{} },
    .optimize = .{ .bfgs = .{ .convergence = .{ .gradient_max = 1e-8, .gradient_rms = 1e-8, .step_max = 1e-6, .step_rms = 1e-6 } } },
};

// Checks the gradient and the bonds of water optimized from a distorted geometry with unequal bonds. A minimum is a stationary point, so all gradient components must vanish, and the equilibrium structure of water has two equivalent hydrogen atoms, so the optimization must restore the symmetry that the starting geometry lacks.
test "Water Optimized with MP2 and MP3 Has a Vanishing Gradient and Two Equal O-H Bonds (STO-3G)" {
    for ([_]u32{ 2, 3 }) |order| {
        var opt = reference;

        opt.order = order;

        const minimum = try optimize(opt);

        try std.testing.expectApproxEqAbs(0, minimum.gradient, TOLERANCE);

        try std.testing.expectApproxEqAbs(minimum.bonds[0], minimum.bonds[1], TOLERANCE);
    }
}

// Compares the bonds of water optimized with and without correlation. Correlation moves electrons partly into antibonding orbitals and weakens the bonds, so they must become longer. An optimization that followed the gradient of the reference by mistake would end at the Hartree-Fock minimum and fail.
test "MP2 Minimum of Water Has Longer O-H Bonds Than the Hartree-Fock Minimum (STO-3G)" {
    var opt = reference.hartree_fock;

    opt.optimize = reference.optimize;

    var res = try zinq.electronic_structure.run(f64, std.testing.io, opt, false, gpa);
    defer res.deinit(gpa);

    const minimum = try optimize(reference);

    for (minimum.bonds, bondsOf(res.ints.sys.coors)) |mp2, hf| try std.testing.expect(mp2 > hf + 0.01);
}

// Optimizes water by simple steps along the negative gradient and by the BFGS algorithm. Both methods stop only where the gradient vanishes and start in the basin of the same minimum, so they must find the same energy and bonds although they take different paths.
test "Steepest Descent Finds the Same MP2 Minimum of Water as BFGS (STO-3G)" {
    var opt = reference;

    opt.optimize = .{ .steepest_descent = .{ .convergence = reference.optimize.?.bfgs.convergence, .iterations = 1000, .step = 0.5 } };

    try expectSameMinimum(try optimize(reference), try optimize(opt));
}

// Optimizes water with gradients from finite differences of the energy instead of analytic ones. Both are derivatives of the same energy and agree up to small numerical errors, so the point at which they vanish must be the same within the tolerance.
test "BFGS with Numeric Gradients Finds the Same MP2 Minimum of Water as with Analytic Gradients (STO-3G)" {
    var opt = reference;

    opt.optimize.?.bfgs.gradient = .{ .numeric = .{ .threshold = 1e-12 } };

    try expectSameMinimum(try optimize(reference), try optimize(opt));
}

// Optimizes water on the generalized and on the restricted reference. Both have the same energy for a closed-shell molecule at every geometry visited, so they follow the same energy surface and must find the same minimum.
test "BFGS with a Generalized Reference Finds the Same MP2 Minimum of Water as with a Restricted One (STO-3G)" {
    var opt = reference;

    opt.hartree_fock.generalized = .{};

    try expectSameMinimum(try optimize(reference), try optimize(opt));
}

// Optimizes water with density fitting and with exact integrals. The fitting error is small and varies smoothly with the geometry, so the bonds must stay close, and the gradient of the fitted energy must still vanish at its own minimum, which confirms that it is the consistent derivative of the fitted energy.
test "BFGS with Density Fitting Finds O-H Bonds of Water Close to the Exact MP2 Ones (STO-3G)" {
    var opt = reference;

    opt.aux_basis, opt.hartree_fock.aux_basis = .{ "builtin:def2-universal-jkfit", "builtin:def2-universal-jkfit" };

    const exact, const fitted = .{ try optimize(reference), try optimize(opt) };

    try std.testing.expectApproxEqAbs(0, fitted.gradient, TOLERANCE);

    for (exact.bonds, fitted.bonds) |e, f| try std.testing.expectApproxEqAbs(e, f, FITTING_TOLERANCE);
}

/// Returns the distances in Bohr of the second and third atom from the first.
fn bondsOf(x: []const f64) [2]f64 {
    return .{ zinq.rigid_body.distance(f64, x[0..3].*, x[3..6].*), zinq.rigid_body.distance(f64, x[0..3].*, x[6..9].*) };
}

/// Expects two optimizations to end in the same minimum within the tolerance.
fn expectSameMinimum(expected: Minimum, actual: Minimum) !void {
    try std.testing.expectApproxEqAbs(expected.energy, actual.energy, ENERGY_TOLERANCE);

    for (expected.bonds, actual.bonds) |e, a| try std.testing.expectApproxEqAbs(e, a, TOLERANCE);
}

/// Optimizes the geometry and returns the properties of the minimum.
fn optimize(opt: zinq.moller_plesset.Options) !Minimum {
    var res = try zinq.electronic_structure.run(f64, std.testing.io, opt, false, gpa);
    defer res.deinit(gpa);

    return .{ .energy = res.energy[0], .gradient = res.grad[0].maxAbs(), .bonds = bondsOf(res.hartree_fock.ints.sys.coors) };
}
