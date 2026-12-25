//! Tests that all geometry optimizers reach the same minimum, at which the gradient vanishes.

const std = @import("std");
const zinq = @import("zinq");

const gpa = std.testing.allocator;

/// Largest accepted deviation in atomic units of the bonds of the same minimum and of its vanishing gradient.
const TOLERANCE = 5e-8;

/// Largest accepted deviation in Eh of the energies of the same minimum, to which small errors of the bonds contribute only quadratically.
const ENERGY_TOLERANCE = 1e-11;

/// Largest accepted deviation in Bohr of the bonds optimized with density fitting.
const FITTING_TOLERANCE = 5e-5;

/// Energy in Eh, largest gradient component in Eh/Bohr, and distances of the second and third atom from the first in Bohr.
const Minimum = struct {
    energy: f64,
    gradient: f64,
    bonds: [2]f64,
};

/// Stretched hydrogen molecule in angstrom.
const hydrogen = [_]zinq.molecular_system.Atom{
    // zig fmt: off
    .{ .element = "H", .coordinates = .{ 0.00, 0.00, 0.00 } },
    .{ .element = "H", .coordinates = .{ 0.00, 0.00, 0.90 } },
    // zig fmt: on
};

/// Water distorted from its minimum in angstrom.
const water = [_]zinq.molecular_system.Atom{
    // zig fmt: off
    .{ .element = "O", .coordinates = .{  0.00, 0.00,  0.10 } },
    .{ .element = "H", .coordinates = .{  0.80, 0.10, -0.40 } },
    .{ .element = "H", .coordinates = .{ -0.30, 0.85,  0.30 } },
    // zig fmt: on
};

/// Optimization of water by the default BFGS algorithm.
const reference = zinq.hartree_fock.Options{
    .system = .{ .atoms = &water },
    .basis = "builtin:sto-3g",
    .gradient = .{ .analytic = .{} },
    .optimize = .{ .bfgs = .{ .convergence = .{ .gradient_max = 1e-8, .gradient_rms = 1e-8, .step_max = 1e-6, .step_rms = 1e-6 } } },
    .threshold = 1e-12,
};

// Optimizes a stretched H2 molecule by two different algorithms and then shortens and stretches the optimized bond. The algorithms differ only in the path they take, and the energy curve of H2 has a single minimum, so both must end at the same bond length. The energy must rise on both sides, which proves that the point is a minimum and not merely a point where the algorithm stopped.
test "BFGS and Steepest Descent Find the Same H2 Bond Length, Which Is an Energy Minimum (STO-3G)" {
    var opt = reference;

    opt.system = .{ .atoms = &hydrogen };

    const bfgs = try optimize(opt);

    opt.optimize = .{ .steepest_descent = .{ .convergence = reference.optimize.?.bfgs.convergence, .iterations = 500 } };

    const descent = try optimize(opt);

    try expectSameMinimum(bfgs, descent);

    for ([_]f64{ -0.05, 0.05 }) |stretch| {
        const atoms = [_]zinq.molecular_system.Atom{
            // zig fmt: off
            .{ .element = "H", .coordinates = .{ 0, 0,                                                 0 } },
            .{ .element = "H", .coordinates = .{ 0, 0, (bfgs.bonds[0] + stretch) / zinq.constants.A2BOHR } },
            // zig fmt: on
        };

        opt.system, opt.optimize = .{ .{ .atoms = &atoms }, null };

        const displaced = try optimize(opt);

        try std.testing.expect(displaced.energy > bfgs.energy);
    }
}

// Checks the gradient and the bonds of water optimized from a distorted geometry with unequal bonds. A minimum is a stationary point, so all gradient components must vanish, and the equilibrium structure of water has two equivalent hydrogen atoms, so the optimization must restore the symmetry that the starting geometry lacks.
test "Optimized Water Has a Vanishing Gradient and Two Equal O-H Bonds (STO-3G)" {
    const minimum = try optimize(reference);

    try std.testing.expectApproxEqAbs(0, minimum.gradient, TOLERANCE);

    try std.testing.expectApproxEqAbs(minimum.bonds[0], minimum.bonds[1], TOLERANCE);
}

// Optimizes water in Cartesian and in internal coordinates. The coordinates only describe the same geometries in another way and influence the efficiency of the steps, while the energy surface and its minimum stay the same, so an error in the transformation between them would show up as a different or missing minimum.
test "BFGS in Cartesian Coordinates Finds the Same Water Minimum as in Internal Coordinates (STO-3G)" {
    var opt = reference;

    opt.optimize.?.bfgs.coordinates = .cartesian;

    try expectSameMinimum(try optimize(reference), try optimize(opt));
}

// Optimizes water from two different initial guesses of the Hessian. The initial Hessian only shapes the first steps and is then corrected by the calculated gradients, and convergence is decided by the true gradient, so the resulting minimum cannot depend on the guess.
test "BFGS from the Identity Hessian Finds the Same Water Minimum as from the Lindh Hessian (STO-3G)" {
    var opt = reference;

    opt.optimize.?.bfgs.hessian = .identity;

    try expectSameMinimum(try optimize(reference), try optimize(opt));
}

// Optimizes water by simple steps along the negative gradient and by the BFGS algorithm. Steepest descent uses no Hessian and needs many more steps, but both methods stop only where the gradient vanishes and start in the basin of the same minimum, so they must find the same energy and bonds.
test "Steepest Descent Finds the Same Water Minimum as BFGS (STO-3G)" {
    var opt = reference;

    opt.optimize = .{ .steepest_descent = .{ .convergence = reference.optimize.?.bfgs.convergence, .iterations = 1000, .step = 0.5 } };

    try expectSameMinimum(try optimize(reference), try optimize(opt));
}

// Optimizes water with gradients from finite differences of the energy instead of analytic ones. Both are derivatives of the same energy and agree up to small numerical errors, so the point at which they vanish must be the same within the tolerance.
test "BFGS with Numeric Gradients Finds the Same Water Minimum as with Analytic Gradients (STO-3G)" {
    var opt = reference;

    opt.optimize.?.bfgs.gradient = .{ .numeric = .{ .threshold = 1e-12 } };

    try expectSameMinimum(try optimize(reference), try optimize(opt));
}

// Optimizes water with the generalized and with the restricted method. Both have the same energy for a closed-shell molecule at every geometry visited, so they follow the same energy surface and must find the same minimum.
test "BFGS with Generalized Hartree-Fock Finds the Same Water Minimum as with Restricted (STO-3G)" {
    var opt = reference;

    opt.generalized = .{};

    try expectSameMinimum(try optimize(reference), try optimize(opt));
}

// Optimizes water with density fitting and with exact integrals. The fitted energy surface differs slightly, so its minimum is a little displaced, but the fitting error is small and varies smoothly with the geometry, so the bonds must stay close. The gradient of the fitted energy must still vanish at its own minimum, which confirms that it is the consistent derivative of the fitted energy.
test "BFGS with Density Fitting Finds O-H Bonds of Water Close to the Exact Ones (STO-3G)" {
    var opt = reference;

    opt.aux_basis = "builtin:def2-universal-jkfit";

    const exact, const fitted = .{ try optimize(reference), try optimize(opt) };

    try std.testing.expectApproxEqAbs(0, fitted.gradient, TOLERANCE);

    for (exact.bonds, fitted.bonds) |e, f| try std.testing.expectApproxEqAbs(e, f, FITTING_TOLERANCE);
}

// Allows a single step of an optimization from a distorted geometry, which cannot reach the minimum. The calculation must then return an error instead of a geometry that is not optimized, and the message must state the number of iterations that was exceeded.
test "Optimization Stopped After 1 Iteration Returns the Convergence Error with Its Message" {
    var buffer: [256]u8 = undefined;

    var writer = std.Io.Writer.fixed(&buffer);

    zinq.read_write.log_capture = &writer;
    defer zinq.read_write.log_capture = null;

    var opt = reference;

    opt.optimize.?.bfgs.iterations = 1;

    try std.testing.expectError(error.OptimizationDidNotConverge, optimize(opt));

    try std.testing.expectEqualStrings("GEOMETRY OPTIMIZATION DID NOT CONVERGE WITHIN 1 ITERATIONS", writer.buffered());
}

/// Expects two optimizations to end in the same minimum within the tolerance.
fn expectSameMinimum(expected: Minimum, actual: Minimum) !void {
    try std.testing.expectApproxEqAbs(expected.energy, actual.energy, ENERGY_TOLERANCE);

    for (expected.bonds, actual.bonds) |e, a| try std.testing.expectApproxEqAbs(e, a, TOLERANCE);
}

/// Runs the calculation, optimizing the geometry if requested, and returns the properties of its final geometry.
fn optimize(opt: zinq.hartree_fock.Options) !Minimum {
    var res = try zinq.electronic_structure.run(f64, std.testing.io, opt, false, gpa);
    defer res.deinit(gpa);

    const x = res.ints.sys.coors;

    var bonds = [2]f64{ 0, 0 };

    for (bonds[0 .. x.len / 3 - 1], 1..) |*bond, A| bond.* = zinq.rigid_body.distance(f64, x[0..3].*, x[3 * A ..][0..3].*);

    return .{ .energy = res.energy[0], .gradient = res.grad[0].maxAbs(), .bonds = bonds };
}
