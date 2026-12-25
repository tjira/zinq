//! Tests that geometry optimizations on the CASSCF energy surfaces of the ground and an excited state reach stationary points.

const std = @import("std");
const zinq = @import("zinq");

const gpa = std.testing.allocator;

/// Largest accepted deviation in atomic units of the bonds of the same minimum and of its vanishing gradient.
const TOLERANCE = 5e-8;

/// Largest accepted deviation in Eh of the energies of the same minimum, to which small errors of the bonds contribute only quadratically.
const ENERGY_TOLERANCE = 1e-11;

/// Largest accepted deviation in Bohr of the bonds optimized with density fitting.
const FITTING_TOLERANCE = 2e-5;

/// Energy in Eh, largest gradient component in Eh/Bohr, and distances of the second and third atom from the first in Bohr.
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

/// Optimization of the ground state of water with four electrons in four active orbitals by the default BFGS algorithm.
const reference = zinq.casscf.Options{
    .hartree_fock = .{ .system = .{ .atoms = &water }, .basis = "builtin:sto-3g", .threshold = 1e-12 },
    .active_electrons = 4,
    .active_orbitals = 4,
    .gradient = .{ .analytic = .{} },
    .optimize = .{ .bfgs = .{ .convergence = .{ .gradient_max = 1e-8, .gradient_rms = 1e-8, .step_max = 1e-6, .step_rms = 1e-6 } } },
    .orbital_threshold = 1e-9,
    .spin_penalty = 2,
    .threshold = 1e-12,
};

// Checks the gradient and the bonds of water optimized from a distorted geometry with unequal bonds. A minimum is a stationary point, so all gradient components must vanish, and the equilibrium structure of water has two equivalent hydrogen atoms, so the optimization must restore the symmetry that the starting geometry lacks. Correlation weakens the bonds, so they must be longer than at the Hartree-Fock minimum, where an optimization that followed the gradient of the reference by mistake would end.
test "Water Optimized with CASSCF Has a Vanishing Gradient and Two Equal O-H Bonds Longer Than with Hartree-Fock (STO-3G)" {
    var opt = reference.hartree_fock;

    opt.optimize = .{ .bfgs = .{} };

    var res = try zinq.electronic_structure.run(f64, std.testing.io, opt, false, gpa);
    defer res.deinit(gpa);

    const minimum = try optimize(reference);

    try std.testing.expectApproxEqAbs(0, minimum.gradient, TOLERANCE);

    try std.testing.expectApproxEqAbs(minimum.bonds[0], minimum.bonds[1], TOLERANCE);

    for (minimum.bonds, bondsOf(res.ints.sys.coors)) |cas, hf| try std.testing.expect(cas > hf + 0.01);
}

// Optimizes formaldehyde in the ground and in the first excited singlet state in averaged orbitals. The excitation moves an electron from a lone pair of oxygen into the antibonding pi orbital of the C-O bond, which weakens the double bond, so this bond must become much longer, as is also observed in experiments. The real excited molecule is also slightly pyramidal, but the forces of a planar molecule have no component out of its plane, so both optimizations stay planar and end at the best planar geometry. An optimization that followed the wrong state would give the same bond twice.
test "C-O Bond of Planar Formaldehyde Is Longer in the Optimized Excited State Than in the Ground State (STO-3G)" {
    const formaldehyde = [_]zinq.molecular_system.Atom{
        // zig fmt: off
        .{ .element = "C", .coordinates = .{  0.00, 0.00,  0.00 } },
        .{ .element = "O", .coordinates = .{  0.00, 0.00,  1.25 } },
        .{ .element = "H", .coordinates = .{  0.94, 0.00, -0.59 } },
        .{ .element = "H", .coordinates = .{ -0.94, 0.00, -0.59 } },
        // zig fmt: on
    };

    var minima: [2]Minimum = undefined;

    for (&minima, [_][]const u32{ &.{0}, &.{1} }) |*minimum, states| {
        var opt = reference;

        opt.hartree_fock.system, opt.nstate = .{ .{ .atoms = &formaldehyde }, 2 };

        opt.active_electrons, opt.active_orbitals = .{ 4, 3 };

        opt.gradient, opt.optimize.?.bfgs.gradient = .{ .{ .analytic = .{ .states = states } }, .{ .analytic = .{ .states = states } } };

        minimum.* = try optimize(opt);

        try std.testing.expectApproxEqAbs(0, minimum.gradient, TOLERANCE);
    }

    try std.testing.expect(minima[1].bonds[0] > minima[0].bonds[0] + 0.1);
}

// Optimizes water by simple steps along the negative gradient and by the BFGS algorithm with gradients from finite differences. All methods stop only where the gradient of the same energy vanishes and start in the basin of the same minimum, so they must find the same energy and bonds although they take different paths.
test "Steepest Descent and Numeric Gradients Find the Same CASSCF Minimum of Water as BFGS (STO-3G)" {
    var descent, var numeric = .{ reference, reference };

    descent.optimize = .{ .steepest_descent = .{ .convergence = reference.optimize.?.bfgs.convergence, .iterations = 1000, .step = 0.5 } };

    numeric.optimize.?.bfgs.gradient = .{ .numeric = .{ .threshold = 1e-12 } };

    const expected = try optimize(reference);

    for ([_]zinq.casscf.Options{ descent, numeric }) |opt| {
        const actual = try optimize(opt);

        try std.testing.expectApproxEqAbs(expected.energy, actual.energy, ENERGY_TOLERANCE);

        for (expected.bonds, actual.bonds) |e, a| try std.testing.expectApproxEqAbs(e, a, TOLERANCE);
    }
}

// Optimizes water with density fitting and with exact integrals. The fitting error is small and varies smoothly with the geometry, so the bonds must stay close, and the gradient of the fitted energy must still vanish at its own minimum, which confirms that it is the consistent derivative of the fitted energy.
test "BFGS with Density Fitting Finds O-H Bonds of Water Close to the Exact CASSCF Ones (STO-3G)" {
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

/// Optimizes the geometry and returns the properties of the minimum of the state whose gradient is requested.
fn optimize(opt: zinq.casscf.Options) !Minimum {
    var res = try zinq.electronic_structure.run(f64, std.testing.io, opt, false, gpa);
    defer res.deinit(gpa);

    const state = if (opt.gradient.?.analytic.states) |states| states[0] else 0;

    return .{ .energy = res.energy[state], .gradient = res.grad[0].maxAbs(), .bonds = bondsOf(res.hartree_fock.ints.sys.coors) };
}
