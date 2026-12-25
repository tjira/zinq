//! Tests of the finite-difference CASSCF Hessians of several states: agreement of their variants, the energy curvature, and the vibration of H2.

const std = @import("std");
const zinq = @import("zinq");

const gpa = std.testing.allocator;

/// Largest accepted deviation in Eh of energies that are equal in exact arithmetic.
const TOLERANCE = 1e-12;

/// Largest accepted deviation in Eh/Bohr^2 of the differences of gradients from exact symmetry and from the curvature of the energy.
const DIFFERENCE_TOLERANCE = 1e-6;

/// Largest accepted deviation in Eh/Bohr^2 of the differences of energies, which are divided by the square of the step and less accurate.
const ENERGY_DIFFERENCE_TOLERANCE = 3e-5;

/// Water with unequal bonds in a general orientation in angstrom.
const water = [_]zinq.molecular_system.Atom{
    // zig fmt: off
    .{ .element = "O", .coordinates = .{  0.00, 0.00,  0.10 } },
    .{ .element = "H", .coordinates = .{  0.80, 0.10, -0.40 } },
    .{ .element = "H", .coordinates = .{ -0.30, 0.85,  0.30 } },
    // zig fmt: on
};

/// Calculation of the Hessians of the two lowest singlets of water in averaged orbitals from analytic gradients.
const reference = zinq.casscf.Options{
    .hartree_fock = .{ .system = .{ .atoms = &water }, .basis = "builtin:sto-3g", .threshold = 1e-12 },
    .active_electrons = 2,
    .active_orbitals = 2,
    .hessian = .{ .seminumeric = .{ .states = &.{ 0, 1 }, .step = 1e-4, .threshold = 1e-12 } },
    .nstate = 2,
    .orbital_threshold = 1e-9,
    .spin_penalty = 2,
    .threshold = 1e-12,
};

// Compares second derivatives of two states obtained as central differences of analytic gradients with those obtained as second differences of energies. Both approximate the same second derivatives of the same energy surfaces, and the second way does not use the gradient code at all, so they must agree up to the finite-difference errors, which the tolerance covers.
test "State-Averaged CASSCF Hessians of Two Singlets of Water from Analytic Gradients Match the Hessians from Energies (STO-3G)" {
    var opt = reference;

    opt.hessian = .{ .numeric = .{ .states = &.{ 0, 1 }, .step = 5e-4, .threshold = 1e-12 } };

    var res, var res_numeric = .{ try solve(reference), try solve(opt) };

    defer {
        res.deinit(gpa);

        res_numeric.deinit(gpa);
    }

    try std.testing.expectEqual(2, res.hess.len);

    for (res.hess, res_numeric.hess) |H, H_numeric| {
        for (H.data, H_numeric.data) |e, a| try std.testing.expectApproxEqAbs(e, a, ENERGY_DIFFERENCE_TOLERANCE);
    }
}

// Sums every row of the Hessians over the atoms for each Cartesian direction. The gradient does not change when all atoms move together, and this sum is the change of one gradient component under such a common translation, so it must be zero at any geometry and in every state without any reference value.
test "Rows of the State-Averaged CASSCF Hessians of Two Singlets of Water Sum to Zero over Atoms for a Rigid Translation (STO-3G)" {
    var res = try solve(reference);
    defer res.deinit(gpa);

    for (res.hess) |H| {
        try std.testing.expectEqual(3 * water.len, H.nrow());

        for (0..H.nrow()) |r| for (0..3) |axis| {
            var sum: f64 = 0;

            for (0..water.len) |B| sum += H.at(r, 3 * B + axis);

            try std.testing.expectApproxEqAbs(0, sum, DIFFERENCE_TOLERANCE);
        };
    }
}

// Compares the Hessian elements along the bond of H2 with the second derivative of the CASSCF energy as a function of the bond length, obtained from five energies by a formula of fourth order. Moving one atom along the axis changes the bond length by the same amount, so the diagonal element equals the curvature of the energy curve, and moving the other atom changes it in the opposite direction, so the off-diagonal element has the opposite sign. This also confirms the units of the Hessian.
test "CASSCF(2,2) Hessian of H2 Along the Bond Equals the Second Derivative of the Energy Curve (6-31G)" {
    const step = 1e-2;

    var energies: [5]f64 = undefined;

    for (&energies, 0..) |*energy, i| {
        var res = try solve(hydrogenInput(&hydrogen(1.4 + step * (@as(f64, @floatFromInt(i)) - 2)), null));
        defer res.deinit(gpa);

        energy.* = res.energy[0];
    }

    var res = try solve(hydrogenInput(&hydrogen(1.4), .{ .seminumeric = .{ .step = 1e-4, .threshold = 1e-12 } }));
    defer res.deinit(gpa);

    const curvature = (16 * (energies[1] + energies[3]) - energies[0] - energies[4] - 30 * energies[2]) / (12 * step * step);

    try std.testing.expectApproxEqAbs(curvature, res.hess[0].at(5, 5), DIFFERENCE_TOLERANCE);

    try std.testing.expectApproxEqAbs(-curvature, res.hess[0].at(2, 5), DIFFERENCE_TOLERANCE);
}

// Compares the vibration of H2 with an active space and with Hartree-Fock at the same bond length. The second active orbital lets the bond dissociate into neutral atoms instead of partly into ions, which softens it and lowers its wavenumber, the well-known correction of the vibrations that Hartree-Fock overestimates. The zero-point energy of the single vibration must be half of its quantum, which confirms the units of the wavenumbers.
test "CASSCF(2,2) Wavenumber of H2 Is Lower Than the Hartree-Fock One (6-31G)" {
    const atoms = hydrogen(1.4);

    var opt = hydrogenInput(&atoms, .{ .seminumeric = .{ .step = 1e-4, .threshold = 1e-12 } });

    opt.frequency = .{};

    var correlated = try solve(opt);
    defer correlated.deinit(gpa);

    opt.hartree_fock.hessian, opt.hartree_fock.frequency = .{ .{ .seminumeric = .{ .step = 1e-4, .threshold = 1e-12 } }, .{} };

    var uncorrelated = try zinq.electronic_structure.run(f64, std.testing.io, opt.hartree_fock, false, gpa);
    defer uncorrelated.deinit(gpa);

    const cas, const hf = .{ zinq.constants.AU2CM * correlated.freqs[0].at(5), zinq.constants.AU2CM * uncorrelated.freqs[0].at(5) };

    try std.testing.expect(cas > 4000 and cas < hf - 50);

    try std.testing.expectApproxEqAbs(0.5 * cas * zinq.constants.CM2AU, correlated.thermo[0].E_zpve, TOLERANCE);
}

/// Returns the hydrogen molecule with the bond length in Bohr along the z axis.
fn hydrogen(length: f64) [2]zinq.molecular_system.Atom {
    return .{
        // zig fmt: off
        .{ .element = "H", .coordinates = .{ 0, 0,                              0 } },
        .{ .element = "H", .coordinates = .{ 0, 0, length / zinq.constants.A2BOHR } },
        // zig fmt: on
    };
}

/// Returns the CASSCF(2,2) input of the ground state of the hydrogen molecule with the given Hessian.
fn hydrogenInput(atoms: []const zinq.molecular_system.Atom, hessian: @FieldType(zinq.casscf.Options, "hessian")) zinq.casscf.Options {
    var opt = reference;

    opt.hartree_fock.system, opt.hartree_fock.basis, opt.hessian = .{ .{ .atoms = atoms }, "builtin:6-31g", hessian };

    opt.active_electrons, opt.active_orbitals, opt.nstate = .{ 2, 2, 1 };

    return opt;
}

/// Runs the CASSCF calculation of the input.
fn solve(opt: zinq.casscf.Options) !zinq.casscf.Result(f64) {
    return try zinq.electronic_structure.run(f64, std.testing.io, opt, false, gpa);
}
