//! Tests of the nonadiabatic coupling vectors between CASSCF states: the full CI limit, an exact model, symmetry, and rejected spins.

const std = @import("std");
const zinq = @import("zinq");

const gpa = std.testing.allocator;

/// Largest accepted deviation in 1/Bohr of couplings that differ only by the errors of the finite differences.
const TOLERANCE = 5e-8;

/// Stretched bond length in Bohr of the hydrogen molecule.
const LENGTH = 2;

/// Water with unequal bonds in a general orientation in angstrom.
const water = [_]zinq.molecular_system.Atom{
    // zig fmt: off
    .{ .element = "O", .coordinates = .{  0.00, 0.00,  0.10 } },
    .{ .element = "H", .coordinates = .{  0.80, 0.10, -0.40 } },
    .{ .element = "H", .coordinates = .{ -0.30, 0.85,  0.30 } },
    // zig fmt: on
};

/// Tightly converged calculation of the coupling between the two lowest singlets of water in averaged orbitals.
const reference = zinq.casscf.Options{
    .hartree_fock = .{ .system = .{ .atoms = &water }, .basis = "builtin:sto-3g", .threshold = 1e-12 },
    .active_electrons = 4,
    .active_orbitals = 4,
    .nacv = .{ .numeric = .{ .step = 2e-5, .threshold = 1e-12 } },
    .nstate = 2,
    .orbital_threshold = 1e-9,
    .spin_penalty = 2,
    .threshold = 1e-12,
};

// Compares the coupling of H2 in a minimal basis with the coupling from the ordinary CI. Both orbitals are active, so the wavefunctions are the full CI ones in both methods and the orbitals cannot influence them. The ground and the doubly excited singlet are compared, and because the signs of the states are arbitrary, only the absolute values must agree.
test "CASSCF Coupling of H2 with All Orbitals Active Equals the Full CI Coupling (STO-3G)" {
    var opt = hydrogenInput(&hydrogen(LENGTH));

    opt.nacv = .{ .numeric = .{ .pairs = &.{.{ 0, 2 }}, .step = 2e-5, .threshold = 1e-12 } };

    const ci = zinq.configuration_interaction.Options{
        .hartree_fock = opt.hartree_fock,
        .nacv = opt.nacv,
        .nstate = 3,
        .space = .{ .cas = .{ .active_electrons = 2, .active_orbitals = 2, .spin_penalty = 2 } },
    };

    var res = try solve(opt);
    defer res.deinit(gpa);

    var res_ci = try zinq.electronic_structure.run(f64, std.testing.io, ci, false, gpa);
    defer res_ci.deinit(gpa);

    try std.testing.expect(res_ci.nacv[0].maxAbs() > 0.05);

    for (res_ci.nacv[0].data, res.nacv[0].data) |e, a| try std.testing.expectApproxEqAbs(@abs(e), @abs(a), TOLERANCE);
}

// Compares the coupling between the ground and the doubly excited singlet of H2 with an exact model in a basis where the orbitals are really optimized. By symmetry both states mix only the two closed-shell determinants, and the two active orbitals of different parity stay orthogonal when the bond length changes, so the coupling along the bond is the derivative of a single mixing angle. The angle is taken from the coefficients at two bond lengths, so it contains the change of the optimized orbitals but no overlap of wavefunctions.
test "CASSCF(2,2) Coupling of Two Singlets of H2 Equals the Derivative of Their Mixing Angle (6-31G)" {
    const step = 1e-3;

    var opt = hydrogenInput(&hydrogen(LENGTH));

    opt.hartree_fock.basis, opt.nacv = .{ "builtin:6-31g", .{ .numeric = .{ .pairs = &.{.{ 0, 2 }}, .step = 2e-5, .threshold = 1e-12 } } };

    var res = try solve(opt);
    defer res.deinit(gpa);

    const derivative = (try mixingAngle(LENGTH + step) - try mixingAngle(LENGTH - step)) / (2 * step);

    const d = res.nacv[0];

    try std.testing.expect(@abs(derivative) > 0.05);

    try std.testing.expectApproxEqAbs(@abs(derivative), @abs(d.at(0, 2)), TOLERANCE);

    try std.testing.expectApproxEqAbs(-d.at(0, 2), d.at(1, 2), TOLERANCE);
}

// Requests the coupling of the same two states in both orders. The states are orthogonal at every geometry, so the derivative of their vanishing overlap shows that the coupling only changes its sign when the states are exchanged. Both are calculated in one run, where the arbitrary signs of the states are the same.
test "CASSCF Coupling of Water Changes Its Sign When the States Are Exchanged (STO-3G)" {
    var opt = reference;

    opt.nacv.?.numeric.pairs = &.{ .{ 0, 1 }, .{ 1, 0 } };

    var res = try solve(opt);
    defer res.deinit(gpa);

    try std.testing.expectEqual(2, res.nacv.len);

    try std.testing.expect(res.nacv[0].maxAbs() > 0.1);

    for (res.nacv[0].data, res.nacv[1].data) |forward, backward| try std.testing.expectApproxEqAbs(-forward, backward, TOLERANCE);
}

// Compares the coupling of rotated water with the rotated coupling of the original molecule. The states turn together with the molecule, so their coupling is a vector on every atom that turns as well. The signs of the states are arbitrary in each calculation, so the vectors may differ by one common sign, which is taken from their scalar product.
test "CASSCF Coupling Vector of Rotated Water Equals the Rotated Vector up to a Common Sign (STO-3G)" {
    var rotated = water;

    for (&rotated, water) |*atom, original| atom.coordinates = rotate(original.coordinates);

    var opt = reference;

    opt.hartree_fock.system = .{ .atoms = &rotated };

    var res, var res_rotated = .{ try solve(reference), try solve(opt) };

    defer {
        res.deinit(gpa);

        res_rotated.deinit(gpa);
    }

    var expected: [9]f64 = undefined;

    for (0..water.len) |A| expected[3 * A ..][0..3].* = rotate(res.nacv[0].rowSlice(A)[0..3].*);

    var product: f64 = 0;

    for (expected, res_rotated.nacv[0].data) |e, a| product += e * a;

    for (expected, res_rotated.nacv[0].data) |e, a| try std.testing.expectApproxEqAbs(std.math.sign(product) * e, a, TOLERANCE);
}

// Requests the coupling between a singlet and a triplet, which are the two lowest states when no spin is selected. The derivative with respect to the nuclear positions does not act on the spin, so states of different spin never couple, and the request is most likely a mistake that must be reported with the spins of both states.
test "Coupling Between a Singlet and a Triplet CASSCF State of H2 Is Rejected (STO-3G)" {
    var buffer: [512]u8 = undefined;

    var writer = std.Io.Writer.fixed(&buffer);

    zinq.read_write.log_capture = &writer;
    defer zinq.read_write.log_capture = null;

    var opt = hydrogenInput(&hydrogen(LENGTH));

    opt.nacv, opt.spin_penalty = .{ .{ .numeric = .{} }, null };

    try std.testing.expectError(error.InvalidInput, solve(opt));

    const message = "NONADIABATIC COUPLING REQUIRES MATCHING SPIN (<S^2> = 0.00 VS 2.00) ACROSS STATE PAIRS";

    try std.testing.expectEqualStrings(message, writer.buffered());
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

/// Returns the input of the three averaged singlets of the hydrogen molecule without a coupling.
fn hydrogenInput(atoms: []const zinq.molecular_system.Atom) zinq.casscf.Options {
    var opt = reference;

    opt.hartree_fock.system, opt.nacv, opt.nstate = .{ .{ .atoms = atoms }, null, 3 };

    opt.active_electrons, opt.active_orbitals = .{ 2, 2 };

    return opt;
}

/// Returns the angle that mixes the doubly excited determinant of H2 with the bond length in Bohr into its ground state.
fn mixingAngle(length: f64) !f64 {
    var opt = hydrogenInput(&hydrogen(length));

    opt.hartree_fock.basis = "builtin:6-31g";

    var res = try solve(opt);
    defer res.deinit(gpa);

    try std.testing.expectEqualSlices(usize, &.{ 0, 1 }, res.dets.items[0]);
    try std.testing.expectEqualSlices(usize, &.{ 2, 3 }, res.dets.items[3]);

    return std.math.atan(res.C_ci.at(3, 0) / res.C_ci.at(0, 0));
}

/// Rotates a vector by fixed angles about the z axis and then about the x axis.
fn rotate(r: [3]f64) [3]f64 {
    const x, const y = .{ @cos(0.4) * r[0] - @sin(0.4) * r[1], @sin(0.4) * r[0] + @cos(0.4) * r[1] };

    return .{ x, @cos(1.1) * y - @sin(1.1) * r[2], @sin(1.1) * y + @cos(1.1) * r[2] };
}

/// Runs the CASSCF calculation of the input.
fn solve(opt: zinq.casscf.Options) !zinq.casscf.Result(f64) {
    return try zinq.electronic_structure.run(f64, std.testing.io, opt, false, gpa);
}
