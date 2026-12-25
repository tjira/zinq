//! Tests of the nonadiabatic coupling vectors between CI states: a reference value, an exact model, and symmetry.

const std = @import("std");
const zinq = @import("zinq");

const gpa = std.testing.allocator;

/// Largest accepted deviation in 1/Bohr of couplings that differ only by the errors of the finite differences.
const TOLERANCE = 5e-8;

/// Hydrogen molecule with a stretched bond of 2 Bohr in angstrom.
const h2 = hydrogen(2);

/// Water with unequal bonds in a general orientation in angstrom.
const water = [_]zinq.molecular_system.Atom{
    // zig fmt: off
    .{ .element = "O", .coordinates = .{  0.00, 0.00,  0.10 } },
    .{ .element = "H", .coordinates = .{  0.80, 0.10, -0.40 } },
    .{ .element = "H", .coordinates = .{ -0.30, 0.85,  0.30 } },
    // zig fmt: on
};

/// Tightly converged calculation of the coupling between the two lowest singlets of water in an active space.
const reference = zinq.configuration_interaction.Options{
    .hartree_fock = .{ .system = .{ .atoms = &water }, .basis = "builtin:sto-3g", .threshold = 1e-12 },
    .nacv = .{ .numeric = .{ .step = 2e-5, .threshold = 1e-12 } },
    .nstate = 2,
    .space = .{ .cas = .{ .active_electrons = 4, .active_orbitals = 4, .spin_penalty = 2 } },
};

// Compares the length of the coupling vector with a number from a separate program. That program does not calculate overlaps of many-electron wavefunctions at displaced geometries as Zinq does, but adds the change of the CI coefficients to the change of the orbitals weighted by the transition density. Both formulas give the same derivative of the wavefunction, and the length depends neither on the arbitrary signs of the states nor on the orientation.
test "Length of the CASCI(4,4) Coupling Vector of Water Matches an Independent Reference Value (STO-3G)" {
    var res = try solve(reference);
    defer res.deinit(gpa);

    var square: f64 = 0;

    for (res.nacv[0].data) |d| square += d * d;

    try std.testing.expectApproxEqAbs(0.4762588649, @sqrt(square), TOLERANCE);
}

// Compares the coupling between the ground and the doubly excited singlet of H2 with an exact model. By symmetry both states mix only the two closed-shell determinants, so a single angle describes them, and their coupling along the bond is the derivative of this angle with respect to the bond length. The angle is taken from the coefficients at two bond lengths. The coupling has opposite signs on both atoms because a translation cannot couple two states of the same parity, and it has no component perpendicular to the bond.
test "Full CI Coupling of Two Singlets of H2 Equals the Derivative of Their Mixing Angle (STO-3G)" {
    const step = 1e-3;

    var opt = hydrogenInput(&h2);

    opt.nacv = .{ .numeric = .{ .pairs = &.{.{ 0, 2 }}, .step = 2e-5, .threshold = 1e-12 } };

    var res = try solve(opt);
    defer res.deinit(gpa);

    const derivative = (try mixingAngle(2 + step) - try mixingAngle(2 - step)) / (2 * step);

    const d = res.nacv[0];

    try std.testing.expect(@abs(derivative) > 0.05);

    try std.testing.expectApproxEqAbs(@abs(derivative), @abs(d.at(0, 2)), TOLERANCE);

    try std.testing.expectApproxEqAbs(-d.at(0, 2), d.at(1, 2), TOLERANCE);

    for (0..2) |A| for (0..2) |axis| try std.testing.expectApproxEqAbs(0, d.at(A, axis), TOLERANCE);
}

// Requests the coupling of the same two states in both orders. The states are orthogonal at every geometry, so the derivative of their vanishing overlap shows that the coupling only changes its sign when the states are exchanged. Both are calculated in one run, where the arbitrary signs of the states are the same.
test "CISD Coupling of Water Changes Its Sign When the States Are Exchanged (STO-3G)" {
    var opt = reference;

    opt.nacv.?.numeric.pairs = &.{ .{ 0, 1 }, .{ 1, 0 } };

    opt.space = .{ .excitations = .{ .levels = &.{ 1, 2 }, .spin_penalty = 2 } };

    var res = try solve(opt);
    defer res.deinit(gpa);

    try std.testing.expectEqual(2, res.nacv.len);

    try std.testing.expect(res.nacv[0].maxAbs() > 0.1);

    for (res.nacv[0].data, res.nacv[1].data) |forward, backward| try std.testing.expectApproxEqAbs(-forward, backward, TOLERANCE);
}

// Compares the coupling of rotated water with the rotated coupling of the original molecule. The states turn together with the molecule, so their coupling is a vector on every atom that turns as well. The signs of the states are arbitrary in each calculation, so the vectors may differ by one common sign, which is taken from their scalar product.
test "CASCI Coupling Vector of Rotated Water Equals the Rotated Vector up to a Common Sign (STO-3G)" {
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
test "Coupling Between a Singlet and a Triplet of H2 Is Rejected (STO-3G)" {
    var buffer: [512]u8 = undefined;

    var writer = std.Io.Writer.fixed(&buffer);

    zinq.read_write.log_capture = &writer;
    defer zinq.read_write.log_capture = null;

    var opt = hydrogenInput(&h2);

    opt.nacv, opt.space = .{ .{ .numeric = .{} }, .{ .cas = .{ .active_electrons = 2, .active_orbitals = 2 } } };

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

/// Returns the input of the three singlets of the hydrogen molecule without a coupling.
fn hydrogenInput(atoms: []const zinq.molecular_system.Atom) zinq.configuration_interaction.Options {
    var opt = reference;

    opt.hartree_fock.system, opt.nacv, opt.nstate = .{ .{ .atoms = atoms }, null, 3 };

    opt.space.cas = .{ .active_electrons = 2, .active_orbitals = 2, .spin_penalty = 2 };

    return opt;
}

/// Returns the angle that mixes the doubly excited determinant of H2 with the bond length in Bohr into its ground state.
fn mixingAngle(length: f64) !f64 {
    var res = try solve(hydrogenInput(&hydrogen(length)));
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

/// Runs the CI calculation of the input.
fn solve(opt: zinq.configuration_interaction.Options) !zinq.configuration_interaction.Result(f64) {
    return try zinq.electronic_structure.run(f64, std.testing.io, opt, false, gpa);
}
