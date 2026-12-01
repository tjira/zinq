//! Validates Complete Active Space Self-Consistent Field energies, analytic gradients, and nonadiabatic couplings.

const std = @import("std");
const zinq = @import("zinq");

const expectSliceApprox = @import("expect.zig").expectSliceApprox;

const TEST_TOLERANCE = 1e-8;

test "CASSCF(2, 2) on Water with Analytical Gradient (STO-3G)" {
    const opt = zinq.casscf.Options{
        .hartree_fock = .{
            .system = "example/molecule/water.xyz",
            .basis = "builtin:sto-3g",
        },
        .active_electrons = 2,
        .active_orbitals = 2,
        .nstate = 2,
        .gradient = .{ .analytic = .{} },
    };

    var res = try zinq.electronic_structure.run(f64, std.testing.io, opt, false, std.testing.allocator);
    defer res.deinit(std.testing.allocator);

    // zig fmt: off
    const expected_grad = [_]f64{
        -0.0042206232506500, -0.0014643510251500, -0.0016874614775300,
         0.0024316956355700, -0.0009418477712300,  0.0014876638796900,
         0.0017889276150700,  0.0024061987963700,  0.0001997975978400,
    };
    // zig fmt: on

    try std.testing.expectApproxEqAbs(-74.9609874914254400, res.energy[0], TEST_TOLERANCE);
    try std.testing.expectApproxEqAbs(-74.6000541696338800, res.energy[1], TEST_TOLERANCE);

    try expectSliceApprox(expected_grad[0..9], res.grad[0].data[0..9], TEST_TOLERANCE);
}

test "CASSCF(2, 2) on Water with RI Analytical Gradient (STO-3G)" {
    const opt = zinq.casscf.Options{
        .hartree_fock = .{
            .system = "example/molecule/water.xyz",
            .basis = "builtin:sto-3g",
            .aux_basis = "builtin:cc-pvdz-rifit",
        },
        .aux_basis = "builtin:cc-pvdz-rifit",
        .active_electrons = 2,
        .active_orbitals = 2,
        .nstate = 2,
        .gradient = .{ .analytic = .{} },
    };

    var res = try zinq.electronic_structure.run(f64, std.testing.io, opt, false, std.testing.allocator);
    defer res.deinit(std.testing.allocator);

    // zig fmt: off
    const expected_grad = [_]f64{
        -0.0042458377090900, -0.0014730865035500, -0.0016975462238800,
         0.0024502943713300, -0.0009686055115000,  0.0015046870135300,
         0.0017955433373100,  0.0024416920150400,  0.0001928592104100,
    };
    // zig fmt: on

    try std.testing.expectApproxEqAbs(-74.9614650952427000, res.energy[0], TEST_TOLERANCE);
    try std.testing.expectApproxEqAbs(-74.6004456626998100, res.energy[1], TEST_TOLERANCE);

    try expectSliceApprox(expected_grad[0..9], res.grad[0].data[0..9], TEST_TOLERANCE);
}
