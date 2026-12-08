//! Validates Complete Active Space Self-Consistent Field energies, analytic gradients, and nonadiabatic couplings.

const std = @import("std");
const zinq = @import("zinq");

const expectSliceApprox = @import("expect.zig").expectSliceApprox;

const TEST_TOLERANCE = 1e-8;

test "CASSCF(2, 2) on Water with Analytical Gradient (STO-3G)" {
    const opt = zinq.casscf.Options{
        .hartree_fock = .{
            .system = .{ .path = "example/molecule/water.xyz" },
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
        -0.0042206248796200, -0.0014643519707300, -0.0016874620190300,
         0.0024316943035500, -0.0009418369685400,  0.0014876600952600,
         0.0017889305760600,  0.0024061889392700,  0.0001998019237700,
    };
    // zig fmt: on

    try std.testing.expectApproxEqAbs(-74.9609874879768200, res.energy[0], TEST_TOLERANCE);
    try std.testing.expectApproxEqAbs(-74.6000541730832800, res.energy[1], TEST_TOLERANCE);

    try expectSliceApprox(expected_grad[0..9], res.grad[0].data[0..9], TEST_TOLERANCE);
}

test "CASSCF(2, 2) on Water with RI Analytical Gradient (STO-3G)" {
    const opt = zinq.casscf.Options{
        .hartree_fock = .{
            .system = .{ .path = "example/molecule/water.xyz" },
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
        -0.0042458393862600, -0.0014730874658600, -0.0016975467850000,
         0.0024502930600000, -0.0009685946793500,  0.0015046832309200,
         0.0017955463267000,  0.0024416821448800,  0.0001928635543800,
    };
    // zig fmt: on

    try std.testing.expectApproxEqAbs(-74.9614650917862700, res.energy[0], TEST_TOLERANCE);
    try std.testing.expectApproxEqAbs(-74.6004456661611400, res.energy[1], TEST_TOLERANCE);

    try expectSliceApprox(expected_grad[0..9], res.grad[0].data[0..9], TEST_TOLERANCE);
}
