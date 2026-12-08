// zig fmt: off
const std  = @import("std" );
const zinq = @import("zinq");
// zig fmt: on

const TEST_TOLERANCE = 1e-8;

test "Adiabatic Landau--Zener on Tully's First Potential" {
    const opt = zinq.classical_dynamics.Options{
        .initial_conditions = .{
            .distribution = .{ .wigner = .{ .gamma = &.{2} } },
            .momentum = &.{15},
            .position = &.{-10},
            .state = 0,
        },
        .potential = .{ .tully_1 = .{} },
        .nonadiabatic = .{ .surface_hopping = .{ .landau_zener = .{} } },
        .mass = &.{2000},
        .trajectories = 10,
        .iterations = 3000,
        .time_step = 1,
        .adiabatic = true,
    };

    var output = try zinq.classical_dynamics.run(f64, std.testing.io, opt, false, std.testing.allocator);
    defer output.deinit(std.testing.allocator);

    // zig fmt: off
    try std.testing.expectApproxEqAbs(output.observables.pos.?.at(0), 10.6656268035362718, TEST_TOLERANCE);
    try std.testing.expectApproxEqAbs(output.observables.mom.?.at(0), 13.1521976635855786, TEST_TOLERANCE);
    try std.testing.expectApproxEqAbs(output.observables.pop.?.at(0),  0.5000000000000000, TEST_TOLERANCE);
    try std.testing.expectApproxEqAbs(output.observables.pop.?.at(1),  0.5000000000000000, TEST_TOLERANCE);
    try std.testing.expectApproxEqAbs(output.observables.epot.?,      -0.0000000017158227, TEST_TOLERANCE);
    try std.testing.expectApproxEqAbs(output.observables.ekin.?,       0.0439197242839718, TEST_TOLERANCE);
    // zig fmt: on
}

test "Diabatic Landau--Zener on Tully's First Potential" {
    const opt = zinq.classical_dynamics.Options{
        .initial_conditions = .{
            .distribution = .{ .wigner = .{ .gamma = &.{2} } },
            .momentum = &.{15},
            .position = &.{-10},
            .state = 0,
        },
        .potential = .{ .tully_1 = .{} },
        .nonadiabatic = .{ .surface_hopping = .{ .landau_zener = .{} } },
        .mass = &.{2000},
        .trajectories = 10,
        .iterations = 3000,
        .time_step = 1,
        .adiabatic = false,
    };

    var output = try zinq.classical_dynamics.run(f64, std.testing.io, opt, false, std.testing.allocator);
    defer output.deinit(std.testing.allocator);

    // zig fmt: off
    try std.testing.expectApproxEqAbs(output.observables.pos.?.at(0), 10.4143803999973970, TEST_TOLERANCE);
    try std.testing.expectApproxEqAbs(output.observables.mom.?.at(0), 12.7332390820248110, TEST_TOLERANCE);
    try std.testing.expectApproxEqAbs(output.observables.pop.?.at(0),  0.6000000000000000, TEST_TOLERANCE);
    try std.testing.expectApproxEqAbs(output.observables.pop.?.at(1),  0.4000000000000000, TEST_TOLERANCE);
    try std.testing.expectApproxEqAbs(output.observables.epot.?,       0.0019998953617614, TEST_TOLERANCE);
    try std.testing.expectApproxEqAbs(output.observables.ekin.?,       0.0419197890252760, TEST_TOLERANCE);
    // zig fmt: on
}

test "Adiabatic Landau--Zener on Tully's Second Potential" {
    const opt = zinq.classical_dynamics.Options{
        .initial_conditions = .{
            .distribution = .{ .wigner = .{ .gamma = &.{2} } },
            .momentum = &.{15},
            .position = &.{-10},
            .state = 0,
        },
        .potential = .{ .tully_2 = .{} },
        .nonadiabatic = .{ .surface_hopping = .{ .landau_zener = .{} } },
        .mass = &.{2000},
        .trajectories = 10,
        .iterations = 3000,
        .time_step = 1,
        .adiabatic = true,
    };

    var output = try zinq.classical_dynamics.run(f64, std.testing.io, opt, false, std.testing.allocator);
    defer output.deinit(std.testing.allocator);

    // zig fmt: off
    try std.testing.expectApproxEqAbs(output.observables.pos.?.at(0), 12.7927660164116048, TEST_TOLERANCE);
    try std.testing.expectApproxEqAbs(output.observables.mom.?.at(0), 14.6354249793054265, TEST_TOLERANCE);
    try std.testing.expectApproxEqAbs(output.observables.pop.?.at(0),  1.0000000000000000, TEST_TOLERANCE);
    try std.testing.expectApproxEqAbs(output.observables.pop.?.at(1),  0.0000000000000000, TEST_TOLERANCE);
    try std.testing.expectApproxEqAbs(output.observables.epot.?,      -0.0000000196917084, TEST_TOLERANCE);
    try std.testing.expectApproxEqAbs(output.observables.ekin.?,       0.0539195441611981, TEST_TOLERANCE);
    // zig fmt: on
}

test "Diabatic Landau--Zener on Tully's Second Potential" {
    const opt = zinq.classical_dynamics.Options{
        .initial_conditions = .{
            .distribution = .{ .wigner = .{ .gamma = &.{2} } },
            .momentum = &.{15},
            .position = &.{-10},
            .state = 0,
        },
        .potential = .{ .tully_2 = .{} },
        .nonadiabatic = .{ .surface_hopping = .{ .landau_zener = .{} } },
        .mass = &.{2000},
        .trajectories = 10,
        .iterations = 3000,
        .time_step = 1,
        .adiabatic = false,
    };

    var output = try zinq.classical_dynamics.run(f64, std.testing.io, opt, false, std.testing.allocator);
    defer output.deinit(std.testing.allocator);

    // zig fmt: off
    try std.testing.expectApproxEqAbs(output.observables.pos.?.at(0), 12.5341518417860430, TEST_TOLERANCE);
    try std.testing.expectApproxEqAbs(output.observables.mom.?.at(0), 14.6354277998366080, TEST_TOLERANCE);
    try std.testing.expectApproxEqAbs(output.observables.pop.?.at(0),  0.9999999999999999, TEST_TOLERANCE);
    try std.testing.expectApproxEqAbs(output.observables.pop.?.at(1),  0.0000000000000000, TEST_TOLERANCE);
    try std.testing.expectApproxEqAbs(output.observables.epot.?,       0.0000000000000000, TEST_TOLERANCE);
    try std.testing.expectApproxEqAbs(output.observables.ekin.?,       0.0539195693266239, TEST_TOLERANCE);
    // zig fmt: on
}

test "Adiabatic Landau--Zener on Tully's Third Potential" {
    const opt = zinq.classical_dynamics.Options{
        .initial_conditions = .{
            .distribution = .{ .wigner = .{ .gamma = &.{2} } },
            .momentum = &.{15},
            .position = &.{-10},
            .state = 0,
        },
        .potential = .{ .tully_3 = .{} },
        .nonadiabatic = .{ .surface_hopping = .{ .landau_zener = .{} } },
        .mass = &.{2000},
        .trajectories = 10,
        .iterations = 3000,
        .time_step = 1,
        .adiabatic = true,
    };

    var output = try zinq.classical_dynamics.run(f64, std.testing.io, opt, false, std.testing.allocator);
    defer output.deinit(std.testing.allocator);

    // zig fmt: off
    try std.testing.expectApproxEqAbs(output.observables.pos.?.at(0), 26.9222894860173838, TEST_TOLERANCE);
    try std.testing.expectApproxEqAbs(output.observables.mom.?.at(0), 31.8271555187349904, TEST_TOLERANCE);
    try std.testing.expectApproxEqAbs(output.observables.pop.?.at(0),  1.0000000000000000, TEST_TOLERANCE);
    try std.testing.expectApproxEqAbs(output.observables.pop.?.at(1),  0.0000000000000000, TEST_TOLERANCE);
    try std.testing.expectApproxEqAbs(output.observables.epot.?,      -0.2000008999539862, TEST_TOLERANCE);
    try std.testing.expectApproxEqAbs(output.observables.ekin.?,       0.2533197213564702, TEST_TOLERANCE);
    // zig fmt: on
}

test "Diabatic Landau--Zener on Tully's Third Potential" {
    const opt = zinq.classical_dynamics.Options{
        .initial_conditions = .{
            .distribution = .{ .wigner = .{ .gamma = &.{2} } },
            .momentum = &.{15},
            .position = &.{-10},
            .state = 0,
        },
        .potential = .{ .tully_3 = .{} },
        .nonadiabatic = .{ .surface_hopping = .{ .landau_zener = .{} } },
        .mass = &.{2000},
        .trajectories = 10,
        .iterations = 3000,
        .time_step = 1,
        .adiabatic = false,
    };

    var output = try zinq.classical_dynamics.run(f64, std.testing.io, opt, false, std.testing.allocator);
    defer output.deinit(std.testing.allocator);

    // zig fmt: off
    try std.testing.expectApproxEqAbs(output.observables.pos.?.at(0), 11.9222407208208416, TEST_TOLERANCE);
    try std.testing.expectApproxEqAbs(output.observables.mom.?.at(0), 14.6354276821528622, TEST_TOLERANCE);
    try std.testing.expectApproxEqAbs(output.observables.pop.?.at(0),  1.0000000000000000, TEST_TOLERANCE);
    try std.testing.expectApproxEqAbs(output.observables.pop.?.at(1),  0.0000000000000000, TEST_TOLERANCE);
    try std.testing.expectApproxEqAbs(output.observables.epot.?,       0.0006000000000000, TEST_TOLERANCE);
    try std.testing.expectApproxEqAbs(output.observables.ekin.?,       0.0539195684542596, TEST_TOLERANCE);
    // zig fmt: on
}

test "Adiabatic Landau--Zener on Time-Linear Potential" {
    const opt = zinq.classical_dynamics.Options{
        .initial_conditions = .{
            .distribution = .{ .wigner = .{ .gamma = &.{2} } },
            .momentum = &.{0},
            .position = &.{0},
            .state = 1,
        },
        .potential = .{ .time_linear = .{} },
        .nonadiabatic = .{ .surface_hopping = .{ .landau_zener = .{} } },
        .mass = &.{1},
        .trajectories = 10,
        .iterations = 2000,
        .time_step = 0.01,
        .adiabatic = true,
    };

    var output = try zinq.classical_dynamics.run(f64, std.testing.io, opt, false, std.testing.allocator);
    defer output.deinit(std.testing.allocator);

    // zig fmt: off
    try std.testing.expectApproxEqAbs(output.observables.pos.?.at(0), -7.3223471593512030, TEST_TOLERANCE);
    try std.testing.expectApproxEqAbs(output.observables.mom.?.at(0), -0.3645723178471354, TEST_TOLERANCE);
    try std.testing.expectApproxEqAbs(output.observables.pop.?.at(0),  0.2000000000000000, TEST_TOLERANCE);
    try std.testing.expectApproxEqAbs(output.observables.pop.?.at(1),  0.8000000000000000, TEST_TOLERANCE);
    try std.testing.expectApproxEqAbs(output.observables.epot.?,      60.0119988002399400, TEST_TOLERANCE);
    try std.testing.expectApproxEqAbs(output.observables.ekin.?,       0.8077216762263023, TEST_TOLERANCE);
    // zig fmt: on
}

test "Diabatic Landau--Zener on Time-Linear Potential" {
    const opt = zinq.classical_dynamics.Options{
        .initial_conditions = .{
            .distribution = .{ .wigner = .{ .gamma = &.{2} } },
            .momentum = &.{0},
            .position = &.{0},
            .state = 1,
        },
        .potential = .{ .time_linear = .{} },
        .nonadiabatic = .{ .surface_hopping = .{ .landau_zener = .{} } },
        .mass = &.{1},
        .trajectories = 10,
        .iterations = 2000,
        .time_step = 0.01,
        .adiabatic = false,
    };

    var output = try zinq.classical_dynamics.run(f64, std.testing.io, opt, false, std.testing.allocator);
    defer output.deinit(std.testing.allocator);

    // zig fmt: off
    try std.testing.expectApproxEqAbs(output.observables.pos.?.at(0), -7.3223471593512031, TEST_TOLERANCE);
    try std.testing.expectApproxEqAbs(output.observables.mom.?.at(0), -0.3645723178471355, TEST_TOLERANCE);
    try std.testing.expectApproxEqAbs(output.observables.pop.?.at(0),  0.7000000000000000, TEST_TOLERANCE);
    try std.testing.expectApproxEqAbs(output.observables.pop.?.at(1),  0.3000000000000000, TEST_TOLERANCE);
    try std.testing.expectApproxEqAbs(output.observables.epot.?,      40.0000000000000000, TEST_TOLERANCE);
    try std.testing.expectApproxEqAbs(output.observables.ekin.?,       0.8077216762263024, TEST_TOLERANCE);
    // zig fmt: on
}

test "Adiabatic Fewest Switches on Tully's First Potential" {
    const opt = zinq.classical_dynamics.Options{
        .initial_conditions = .{
            .distribution = .{ .wigner = .{ .gamma = &.{2} } },
            .momentum = &.{15},
            .position = &.{-10},
            .state = 0,
        },
        .potential = .{ .tully_1 = .{} },
        .nonadiabatic = .{ .surface_hopping = .{ .fewest_switches = .{ .coupling = .{ .hst = .{} } } } },
        .mass = &.{2000},
        .trajectories = 10,
        .iterations = 3000,
        .time_step = 1,
        .adiabatic = true,
    };

    var output = try zinq.classical_dynamics.run(f64, std.testing.io, opt, false, std.testing.allocator);
    defer output.deinit(std.testing.allocator);

    // zig fmt: off
    try std.testing.expectApproxEqAbs(output.observables.pos.?.at(0), 11.0050887212904378, TEST_TOLERANCE);
    try std.testing.expectApproxEqAbs(output.observables.mom.?.at(0), 13.7769409725990499, TEST_TOLERANCE);
    try std.testing.expectApproxEqAbs(output.observables.pop.?.at(0),  0.7000000000000000, TEST_TOLERANCE);
    try std.testing.expectApproxEqAbs(output.observables.pop.?.at(1),  0.3000000000000000, TEST_TOLERANCE);
    try std.testing.expectApproxEqAbs(output.observables.epot.?,      -0.0039999961708517, TEST_TOLERANCE);
    try std.testing.expectApproxEqAbs(output.observables.ekin.?,       0.0479196129299625, TEST_TOLERANCE);
    // zig fmt: on
}

test "Diabatic Fewest Switches on Tully's First Potential" {
    const opt = zinq.classical_dynamics.Options{
        .initial_conditions = .{
            .distribution = .{ .wigner = .{ .gamma = &.{2} } },
            .momentum = &.{15},
            .position = &.{-10},
            .state = 0,
        },
        .potential = .{ .tully_1 = .{} },
        .nonadiabatic = .{ .surface_hopping = .{ .fewest_switches = .{} } },
        .mass = &.{2000},
        .trajectories = 10,
        .iterations = 3000,
        .time_step = 1,
        .adiabatic = false,
    };

    var output = try zinq.classical_dynamics.run(f64, std.testing.io, opt, false, std.testing.allocator);
    defer output.deinit(std.testing.allocator);

    // zig fmt: off
    try std.testing.expectApproxEqAbs(output.observables.pos.?.at(0), 11.5357163896262730, TEST_TOLERANCE);
    try std.testing.expectApproxEqAbs(output.observables.mom.?.at(0), 14.2897657346154060, TEST_TOLERANCE);
    try std.testing.expectApproxEqAbs(output.observables.pop.?.at(0),  0.1000000000000000, TEST_TOLERANCE);
    try std.testing.expectApproxEqAbs(output.observables.pop.?.at(1),  0.8999999999999999, TEST_TOLERANCE);
    try std.testing.expectApproxEqAbs(output.observables.epot.?,      -0.0080000052214347, TEST_TOLERANCE);
    try std.testing.expectApproxEqAbs(output.observables.ekin.?,       0.0519196483436765, TEST_TOLERANCE);
    // zig fmt: on
}

test "Adiabatic Fewest Switches on Tully's Second Potential" {
    const opt = zinq.classical_dynamics.Options{
        .initial_conditions = .{
            .distribution = .{ .wigner = .{ .gamma = &.{2} } },
            .momentum = &.{15},
            .position = &.{-10},
            .state = 0,
        },
        .potential = .{ .tully_2 = .{} },
        .nonadiabatic = .{ .surface_hopping = .{ .fewest_switches = .{ .coupling = .{ .hst = .{} } } } },
        .mass = &.{2000},
        .trajectories = 10,
        .iterations = 3000,
        .time_step = 1,
        .adiabatic = true,
    };

    var output = try zinq.classical_dynamics.run(f64, std.testing.io, opt, false, std.testing.allocator);
    defer output.deinit(std.testing.allocator);

    // zig fmt: off
    try std.testing.expectApproxEqAbs(output.observables.pos.?.at(0), 12.6758586536157249, TEST_TOLERANCE);
    try std.testing.expectApproxEqAbs(output.observables.mom.?.at(0), 14.6354351149612150, TEST_TOLERANCE);
    try std.testing.expectApproxEqAbs(output.observables.pop.?.at(0),  1.0000000000000000, TEST_TOLERANCE);
    try std.testing.expectApproxEqAbs(output.observables.pop.?.at(1),  0.0000000000000000, TEST_TOLERANCE);
    try std.testing.expectApproxEqAbs(output.observables.epot.?,      -0.0000000427207902, TEST_TOLERANCE);
    try std.testing.expectApproxEqAbs(output.observables.ekin.?,       0.0539196098911001, TEST_TOLERANCE);
    // zig fmt: on
}

test "Diabatic Fewest Switches on Tully's Second Potential" {
    const opt = zinq.classical_dynamics.Options{
        .initial_conditions = .{
            .distribution = .{ .wigner = .{ .gamma = &.{2} } },
            .momentum = &.{15},
            .position = &.{-10},
            .state = 0,
        },
        .potential = .{ .tully_2 = .{} },
        .nonadiabatic = .{ .surface_hopping = .{ .fewest_switches = .{} } },
        .mass = &.{2000},
        .trajectories = 10,
        .iterations = 3000,
        .time_step = 1,
        .adiabatic = false,
    };

    var output = try zinq.classical_dynamics.run(f64, std.testing.io, opt, false, std.testing.allocator);
    defer output.deinit(std.testing.allocator);

    // zig fmt: off
    try std.testing.expectApproxEqAbs(output.observables.pos.?.at(0), 12.1726621514971040, TEST_TOLERANCE);
    try std.testing.expectApproxEqAbs(output.observables.mom.?.at(0), 14.6354230268728500, TEST_TOLERANCE);
    try std.testing.expectApproxEqAbs(output.observables.pop.?.at(0),  0.9999999999999999, TEST_TOLERANCE);
    try std.testing.expectApproxEqAbs(output.observables.pop.?.at(1),  0.0000000000000000, TEST_TOLERANCE);
    try std.testing.expectApproxEqAbs(output.observables.epot.?,       0.0000000000000000, TEST_TOLERANCE);
    try std.testing.expectApproxEqAbs(output.observables.ekin.?,       0.0539195349674644, TEST_TOLERANCE);
    // zig fmt: on
}

test "Adiabatic Fewest Switches on Tully's Third Potential" {
    const opt = zinq.classical_dynamics.Options{
        .initial_conditions = .{
            .distribution = .{ .wigner = .{ .gamma = &.{2} } },
            .momentum = &.{15},
            .position = &.{-10},
            .state = 0,
        },
        .potential = .{ .tully_3 = .{} },
        .nonadiabatic = .{ .surface_hopping = .{ .fewest_switches = .{ .coupling = .{ .hst = .{} } } } },
        .mass = &.{2000},
        .trajectories = 10,
        .iterations = 3000,
        .time_step = 1,
        .adiabatic = true,
    };

    var output = try zinq.classical_dynamics.run(f64, std.testing.io, opt, false, std.testing.allocator);
    defer output.deinit(std.testing.allocator);

    // zig fmt: off
    try std.testing.expectApproxEqAbs(output.observables.pos.?.at(0), 15.1345197513123360, TEST_TOLERANCE);
    try std.testing.expectApproxEqAbs(output.observables.mom.?.at(0), 17.6684970542176103, TEST_TOLERANCE);
    try std.testing.expectApproxEqAbs(output.observables.pop.?.at(0),  0.9000000000000000, TEST_TOLERANCE);
    try std.testing.expectApproxEqAbs(output.observables.pop.?.at(1),  0.1000000000000000, TEST_TOLERANCE);
    try std.testing.expectApproxEqAbs(output.observables.epot.?,      -0.1400606365636651, TEST_TOLERANCE);
    try std.testing.expectApproxEqAbs(output.observables.ekin.?,       0.1933795329088452, TEST_TOLERANCE);
    // zig fmt: on
}

test "Diabatic Fewest Switches on Tully's Third Potential" {
    const opt = zinq.classical_dynamics.Options{
        .initial_conditions = .{
            .distribution = .{ .wigner = .{ .gamma = &.{2} } },
            .momentum = &.{15},
            .position = &.{-10},
            .state = 0,
        },
        .potential = .{ .tully_3 = .{} },
        .nonadiabatic = .{ .surface_hopping = .{ .fewest_switches = .{} } },
        .mass = &.{2000},
        .trajectories = 10,
        .iterations = 3000,
        .time_step = 1,
        .adiabatic = false,
    };

    var output = try zinq.classical_dynamics.run(f64, std.testing.io, opt, false, std.testing.allocator);
    defer output.deinit(std.testing.allocator);

    // zig fmt: off
    try std.testing.expectApproxEqAbs(output.observables.pos.?.at(0), 12.0136810097444170, TEST_TOLERANCE);
    try std.testing.expectApproxEqAbs(output.observables.mom.?.at(0), 14.7197383447530630, TEST_TOLERANCE);
    try std.testing.expectApproxEqAbs(output.observables.pop.?.at(0),  0.5000000000000000, TEST_TOLERANCE);
    try std.testing.expectApproxEqAbs(output.observables.pop.?.at(1),  0.5000000000000000, TEST_TOLERANCE);
    try std.testing.expectApproxEqAbs(output.observables.epot.?,       0.0000000000000000, TEST_TOLERANCE);
    try std.testing.expectApproxEqAbs(output.observables.ekin.?,       0.0545195684542597, TEST_TOLERANCE);
    // zig fmt: on
}

test "Adiabatic Fewest Switches on Time-Linear Potential" {
    const opt = zinq.classical_dynamics.Options{
        .initial_conditions = .{
            .distribution = .{ .wigner = .{ .gamma = &.{2} } },
            .momentum = &.{0},
            .position = &.{0},
            .state = 1,
        },
        .potential = .{ .time_linear = .{} },
        .nonadiabatic = .{ .surface_hopping = .{ .fewest_switches = .{ .coupling = .{ .hst = .{} } } } },
        .mass = &.{1},
        .trajectories = 10,
        .iterations = 2000,
        .time_step = 0.01,
        .adiabatic = true,
    };

    var output = try zinq.classical_dynamics.run(f64, std.testing.io, opt, false, std.testing.allocator);
    defer output.deinit(std.testing.allocator);

    // zig fmt: off
    try std.testing.expectApproxEqAbs(output.observables.pos.?.at(0), -7.3223471593512030, TEST_TOLERANCE);
    try std.testing.expectApproxEqAbs(output.observables.mom.?.at(0), -0.3645723178471354, TEST_TOLERANCE);
    try std.testing.expectApproxEqAbs(output.observables.pop.?.at(0),  0.2000000000000000, TEST_TOLERANCE);
    try std.testing.expectApproxEqAbs(output.observables.pop.?.at(1),  0.8000000000000000, TEST_TOLERANCE);
    try std.testing.expectApproxEqAbs(output.observables.epot.?,      60.0119988002399400, TEST_TOLERANCE);
    try std.testing.expectApproxEqAbs(output.observables.ekin.?,       0.8077216762263023, TEST_TOLERANCE);
    // zig fmt: on
}

test "Diabatic Fewest Switches on Time-Linear Potential" {
    const opt = zinq.classical_dynamics.Options{
        .initial_conditions = .{
            .distribution = .{ .wigner = .{ .gamma = &.{2} } },
            .momentum = &.{0},
            .position = &.{0},
            .state = 1,
        },
        .potential = .{ .time_linear = .{} },
        .nonadiabatic = .{ .surface_hopping = .{ .fewest_switches = .{} } },
        .mass = &.{1},
        .trajectories = 10,
        .iterations = 2000,
        .time_step = 0.01,
        .adiabatic = false,
    };

    var output = try zinq.classical_dynamics.run(f64, std.testing.io, opt, false, std.testing.allocator);
    defer output.deinit(std.testing.allocator);

    // zig fmt: off
    try std.testing.expectApproxEqAbs(output.observables.pos.?.at(0),  -7.3223471593512031, TEST_TOLERANCE);
    try std.testing.expectApproxEqAbs(output.observables.mom.?.at(0),  -0.3645723178471355, TEST_TOLERANCE);
    try std.testing.expectApproxEqAbs(output.observables.pop.?.at(0),   1.0000000000000000, TEST_TOLERANCE);
    try std.testing.expectApproxEqAbs(output.observables.pop.?.at(1),   0.0000000000000000, TEST_TOLERANCE);
    try std.testing.expectApproxEqAbs(output.observables.epot.?,      100.0000000000000000, TEST_TOLERANCE);
    try std.testing.expectApproxEqAbs(output.observables.ekin.?,        0.8077216762263024, TEST_TOLERANCE);
    // zig fmt: on
}

test "Adiabatic Ehrenfest on Tully's First Potential" {
    const opt = zinq.classical_dynamics.Options{
        .initial_conditions = .{
            .distribution = .{ .wigner = .{ .gamma = &.{2} } },
            .momentum = &.{15},
            .position = &.{-10},
            .state = 0,
        },
        .potential = .{ .tully_1 = .{} },
        .nonadiabatic = .{ .ehrenfest = .{ .coupling = .{ .hst = .{} } } },
        .mass = &.{2000},
        .trajectories = 10,
        .iterations = 3000,
        .time_step = 1,
        .adiabatic = true,
    };

    var output = try zinq.classical_dynamics.run(f64, std.testing.io, opt, false, std.testing.allocator);
    defer output.deinit(std.testing.allocator);

    // zig fmt: off
    try std.testing.expectApproxEqAbs(output.observables.pos.?.at(0), 11.0982165269955200, TEST_TOLERANCE);
    try std.testing.expectApproxEqAbs(output.observables.mom.?.at(0), 13.7307005109170830, TEST_TOLERANCE);
    try std.testing.expectApproxEqAbs(output.observables.pop.?.at(0),  0.6778888888804866, TEST_TOLERANCE);
    try std.testing.expectApproxEqAbs(output.observables.pop.?.at(1),  0.3221111111195151, TEST_TOLERANCE);
    try std.testing.expectApproxEqAbs(output.observables.epot.?,      -0.0035577740070556, TEST_TOLERANCE);
    try std.testing.expectApproxEqAbs(output.observables.ekin.?,       0.0474772351660220, TEST_TOLERANCE);
    // zig fmt: on
}

test "Diabatic Ehrenfest on Tully's First Potential" {
    const opt = zinq.classical_dynamics.Options{
        .initial_conditions = .{
            .distribution = .{ .wigner = .{ .gamma = &.{2} } },
            .momentum = &.{15},
            .position = &.{-10},
            .state = 0,
        },
        .potential = .{ .tully_1 = .{} },
        .nonadiabatic = .{ .ehrenfest = .{} },
        .mass = &.{2000},
        .trajectories = 10,
        .iterations = 3000,
        .time_step = 1,
        .adiabatic = false,
    };

    var output = try zinq.classical_dynamics.run(f64, std.testing.io, opt, false, std.testing.allocator);
    defer output.deinit(std.testing.allocator);

    // zig fmt: off
    try std.testing.expectApproxEqAbs(output.observables.pos.?.at(0), 11.1050744301319355, TEST_TOLERANCE);
    try std.testing.expectApproxEqAbs(output.observables.mom.?.at(0), 13.7392283350592006, TEST_TOLERANCE);
    try std.testing.expectApproxEqAbs(output.observables.pop.?.at(0),  0.3221935637888462, TEST_TOLERANCE);
    try std.testing.expectApproxEqAbs(output.observables.pop.?.at(1),  0.6778064362111489, TEST_TOLERANCE);
    try std.testing.expectApproxEqAbs(output.observables.epot.?,      -0.0035561249904751, TEST_TOLERANCE);
    try std.testing.expectApproxEqAbs(output.observables.ekin.?,       0.0475356050762153, TEST_TOLERANCE);
    // zig fmt: on
}

test "Adiabatic Ehrenfest on Tully's Second Potential" {
    const opt = zinq.classical_dynamics.Options{
        .initial_conditions = .{
            .distribution = .{ .wigner = .{ .gamma = &.{2} } },
            .momentum = &.{15},
            .position = &.{-10},
            .state = 0,
        },
        .potential = .{ .tully_2 = .{} },
        .nonadiabatic = .{ .ehrenfest = .{ .coupling = .{ .hst = .{} } } },
        .mass = &.{2000},
        .trajectories = 10,
        .iterations = 3000,
        .time_step = 1,
        .adiabatic = true,
    };

    var output = try zinq.classical_dynamics.run(f64, std.testing.io, opt, false, std.testing.allocator);
    defer output.deinit(std.testing.allocator);

    // zig fmt: off
    try std.testing.expectApproxEqAbs(output.observables.pos.?.at(0), 11.9916913181709020, TEST_TOLERANCE);
    try std.testing.expectApproxEqAbs(output.observables.mom.?.at(0), 13.5588198091125300, TEST_TOLERANCE);
    try std.testing.expectApproxEqAbs(output.observables.pop.?.at(0),  0.8502857045265048, TEST_TOLERANCE);
    try std.testing.expectApproxEqAbs(output.observables.pop.?.at(1),  0.1497142954727474, TEST_TOLERANCE);
    try std.testing.expectApproxEqAbs(output.observables.epot.?,       0.0074856563070286, TEST_TOLERANCE);
    try std.testing.expectApproxEqAbs(output.observables.ekin.?,       0.0464336081856788, TEST_TOLERANCE);
    // zig fmt: on
}

test "Diabatic Ehrenfest on Tully's Second Potential" {
    const opt = zinq.classical_dynamics.Options{
        .initial_conditions = .{
            .distribution = .{ .wigner = .{ .gamma = &.{2} } },
            .momentum = &.{15},
            .position = &.{-10},
            .state = 0,
        },
        .potential = .{ .tully_2 = .{} },
        .nonadiabatic = .{ .ehrenfest = .{} },
        .mass = &.{2000},
        .trajectories = 10,
        .iterations = 3000,
        .time_step = 1,
        .adiabatic = false,
    };

    var output = try zinq.classical_dynamics.run(f64, std.testing.io, opt, false, std.testing.allocator);
    defer output.deinit(std.testing.allocator);

    // zig fmt: off
    try std.testing.expectApproxEqAbs(output.observables.pos.?.at(0), 12.0235650532486886, TEST_TOLERANCE);
    try std.testing.expectApproxEqAbs(output.observables.mom.?.at(0), 13.5993029433022237, TEST_TOLERANCE);
    try std.testing.expectApproxEqAbs(output.observables.pop.?.at(0),  0.8503511626097490, TEST_TOLERANCE);
    try std.testing.expectApproxEqAbs(output.observables.pop.?.at(1),  0.1496488373895047, TEST_TOLERANCE);
    try std.testing.expectApproxEqAbs(output.observables.epot.?,       0.0074723223268263, TEST_TOLERANCE);
    try std.testing.expectApproxEqAbs(output.observables.ekin.?,       0.0467100979913131, TEST_TOLERANCE);
    // zig fmt: on
}

test "Adiabatic Ehrenfest on Tully's Third Potential" {
    const opt = zinq.classical_dynamics.Options{
        .initial_conditions = .{
            .distribution = .{ .wigner = .{ .gamma = &.{2} } },
            .momentum = &.{15},
            .position = &.{-10},
            .state = 0,
        },
        .potential = .{ .tully_3 = .{} },
        .nonadiabatic = .{ .ehrenfest = .{ .coupling = .{ .hst = .{} } } },
        .mass = &.{2000},
        .trajectories = 10,
        .iterations = 3000,
        .time_step = 1,
        .adiabatic = true,
    };

    var output = try zinq.classical_dynamics.run(f64, std.testing.io, opt, false, std.testing.allocator);
    defer output.deinit(std.testing.allocator);

    // zig fmt: off
    try std.testing.expectApproxEqAbs(output.observables.pos.?.at(0), 17.2790480965840450, TEST_TOLERANCE);
    try std.testing.expectApproxEqAbs(output.observables.mom.?.at(0), 21.1078788912937370, TEST_TOLERANCE);
    try std.testing.expectApproxEqAbs(output.observables.pop.?.at(0),  0.6453232173199154, TEST_TOLERANCE);
    try std.testing.expectApproxEqAbs(output.observables.pop.?.at(1),  0.3546764887651338, TEST_TOLERANCE);
    try std.testing.expectApproxEqAbs(output.observables.epot.?,      -0.0581295816836050, TEST_TOLERANCE);
    try std.testing.expectApproxEqAbs(output.observables.ekin.?,       0.1114488734245425, TEST_TOLERANCE);
    // zig fmt: on
}

test "Diabatic Ehrenfest on Tully's Third Potential" {
    const opt = zinq.classical_dynamics.Options{
        .initial_conditions = .{
            .distribution = .{ .wigner = .{ .gamma = &.{2} } },
            .momentum = &.{15},
            .position = &.{-10},
            .state = 0,
        },
        .potential = .{ .tully_3 = .{} },
        .nonadiabatic = .{ .ehrenfest = .{} },
        .mass = &.{2000},
        .trajectories = 10,
        .iterations = 3000,
        .time_step = 1,
        .adiabatic = false,
    };

    var output = try zinq.classical_dynamics.run(f64, std.testing.io, opt, false, std.testing.allocator);
    defer output.deinit(std.testing.allocator);

    // zig fmt: off
    try std.testing.expectApproxEqAbs(output.observables.pos.?.at(0),  2.5501452145589107, TEST_TOLERANCE);
    try std.testing.expectApproxEqAbs(output.observables.mom.?.at(0), -1.4160861088221239, TEST_TOLERANCE);
    try std.testing.expectApproxEqAbs(output.observables.pop.?.at(0),  0.3801717018587997, TEST_TOLERANCE);
    try std.testing.expectApproxEqAbs(output.observables.pop.?.at(1),  0.6198282912718285, TEST_TOLERANCE);
    try std.testing.expectApproxEqAbs(output.observables.epot.?,       0.0355182152434366, TEST_TOLERANCE);
    try std.testing.expectApproxEqAbs(output.observables.ekin.?,       0.0189996160465501, TEST_TOLERANCE);
    // zig fmt: on
}

test "Adiabatic Ehrenfest on Time-Linear Potential" {
    const opt = zinq.classical_dynamics.Options{
        .initial_conditions = .{
            .distribution = .{ .wigner = .{ .gamma = &.{2} } },
            .momentum = &.{0},
            .position = &.{0},
            .state = 1,
        },
        .potential = .{ .time_linear = .{} },
        .nonadiabatic = .{ .ehrenfest = .{ .coupling = .{ .hst = .{} } } },
        .mass = &.{1},
        .trajectories = 10,
        .iterations = 2000,
        .time_step = 0.01,
        .adiabatic = true,
    };

    var output = try zinq.classical_dynamics.run(f64, std.testing.io, opt, false, std.testing.allocator);
    defer output.deinit(std.testing.allocator);

    // zig fmt: off
    try std.testing.expectApproxEqAbs(output.observables.pos.?.at(0), -7.3223471593512030, TEST_TOLERANCE);
    try std.testing.expectApproxEqAbs(output.observables.mom.?.at(0), -0.3645723178471355, TEST_TOLERANCE);
    try std.testing.expectApproxEqAbs(output.observables.pop.?.at(0),  0.2843724293716017, TEST_TOLERANCE);
    try std.testing.expectApproxEqAbs(output.observables.pop.?.at(1),  0.7155878606867423, TEST_TOLERANCE);
    try std.testing.expectApproxEqAbs(output.observables.epot.?,      43.1301665778819200, TEST_TOLERANCE);
    try std.testing.expectApproxEqAbs(output.observables.ekin.?,       0.8077216762263024, TEST_TOLERANCE);
    // zig fmt: on
}

test "Diabatic Ehrenfest on Time-Linear Potential" {
    const opt = zinq.classical_dynamics.Options{
        .initial_conditions = .{
            .distribution = .{ .wigner = .{ .gamma = &.{2} } },
            .momentum = &.{0},
            .position = &.{0},
            .state = 1,
        },
        .potential = .{ .time_linear = .{} },
        .nonadiabatic = .{ .ehrenfest = .{} },
        .mass = &.{1},
        .trajectories = 10,
        .iterations = 2000,
        .time_step = 0.01,
        .adiabatic = false,
    };

    var output = try zinq.classical_dynamics.run(f64, std.testing.io, opt, false, std.testing.allocator);
    defer output.deinit(std.testing.allocator);

    // zig fmt: off
    try std.testing.expectApproxEqAbs(output.observables.pos.?.at(0), -7.3223471593512031, TEST_TOLERANCE);
    try std.testing.expectApproxEqAbs(output.observables.mom.?.at(0), -0.3645723178471355, TEST_TOLERANCE);
    try std.testing.expectApproxEqAbs(output.observables.pop.?.at(0),  0.7245718462070273, TEST_TOLERANCE);
    try std.testing.expectApproxEqAbs(output.observables.pop.?.at(1),  0.2753884438513731, TEST_TOLERANCE);
    try std.testing.expectApproxEqAbs(output.observables.epot.?,      44.3968192572406792, TEST_TOLERANCE);
    try std.testing.expectApproxEqAbs(output.observables.ekin.?,       0.8077216762263024, TEST_TOLERANCE);
    // zig fmt: on
}

test "Hartree-Fock Molecular Dynamics on Water (STO-3G)" {
    const opt = zinq.classical_dynamics.Options{
        .initial_conditions = .{},
        .iterations = 2,
        .time_step = 10,
        .trajectories = 1,
        .potential = .{
            .ab_initio = .{
                .hartree_fock = .{
                    .system = .{ .path = "example/molecule/water.xyz" },
                    .basis = "builtin:sto-3g",
                    .gradient = .{ .analytic = .{} },
                },
            },
        },
    };

    var output = try zinq.classical_dynamics.run(f64, std.testing.io, opt, false, std.testing.allocator);
    defer output.deinit(std.testing.allocator);

    // zig fmt: off
    try std.testing.expectApproxEqAbs(output.observables.pos.?.at(0), -0.0804730625246396, TEST_TOLERANCE);
    try std.testing.expectApproxEqAbs(output.observables.pos.?.at(1), -0.0278996985210011, TEST_TOLERANCE);
    try std.testing.expectApproxEqAbs(output.observables.pos.?.at(2), -0.0320843218204610, TEST_TOLERANCE);
    try std.testing.expectApproxEqAbs(output.observables.pos.?.at(3),  1.2348088833895834, TEST_TOLERANCE);
    try std.testing.expectApproxEqAbs(output.observables.pos.?.at(4), -0.9758552998220694, TEST_TOLERANCE);
    try std.testing.expectApproxEqAbs(output.observables.pos.?.at(5),  0.8991694294204026, TEST_TOLERANCE);
    try std.testing.expectApproxEqAbs(output.observables.pos.?.at(6),  0.7282093474983120, TEST_TOLERANCE);
    try std.testing.expectApproxEqAbs(output.observables.pos.?.at(7),  1.6558993335623913, TEST_TOLERANCE);
    try std.testing.expectApproxEqAbs(output.observables.pos.?.at(8), -0.1138402199568459, TEST_TOLERANCE);

    try std.testing.expectApproxEqAbs(output.observables.mom.?.at(0), -0.0000041763433001, TEST_TOLERANCE);
    try std.testing.expectApproxEqAbs(output.observables.mom.?.at(1),  0.0000289045552693, TEST_TOLERANCE);
    try std.testing.expectApproxEqAbs(output.observables.mom.?.at(2), -0.0000104321053240, TEST_TOLERANCE);
    try std.testing.expectApproxEqAbs(output.observables.mom.?.at(3),  0.0000139056986614, TEST_TOLERANCE);
    try std.testing.expectApproxEqAbs(output.observables.mom.?.at(4), -0.0000122022758753, TEST_TOLERANCE);
    try std.testing.expectApproxEqAbs(output.observables.mom.?.at(5),  0.0000104749390950, TEST_TOLERANCE);
    try std.testing.expectApproxEqAbs(output.observables.mom.?.at(6), -0.0000097293552181, TEST_TOLERANCE);
    try std.testing.expectApproxEqAbs(output.observables.mom.?.at(7), -0.0000167022793685, TEST_TOLERANCE);
    try std.testing.expectApproxEqAbs(output.observables.mom.?.at(8), -0.0000000428337595, TEST_TOLERANCE);

    try std.testing.expectApproxEqAbs(output.observables.epot.?, -74.9659012172974400, TEST_TOLERANCE);
    try std.testing.expectApproxEqAbs(output.observables.ekin.?,   0.0000000000002412, TEST_TOLERANCE);
    // zig fmt: on
}
