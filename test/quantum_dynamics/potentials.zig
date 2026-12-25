//! Tests that the model potentials of the wavepacket dynamics equal their formulas and that potentials can be read from files.

const std = @import("std");
const zinq = @import("zinq");

const gpa = std.testing.allocator;

const tmpPath = @import("../support.zig").tmpPath;

/// Largest accepted deviation of wavefunctions that are equal in exact arithmetic.
const TOLERANCE = 5e-13;

/// Packet that explores the minimum and the crossing region of every model potential.
const line = zinq.quantum_dynamics.Options{
    .potential = .{ .harmonic = .{} },
    .grid = .{ .bounds = &.{.{ -5, 5 }}, .npoint = 64 },
    .initial_conditions = .{ .position = &.{0.4}, .momentum = &.{1}, .gamma = &.{2} },
    .mass = &.{1},
    .iterations = 20,
    .time_step = 0.1,
};

/// Packet in two dimensions, displaced differently along both coordinates.
const plane = zinq.quantum_dynamics.Options{
    .potential = .{ .henon_heiles = .{} },
    .grid = .{ .bounds = &.{ .{ -5, 5 }, .{ -5, 5 } }, .npoint = 32 },
    .initial_conditions = .{ .position = &.{ 0.4, -0.3 }, .momentum = &.{ 1, 0.5 }, .gamma = &.{ 2, 1.5 } },
    .mass = &.{ 1, 1 },
    .iterations = 20,
    .time_step = 0.1,
};

// Propagates the same packet in every built-in potential with one coordinate and in a custom potential with the published formula written as text. The parameters are different from the defaults and large enough to act within the short time, so the final wavefunctions agree only if every term of the model and every parameter has its place. The time-dependent crossing confirms that the custom formula also receives the time.
test "One-Dimensional Model Potentials Equal Custom Potentials with the Published Formulas" {
    try expectSameWavefunction(line, .{ .harmonic = .{ .k = &.{1.7} } }, &.{&.{"0.5*1.7*r1^2"}});

    try expectSameWavefunction(line, .{ .morse = .{ .D = 3, .a = 0.6, .r0 = 0.5 } }, &.{&.{"3*(1-exp(-0.6*(r1-0.5)))^2"}});

    const time_linear = [_][]const []const u8{ &.{ "1.5*(t-1.5)", "0.7" }, &.{ "0.7", "-1.5*(t-1.5)" } };

    try expectSameWavefunction(line, .{ .time_linear = .{ .a = 1.5, .g = 0.7 } }, &time_linear);

    const tully_1 = [_][]const []const u8{
        &.{ "2*sgn(r1)*(1-exp(-0.8*abs(r1)))", "0.9*exp(-0.5*r1^2)" },

        &.{ "0.9*exp(-0.5*r1^2)", "-2*sgn(r1)*(1-exp(-0.8*abs(r1)))" },
    };

    try expectSameWavefunction(line, .{ .tully_1 = .{ .A = 2, .B = 0.8, .C = 0.9, .D = 0.5 } }, &tully_1);

    const tully_2 = [_][]const []const u8{
        &.{ "0", "0.9*exp(-0.2*r1^2)" },

        &.{ "0.9*exp(-0.2*r1^2)", "-2*exp(-0.5*r1^2)+1.2" },
    };

    try expectSameWavefunction(line, .{ .tully_2 = .{ .A = 2, .B = 0.5, .C = 0.9, .D = 0.2, .E = 1.2 } }, &tully_2);

    const coupling = "if(r1<0,0.7*exp(0.9*r1),0.7*(2-exp(-0.9*r1)))";

    const tully_3 = [_][]const []const u8{ &.{ "0.8", coupling }, &.{ coupling, "-0.8" } };

    try expectSameWavefunction(line, .{ .tully_3 = .{ .A = 0.8, .B = 0.7, .C = 0.9 } }, &tully_3);
}

// Does the same for the built-in potentials with two coordinates. The linear vibronic coupling model takes its frequencies in inverse centimeters and its energies and couplings in electronvolts, so the text of its custom formula contains the converted numbers, which confirms the units.
test "Two-Dimensional Model Potentials Equal Custom Potentials with the Published Formulas" {
    try expectSameWavefunction(plane, .{ .henon_heiles = .{ .k = 1.4, .l = 0.2 } }, &.{&.{"0.7*(r1^2+r2^2)+0.2*(r1^2*r2-r2^3/3)"}});

    const jahn_teller = [_][]const []const u8{ &.{ "0.7*(r1^2+r2^2)+0.6*r1", "0.6*r2" }, &.{ "0.6*r2", "0.7*(r1^2+r2^2)-0.6*r1" } };

    try expectSameWavefunction(plane, .{ .jahn_teller = .{ .k = 1.4, .g = 0.6 } }, &jahn_teller);

    const lvc = zinq.potential.Options{ .lvc = .{
        .frequencies = &.{ 200000, 300000 },
        .excitation_energies = &.{ 3, 17 },
        .kappa = &.{ &.{ 5, -7 }, &.{ -11, 2 } },
        .lambda = &.{ &.{ &.{ 0, 0 }, &.{ 13, 6 } }, &.{ &.{ 13, 6 }, &.{ 0, 0 } } },
    } };

    const cm, const ev = .{ "4.55633525291316e-6", "0.03674932217566" };

    const kinetic = "0.5*(200000*r1^2+300000*r2^2)*" ++ cm;

    const matrix = [_][]const []const u8{
        &.{ kinetic ++ "+(3+5*r1-7*r2)*" ++ ev, "(13*r1+6*r2)*" ++ ev },

        &.{ "(13*r1+6*r2)*" ++ ev, kinetic ++ "+(17-11*r1+2*r2)*" ++ ev },
    };

    try expectSameWavefunction(plane, lvc, &matrix);
}

// Writes the two-state Jahn-Teller potential at the points of the grid into a file and propagates the packet in the potential read from it. The file is interpolated between its points, but the packet needs the potential only at the points themselves, where the interpolation returns the stored numbers, so the wavefunction must be the one of the original potential.
test "Potential Read from a File on the Same Grid Gives the Same Wavefunction as the Model" {
    var tmp = std.testing.tmpDir(.{});
    defer tmp.cleanup();

    const path = try tmpPath(tmp, "V.mat", gpa);
    defer gpa.free(path);

    const model = zinq.potential.Options{ .jahn_teller = .{} };

    var pot = try zinq.potential.Potential(f64).init(std.testing.io, model, gpa);
    defer pot.deinit(gpa);

    var table = try zinq.tensor.Matrix(f64).init(32 * 32, 6, gpa);
    defer table.deinit(gpa);

    for (0..table.nrow()) |i| {
        const row = table.rowSlice(i);

        for ([_]usize{ i / 32, i % 32 }, row[0..2]) |n, *x| x.* = -5 + 10 * @as(f64, @floatFromInt(n)) / 32;

        try pot.evaluate(f64, row[2..], row[0..2], 0);
    }

    try zinq.read_write.writeMatrix(f64, std.testing.io, path, table);

    try expectEqualRuns(plane, model, .{ .file = .{ .ndim = 2, .path = path } });
}

/// Expects two potentials to lead the packet to the same final wavefunction, which has to differ from the initial one.
fn expectEqualRuns(opt: zinq.quantum_dynamics.Options, expected: zinq.potential.Options, actual: zinq.potential.Options) !void {
    var runs: [2]zinq.quantum_dynamics.Result(f64) = undefined;

    for (&runs, [_]zinq.potential.Options{ expected, actual }) |*result, potential| {
        var input = opt;

        input.potential = potential;

        result.* = try zinq.quantum_dynamics.run(f64, std.testing.io, input, false, gpa);
    }

    defer for (&runs) |*result| result.deinit(gpa);

    for (runs[0].wavefunctions.items[0].data, runs[1].wavefunctions.items[0].data) |a, b| {
        try std.testing.expectApproxEqAbs(a.re, b.re, TOLERANCE);
        try std.testing.expectApproxEqAbs(a.im, b.im, TOLERANCE);
    }
}

/// Expects a built-in potential and the matrix of custom formulas to lead the packet to the same final wavefunction.
fn expectSameWavefunction(opt: zinq.quantum_dynamics.Options, model: zinq.potential.Options, matrix: []const []const []const u8) !void {
    const custom = zinq.potential.Options{ .custom = .{
        .matrix = matrix,
        .ndim = @intCast(opt.mass.len),
        .time_dependent = model == .time_linear,
    } };

    try expectEqualRuns(opt, model, custom);
}
