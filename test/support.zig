//! Helpers shared by the tests: running a calculation, expecting a failure with its message, comparing arrays, and temporary files.

const std = @import("std");
const zinq = @import("zinq");

const gpa = std.testing.allocator;

/// Runs the calculation of the input, whose type selects the target.
pub fn solve(opt: anytype) !Target(@TypeOf(opt)).Result(f64) {
    const target = Target(@TypeOf(opt));

    const runner = if (@hasDecl(target, "run")) target else zinq.electronic_structure;

    return try runner.run(f64, std.testing.io, opt, false, gpa);
}

/// Expects two arrays to have the same length and equal elements within the tolerance.
pub fn expectClose(expected: []const f64, actual: []const f64, tolerance: f64) !void {
    try std.testing.expectEqual(expected.len, actual.len);

    for (expected, actual) |e, a| try std.testing.expectApproxEqAbs(e, a, tolerance);
}

/// Expects a call to fail with the error, or any if null, and the message, of which only the start is given if it ends with a space.
pub fn expectError(expected: ?anyerror, message: []const u8, comptime function: anytype, args: anytype) !void {
    var buffer: [512]u8 = undefined;

    var writer = std.Io.Writer.fixed(&buffer);

    zinq.read_write.log_capture = &writer;
    defer zinq.read_write.log_capture = null;

    if (@call(.auto, function, args)) |result| {
        var res = result;

        if (@TypeOf(res) != void) res.deinit(gpa);

        std.debug.print("INPUT WAS ACCEPTED INSTEAD OF REJECTED WITH '{s}'\n", .{message});

        return error.TestUnexpectedResult;
    } else |err| {
        const text = writer.buffered();

        const prefix = std.mem.endsWith(u8, message, " ") and std.mem.startsWith(u8, text, message);

        if (!prefix) try std.testing.expectEqualStrings(message, text);

        if (expected) |e| try std.testing.expectEqual(e, err);
    }
}

/// Expects the calculation to fail as an invalid input with the message.
pub fn expectFailure(opt: anytype, message: []const u8) !void {
    try expectError(error.InvalidInput, message, solve, .{opt});
}

/// Expects the validation to reject the input with the message before anything is calculated.
pub fn expectRejected(opt: anytype, message: []const u8) !void {
    try expectError(error.InvalidInput, message, zinq.validation.checkInvalidInput, .{opt});
}

/// Returns the path of a file in the temporary directory.
pub fn tmpPath(tmp: std.testing.TmpDir, name: []const u8, allocator: std.mem.Allocator) ![]const u8 {
    return try std.fmt.allocPrint(allocator, ".zig-cache/tmp/{s}/{s}", .{ tmp.sub_path, name });
}

/// Returns the module of the target with the given type of options.
fn Target(comptime Options: type) type {
    const targets = .{
        zinq.casscf,
        zinq.classical_dynamics,
        zinq.configuration_interaction,
        zinq.fourier_transform,
        zinq.hartree_fock,
        zinq.molecular_integrals,
        zinq.moller_plesset,
        zinq.potential_plot,
        zinq.quantum_dynamics,
    };

    for (targets) |target| if (Options == target.Options) return target;

    @compileError("OPTIONS TYPE '" ++ @typeName(Options) ++ "' IS NOT SUPPORTED");
}
