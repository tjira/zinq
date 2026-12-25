//! Test runner that lists every test with its result, time, and the message of a failure, and repeats the failed ones at the end.

const builtin = @import("builtin");
const std = @import("std");
const zinq = @import("zinq");

const testing = std.testing;

/// Standard library overrides routing errors through the capturable sink of zinq so tests can compare their messages.
pub const std_options: std.Options = .{ .logFn = zinq.read_write.logMessage };

/// Reports a crash of a test like a failure, after which the remaining tests cannot run.
pub const panic = std.debug.FullPanic(crash);

/// Result of a test, printed in front of its name.
const Result = enum { PASSED, FAILED, CRASHED };

/// Memory of the held text, beyond which further text is dropped.
var buffer: [65536]u8 = undefined;

/// Text printed by the running test, held back because Zig prints the message of a failure before the result is known.
var held: std.Io.Writer = .fixed(&buffer);

/// Number of the running test, counted from one.
var number: usize = 0;

/// Time when the running test started.
var start: std.Io.Timestamp = undefined;

/// Results and names of the failed and crashed tests.
var failed: std.ArrayList(struct { Result, []const u8 }) = .empty;

/// Runs all tests and fails if any of them returns an error or leaks memory.
pub fn main(init: std.process.Init.Minimal) void {
    for (builtin.test_functions) |function| {
        testing.allocator_instance = .init(std.heap.page_allocator, .{});

        testing.io_instance = .init(testing.allocator, .{ .environ = init.environ });

        number += 1;

        setHolding(true);

        start = .now(std.Options.debug_io, .awake);

        const result = function.func();

        testing.io_instance.deinit();

        report(if (testing.allocator_instance.deinit() == 0 and !std.meta.isError(result)) .PASSED else .FAILED);
    }

    summarize();
}

/// Reports the crashed test with the message and the place of the crash and ends the program.
fn crash(message: []const u8, address: ?usize) noreturn {
    std.debug.print("{s}\n", .{message});

    std.debug.dumpCurrentStackTrace(.{ .first_address = address });

    report(.CRASHED);

    print(.red, "\n{d} TESTS DID NOT RUN BECAUSE OF THE CRASH\n", .{builtin.test_functions.len - number});

    summarize();

    std.process.exit(1);
}

/// Appends printed text to the held text, as the drain function of the standard error writer.
fn hold(writer: *std.Io.Writer, data: []const []const u8, splat: usize) std.Io.Writer.Error!usize {
    held.writeAll(writer.buffered()) catch {};

    writer.end = 0;

    for (data[0 .. data.len - 1]) |text| held.writeAll(text) catch {};

    for (0..splat) |_| held.writeAll(data[data.len - 1]) catch {};

    return std.Io.Writer.countSplat(data, splat);
}

/// Prints text in a color, or without it if the standard error stream is not a terminal.
fn print(color: std.Io.Terminal.Color, comptime format: []const u8, args: anytype) void {
    const terminal = std.debug.lockStderr(&.{}).terminal();
    defer std.debug.unlockStderr();

    terminal.setColor(color) catch {};

    terminal.writer.print(format, args) catch {};

    terminal.setColor(.reset) catch {};
}

/// Prints the result and the time of the running test and below it the held text.
fn report(result: Result) void {
    const name, const total = .{ builtin.test_functions[number - 1].name, builtin.test_functions.len };

    const elapsed = start.untilNow(std.Options.debug_io, .awake);

    var storage: [64]u8 = undefined;

    const width = std.fmt.count("{d}", .{total});

    const args = .{ .number = number, .width = width, .total = total };

    const prefix = std.fmt.bufPrint(&storage, "[{[number]d: >[width]}/{[total]d}]", args) catch unreachable;

    setHolding(false);

    print(if (result == .PASSED) .green else .red, "{s: <7}", .{@tagName(result)});

    std.debug.print(" {s} {s} ({f})\n", .{ prefix, name, elapsed });

    var lines = std.mem.tokenizeAny(u8, held.buffered(), "\r\n");

    while (lines.next()) |line| std.debug.print("        {s} {s}\n", .{ prefix, line });

    if (result != .PASSED) failed.append(std.heap.page_allocator, .{ result, name }) catch {};
}

/// Starts holding back the text of the standard error stream, or lets it through again.
fn setHolding(holding: bool) void {
    const writer = &std.debug.lockStderr(&.{}).file_writer.interface;
    defer std.debug.unlockStderr();

    if (holding) held.end = 0;

    writer.vtable = if (holding) &.{ .drain = hold } else std.Io.File.Writer.initInterface(&.{}).vtable;
}

/// Prints the number of passed tests and the names of the failed ones, with which the program fails.
fn summarize() void {
    const color: std.Io.Terminal.Color = if (failed.items.len == 0) .green else .red;

    print(color, "\n{d} OF {d} TESTS PASSED\n", .{ number - failed.items.len, builtin.test_functions.len });

    if (failed.items.len > 0) std.debug.print("\n", .{});

    for (failed.items) |item| print(.red, "{s: <7} '{s}'\n", .{ @tagName(item[0]), item[1] });

    if (failed.items.len > 0) std.process.exit(1);
}
