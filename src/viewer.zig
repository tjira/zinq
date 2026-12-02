//! Interactive graphical rendering interface for projected molecular geometry and orbital density manifolds.

const builtin = @import("builtin");
const config = @import("config");
const embed = @import("embed");
const std = @import("std");

const viewer = @import("cimport.zig").viewer;

const Allocator = std.mem.Allocator;
const MultiReader = std.Io.File.MultiReader;

const MolecularSystem = @import("molecular_system.zig").MolecularSystem;
const ZinqOptions = @import("main.zig").Options;

const checkInvalidInput = @import("validation.zig").checkInvalidInput;

/// Configuration options for the interactive coordinate visualization viewport.
pub const Options = struct {};

/// Execution context handed to the C++ viewer so that it can validate inputs and launch calculations of this executable.
const Host = struct {
    gpa: Allocator,
    io: std.Io,

    /// Spawns this executable on an input inside a working directory and streams its output, returning the exit code.
    fn runProcess(self: *Host, cwd: []const u8, input: []const u8, sink: viewer.ViewerJobSink) !c_int {
        const exe = try std.process.executablePathAlloc(self.io, self.gpa);
        defer self.gpa.free(exe);

        const argv: []const []const u8 = &.{ exe, input };

        var child = try std.process.spawn(self.io, .{
            .argv = argv,
            .cwd = .{ .path = cwd },
            .stdin = .ignore,
            .stdout = .pipe,
            .stderr = .pipe,
            .create_no_window = true,
        });

        defer child.kill(self.io);

        sink.on_start.?(sink.ctx, processHandle(child.id.?));

        {
            defer sink.on_eof.?(sink.ctx);

            try self.forwardOutput(&child, sink);
        }

        return switch (try child.wait(self.io)) {
            .exited => |code| code,
            .signal => |sig| -@as(c_int, @intCast(@backingInt(sig))),
            else => -1,
        };
    }

    /// Forwards chunks of the child standard output and standard error pipes to the sink until both streams close.
    fn forwardOutput(self: *Host, child: *std.process.Child, sink: viewer.ViewerJobSink) !void {
        var buffer: MultiReader.Buffer(2) = undefined;

        var multi: MultiReader = undefined;

        multi.init(self.gpa, self.io, buffer.toStreams(), &.{ child.stdout.?, child.stderr.? });
        defer multi.deinit();

        while (multi.fill(4096, .none)) |_| {
            for (0..2) |i| {
                const reader = multi.reader(i);

                const data = reader.buffered();

                if (data.len > 0) sink.on_output.?(sink.ctx, data.ptr, data.len);

                reader.tossBuffered();
            }
        } else |err| if (err != error.EndOfStream) return err;

        try multi.checkAnyError();
    }
};

/// Initializes GLFW, binds the OpenGL context, and displays the molecular viewport window until closed.
pub fn openWindow(io: std.Io, filename: ?[]const u8, gpa: Allocator) !bool {
    if (config.has_graphics) {
        var host: Host = .{ .gpa = gpa, .io = io };

        const table: viewer.ViewerHost = .{
            .ctx = &host,
            .basis_name = basisName,
            .validate = validate,
            .count_basis = countBasis,
            .run = run,
            .kill = kill,
        };

        const path_c = if (filename) |name| try gpa.dupeSentinel(u8, name, 0) else null;
        defer if (path_c) |path| gpa.free(path);

        return viewer.viewer_open_window(if (path_c) |path| path.ptr else null, &table);
    }

    return false;
}

/// Parses a zinq JSON input into the executable options and checks the physical consistency of every target.
fn checkInput(gpa: Allocator, json: []const u8, writer: *std.Io.Writer) bool {
    var scanner = std.json.Scanner.initCompleteInput(gpa, json);
    defer scanner.deinit();

    var diagnostics: std.json.Diagnostics = .{};

    scanner.enableDiagnostics(&diagnostics);

    const parsed = std.json.parseFromTokenSource(ZinqOptions, gpa, &scanner, .{}) catch |err| {
        const line, const column = .{ diagnostics.getLine(), diagnostics.getColumn() };

        writer.print("JSON ERROR '{s}' AT LINE '{d}' AND COLUMN '{d}' OF THE INPUT", .{ @errorName(err), line, column }) catch {};

        return false;
    };

    defer parsed.deinit();

    @import("read_write.zig").log_capture = writer;
    defer @import("read_write.zig").log_capture = null;

    for (parsed.value.zinq) |target| switch (target) {
        inline else => |opt| checkInvalidInput(opt) catch |err| {
            if (writer.end == 0) writer.print("INPUT VALIDATION FAILED WITH '{s}' ERROR", .{@errorName(err)}) catch {};

            return false;
        },
    };

    return true;
}

/// Counts the basis functions of a molecular system, capturing the logged reason of any failure into a writer.
fn countSystemBasis(host: *Host, xyz: []const u8, basis: []const u8, charge: i32, multiplicity: u32, writer: *std.Io.Writer) i64 {
    @import("read_write.zig").log_capture = writer;

    defer @import("read_write.zig").log_capture = null;

    var sys = MolecularSystem(f64).init(host.io, xyz, basis, charge, multiplicity, host.gpa) catch |err| {
        if (writer.end == 0) writer.print("SYSTEM INITIALIZATION FAILED WITH '{s}' ERROR", .{@errorName(err)}) catch {};

        return -1;
    };

    defer sys.deinit(host.gpa);

    return @intCast(sys.nbf);
}

/// Converts the child process identifier into the integer handle exchanged with the viewer.
fn processHandle(id: std.process.Child.Id) u64 {
    return if (builtin.os.tag == .windows) @intFromPtr(id) else @intCast(id);
}

/// Wraps a C error buffer in a fixed writer that leaves room for the null terminator.
fn errorWriter(err: [*c]u8, err_len: usize) std.Io.Writer {
    return .fixed(err[0 .. err_len - 1]);
}

/// C callback exposing the names of the basis sets embedded in the executable.
fn basisName(ctx: ?*anyopaque, index: usize, name: [*c][*c]const u8, len: [*c]usize) callconv(.c) bool {
    _ = ctx;

    const keys = embed.bases.keys();

    if (index >= keys.len) return false;

    name.*, len.* = .{ keys[index].ptr, keys[index].len };

    return true;
}

/// C callback counting the basis functions of a system for the frontier orbital window of the calculation panel.
fn countBasis(ctx: ?*anyopaque, xyz: [*c]const u8, basis: [*c]const u8, charge: i32, multiplicity: u32, err: [*c]u8, err_len: usize) callconv(.c) i64 {
    const host: *Host = @ptrCast(@alignCast(ctx.?));

    var writer = errorWriter(err, err_len);

    const nbf = countSystemBasis(host, std.mem.span(xyz), std.mem.span(basis), charge, multiplicity, &writer);

    err[writer.end] = 0;

    return nbf;
}

/// C callback forcibly terminating a running calculation process by its handle.
fn kill(ctx: ?*anyopaque, process: u64) callconv(.c) void {
    _ = ctx;

    if (builtin.os.tag == .windows) {
        _ = TerminateProcess(@ptrFromInt(process), 1);
    }

    if (builtin.os.tag != .windows) {
        std.posix.kill(@intCast(process), .KILL) catch {};
    }
}

/// C callback running a calculation to completion on the calling thread and reporting its output and exit code.
fn run(ctx: ?*anyopaque, cwd: [*c]const u8, input: [*c]const u8, sink: [*c]const viewer.ViewerJobSink) callconv(.c) void {
    const host: *Host = @ptrCast(@alignCast(ctx.?));

    const code = host.runProcess(std.mem.span(cwd), std.mem.span(input), sink.*) catch |err| blk: {
        var buffer: [256]u8 = undefined;

        const message = std.fmt.bufPrint(&buffer, "\nCALCULATION FAILED WITH '{s}' ERROR IN THE VIEWER\n", .{@errorName(err)}) catch "";

        sink.*.on_output.?(sink.*.ctx, message.ptr, message.len);

        break :blk -1;
    };

    sink.*.on_exit.?(sink.*.ctx, code);
}

/// C callback validating a zinq JSON input text and writing the first error message into a buffer.
fn validate(ctx: ?*anyopaque, json: [*c]const u8, err: [*c]u8, err_len: usize) callconv(.c) bool {
    const host: *Host = @ptrCast(@alignCast(ctx.?));

    var writer = errorWriter(err, err_len);

    const valid = checkInput(host.gpa, std.mem.span(json), &writer);

    err[writer.end] = 0;

    return valid;
}

/// Terminates a Windows process by its handle with the given exit code.
extern "kernel32" fn TerminateProcess(process: ?*anyopaque, code: u32) callconv(.winapi) c_int;
