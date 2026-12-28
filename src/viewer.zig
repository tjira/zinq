//! Interactive graphical rendering interface for projected molecular geometry and orbital density manifolds.

const builtin = @import("builtin");
const config = @import("config");
const embed = @import("embed");
const std = @import("std");

const read_write = @import("read_write.zig");
const viewer = @import("cimport.zig").viewer;

const Allocator = std.mem.Allocator;
const MultiReader = std.Io.File.MultiReader;

const Atom = @import("molecular_system.zig").Atom;
const MolecularSystem = @import("molecular_system.zig").MolecularSystem;
const ZinqOptions = @import("main.zig").Options;

const checkInvalidInput = @import("validation.zig").checkInvalidInput;

/// Null-terminated names of the basis sets embedded in the executable, shown by the calculation panel.
const BASIS_NAMES = blk: {
    var names: [embed.bases.keys().len][*:0]const u8 = undefined;

    for (&names, embed.bases.keys()) |*name, key| name.* = key ++ "";

    break :blk names;
};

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

/// Context of the callbacks, which outlives the window because PubChem downloads may still run on their threads when it closes.
var window_host: Host = undefined;

/// Saves line plots or displays them in a window until closed, returning false on a failure or without graphics.
pub fn openPlot(figure: viewer.ViewerFigure) bool {
    return if (config.has_graphics) viewer.viewer_open_plot(&figure) else false;
}

/// Initializes GLFW, binds the OpenGL context, and displays the molecular viewport window until closed.
pub fn openWindow(io: std.Io, filename: ?[]const u8, gpa: Allocator) !bool {
    if (config.has_graphics) {
        window_host = .{ .gpa = gpa, .io = io };

        const table: viewer.ViewerHost = .{
            .ctx = &window_host,
            .basis_names = &BASIS_NAMES,
            .nbasis = BASIS_NAMES.len,
            .validate = validate,
            .count_basis = countBasis,
            .run = run,
            .kill = kill,
            .fetch = fetch,
            .open_url = openUrl,
            .version = std.fmt.comptimePrint("{s}", .{config.version}),
        };

        const path_c = if (filename) |name| try gpa.dupeSentinel(u8, name, 0) else null;
        defer if (path_c) |path| gpa.free(path);

        return viewer.viewer_open_window(if (path_c) |path| path.ptr else null, &table);
    }

    return false;
}

/// Opens the viewer without a console window on Windows when launched by double-click with no parent console.
pub fn openDetachedWindow(io: std.Io, args: []const []const u8, gpa: Allocator) !bool {
    if (builtin.os.tag != .windows or !config.has_graphics or !isStandaloneConsole()) return false;

    const path: ?[]const u8 = if (args.len <= 1) null else if (args.len == 2 and isViewerFile(args[1])) args[1] else return false;

    _ = FreeConsole();

    errdefer showViewerError();

    return if (try openWindow(io, path, gpa)) true else error.ViewerNotOpened;
}

/// Parses a zinq JSON input into the executable options and checks the physical consistency of every target.
fn checkInput(gpa: Allocator, json: []const u8, writer: *std.Io.Writer) bool {
    var position: [2]u64 = undefined;

    const parsed = read_write.parseJson(ZinqOptions, gpa, json, &position) catch |err| {
        writer.print("JSON ERROR '{s}' AT LINE {d} AND COLUMN {d} OF THE INPUT", .{ @errorName(err), position[0], position[1] }) catch {};

        return false;
    };

    defer parsed.deinit();

    for (parsed.value.zinq) |target| switch (target) {
        inline else => |opt| checkInvalidInput(opt) catch |err| {
            if (writer.end == 0) writer.print("INPUT VALIDATION FAILED WITH '{s}' ERROR", .{@errorName(err)}) catch {};

            return false;
        },
    };

    return true;
}

/// Counts the basis functions of a molecular system given as a JSON array of atoms, writing the reason of any failure into a writer.
fn countSystemBasis(host: *Host, json: []const u8, basis: []const u8, charge: i32, multiplicity: u32, writer: *std.Io.Writer) i64 {
    const atoms = std.json.parseFromSlice([]const Atom, host.gpa, json, .{}) catch |err| {
        writer.print("JSON ERROR '{s}' IN THE MOLECULAR SYSTEM", .{@errorName(err)}) catch {};

        return -1;
    };

    defer atoms.deinit();

    var sys = MolecularSystem(f64).init(host.io, .{ .atoms = atoms.value }, basis, charge, multiplicity, host.gpa) catch |err| {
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

/// Waits for a browser launcher to exit on its own thread, since some launchers run as long as the browser.
fn awaitLauncher(io: std.Io, launcher: std.process.Child) void {
    var child = launcher;

    _ = child.wait(io) catch {};
}

/// Calls a check with the messages logged on this thread captured into a null-terminated C error buffer passed as its last argument.
fn captureLog(err: [*c]u8, err_len: usize, comptime func: anytype, args: anytype) @typeInfo(@TypeOf(func)).@"fn".return_type.? {
    var writer: std.Io.Writer = .fixed(err[0 .. err_len - 1]);

    const outer = read_write.log_capture;

    read_write.log_capture = &writer;

    defer {
        read_write.log_capture = outer;

        err[writer.end] = 0;
    }

    return @call(.auto, func, args ++ .{&writer});
}

/// C callback counting the basis functions of a system for the frontier orbital window of the calculation panel.
fn countBasis(ctx: ?*anyopaque, atoms: [*c]const u8, basis: [*c]const u8, charge: i32, multiplicity: u32, err: [*c]u8, err_len: usize) callconv(.c) i64 {
    const host: *Host = @ptrCast(@alignCast(ctx.?));

    return captureLog(err, err_len, countSystemBasis, .{ host, std.mem.span(atoms), std.mem.span(basis), charge, multiplicity });
}

/// C callback downloading a URL over HTTPS into a sink, returning the HTTP status code or -1 when the server could not be reached.
fn fetch(ctx: ?*anyopaque, url: [*c]const u8, append: ?*const fn (?*anyopaque, [*c]const u8, usize) callconv(.c) void, user: ?*anyopaque) callconv(.c) c_int {
    const host: *Host = @ptrCast(@alignCast(ctx.?));

    var client: std.http.Client = .{ .allocator = host.gpa, .io = host.io };
    defer client.deinit();

    var body: std.Io.Writer.Allocating = .init(host.gpa);
    defer body.deinit();

    const result = client.fetch(.{ .location = .{ .url = std.mem.span(url) }, .response_writer = &body.writer }) catch return -1;

    append.?(user, body.written().ptr, body.written().len);

    return @backingInt(result.status);
}

/// C callback forcibly terminating a running calculation process by its handle.
fn kill(ctx: ?*anyopaque, process: u64) callconv(.c) void {
    _ = ctx;

    if (builtin.os.tag == .windows) {
        _ = TerminateProcess(@ptrFromInt(process), 1);
    } else {
        std.posix.kill(@intCast(process), .KILL) catch {};
    }
}

/// C callback opening a URL in the default browser through the shell on Windows or the 'open' and 'xdg-open' launchers elsewhere.
fn openUrl(ctx: ?*anyopaque, url: [*c]const u8) callconv(.c) void {
    const host: *Host = @ptrCast(@alignCast(ctx.?));

    if (builtin.os.tag == .windows) {
        _ = ShellExecuteA(null, "open", url, null, null, 1);

        return;
    }

    const launcher = if (builtin.os.tag.isDarwin()) "open" else "xdg-open";

    const argv: []const []const u8 = &.{ launcher, std.mem.span(url) };

    const child = std.process.spawn(host.io, .{ .argv = argv, .stdin = .ignore, .stdout = .ignore, .stderr = .ignore }) catch return;

    if (std.Thread.spawn(.{}, awaitLauncher, .{ host.io, child })) |thread| thread.detach() else |_| {}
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

    return captureLog(err, err_len, checkInput, .{ host.gpa, std.mem.span(json) });
}

/// Returns true when running on Windows inside a dedicated console window with no parent process and unredirected streams.
fn isStandaloneConsole() bool {
    if (builtin.os.tag != .windows) return false;

    if (GetConsoleWindow() == null) return false;

    var pids: [2]u32 = undefined;

    if (GetConsoleProcessList(&pids, pids.len) != 1) return false;

    var mode: u32 = 0;

    for ([_]i32{ -10, -11, -12 }) |id| {
        const handle = GetStdHandle(@bitCast(id)) orelse return false;

        if (GetConsoleMode(handle, &mode) == 0) return false;
    }

    return true;
}

/// Returns true if the path has a molecular coordinate or volumetric cube extension supported by the viewer.
fn isViewerFile(path: []const u8) bool {
    return std.ascii.endsWithIgnoreCase(path, ".xyz") or std.ascii.endsWithIgnoreCase(path, ".cube");
}

/// Displays a native Windows error dialog when the detached viewer fails to open.
fn showViewerError() void {
    _ = MessageBoxA(null, "The molecular viewer failed to open.", "Zinq Viewer", 0x10);
}

/// Detaches the calling process from its Windows console window.
extern "kernel32" fn FreeConsole() callconv(.winapi) c_int;

/// Retrieves the current input or output mode of a Windows console handle, returning zero for non-console handles.
extern "kernel32" fn GetConsoleMode(handle: ?*anyopaque, mode: *u32) callconv(.winapi) c_int;

/// Retrieves the count and identifiers of processes attached to the current Windows console.
extern "kernel32" fn GetConsoleProcessList(list: [*]u32, count: u32) callconv(.winapi) u32;

/// Retrieves the window handle used by the Windows console associated with the calling process.
extern "kernel32" fn GetConsoleWindow() callconv(.winapi) ?*anyopaque;

/// Retrieves a handle to the specified Windows standard input, output, or error device.
extern "kernel32" fn GetStdHandle(std_handle: u32) callconv(.winapi) ?*anyopaque;

/// Performs a shell operation such as opening a URL in the default browser, returning a value above 32 on success.
extern "shell32" fn ShellExecuteA(hwnd: ?*anyopaque, op: ?[*:0]const u8, file: [*c]const u8, args: ?[*:0]const u8, dir: ?[*:0]const u8, show: c_int) callconv(.winapi) ?*anyopaque;

/// Terminates a Windows process by its handle with the given exit code.
extern "kernel32" fn TerminateProcess(process: ?*anyopaque, code: u32) callconv(.winapi) c_int;

/// Displays a modal Windows message box with the specified text, caption, and icon flags.
extern "user32" fn MessageBoxA(hwnd: ?*anyopaque, text: [*:0]const u8, caption: [*:0]const u8, kind: u32) callconv(.winapi) c_int;
