//! Plots columns of matrix files as lines over the grid in their first column.

const std = @import("std");

const Allocator = std.mem.Allocator;
const ArrayList = std.ArrayList;

const viewer = @import("cimport.zig").viewer;

const Matrix = @import("tensor.zig").Matrix;

const checkInvalidInput = @import("validation.zig").checkInvalidInput;
const openPlot = @import("viewer.zig").openPlot;
const readMatrix = @import("read_write.zig").readMatrix;

/// Names and 0xRRGGBB values of the line colors, where neighboring ones are distinguishable with color vision deficiency.
const COLORS = [_]struct { []const u8, u32 }{
    .{ "blue", 0x338CED },
    .{ "orange", 0xE76624 },
    .{ "teal", 0x00A888 },
    .{ "yellow", 0xD28E05 },
    .{ "pink", 0xE24D8B },
    .{ "green", 0x0AAC23 },
    .{ "violet", 0x9887EF },
    .{ "red", 0xEB6263 },
    .{ "white", 0xFFFFFF },
    .{ "gray", 0x999999 },
};

/// Number of leading colors given to the lines in turn, which is also the number of lines visible at first without selected columns.
const NCYCLE = 8;

/// Matrix files, their plotted columns, and axes, where null columns select all columns of all files or of one file.
/// The options from alphas to widths belong to the lines in the order of the files and columns, null or omitted ones keep the defaults.
pub const Options = struct {
    files: []const []const u8,
    columns: ?[]const ?[]const usize = null,
    animation: ?AnimationOptions = null,
    alphas: ?[]const ?f64 = null,
    colors: ?[]const ?[]const u8 = null,
    legends: ?[]const ?[]const u8 = null,
    markers: ?[]const ?Marker = null,
    offsets: ?[]const ?f64 = null,
    scales: ?[]const ?f64 = null,
    widths: ?[]const ?f64 = null,
    title: ?[]const u8 = null,
    x: AxisOptions = .{},
    y: AxisOptions = .{},
};

/// Shape drawn at the points of a line, listed in the order of ImPlot after none.
pub const Marker = enum { none, circle, square, diamond, up, down, left, right, cross, plus, asterisk };

/// Number of columns that every file advances by per frame, where files without a positive number stay still, and the frame rate.
pub const AnimationOptions = struct {
    columns: []const usize,
    fps: u32 = 60,
};

/// Label, limits, and scale of an axis, where missing limits are fitted to the data.
pub const AxisOptions = struct {
    label: ?[]const u8 = null,
    limits: ?[2]f64 = null,
    logarithmic: bool = false,
};

/// Returns the 0xRRGGBB value of a color given by its name or by six hexadecimal digits, or null when it is neither.
pub fn parseColor(text: []const u8) ?u32 {
    for (COLORS) |color| if (std.mem.eql(u8, text, color[0])) return color[1];

    const digits = if (std.mem.startsWith(u8, text, "#")) text[1..] else text;

    if (digits.len != 6 or std.mem.indexOfNone(u8, digits, "0123456789abcdefABCDEF") != null) return null;

    return std.fmt.parseInt(u32, digits, 16) catch null;
}

/// Reads the files and shows the selected columns as lines in a window until it is closed.
pub fn run(io: std.Io, opt: Options, gpa: Allocator) !void {
    try checkInvalidInput(opt);

    var arena_state: std.heap.ArenaAllocator = .init(gpa);
    defer arena_state.deinit();

    const arena = arena_state.allocator();

    var matrices: ArrayList(Matrix(f64)) = try .initCapacity(arena, opt.files.len);
    defer for (matrices.items) |*A| A.deinit(gpa);

    var lines: ArrayList(viewer.ViewerLine) = .empty;

    for (opt.files, 0..) |path, i| {
        matrices.appendAssumeCapacity(try readMatrix(f64, io, path, gpa));

        const columns = if (opt.columns) |columns| columns[i] else null;

        const step = if (opt.animation) |animation| (if (i < animation.columns.len) animation.columns[i] else 0) else 0;

        try appendLines(&lines, path, columns, step, matrices.items[i], arena);
    }

    try applyLineOptions(lines.items, opt, arena);

    const opened = openPlot(.{
        .title = try optionalZ(arena, opt.title),
        .xlabel = try optionalZ(arena, opt.x.label),
        .ylabel = try optionalZ(arena, opt.y.label),
        .xlim = if (opt.x.limits) |*limits| limits else null,
        .ylim = if (opt.y.limits) |*limits| limits else null,
        .xlog = opt.x.logarithmic,
        .ylog = opt.y.logarithmic,
        .lines = lines.items.ptr,
        .nline = lines.items.len,
        .fps = if (opt.animation) |animation| @floatFromInt(animation.fps) else 0,
    });

    if (!opened) {
        std.log.err("PLOT WINDOW IS NOT AVAILABLE OR FAILED TO OPEN", .{});

        return error.ViewerNotOpened;
    }
}

/// Appends the selected columns of a matrix as lines, or all of the first frame with only the first few visible.
fn appendLines(lines: *ArrayList(viewer.ViewerLine), path: []const u8, columns: ?[]const usize, step: usize, A: Matrix(f64), arena: Allocator) !void {
    if (A.nrow() == 0 or A.ncol() == 0) {
        std.log.err("FILE '{s}' HOLDS NO DATA TO PLOT", .{path});

        return error.InvalidInput;
    }

    const ncol = @max(A.ncol() - 1, 1);

    if (step > ncol) {
        std.log.err("ANIMATION BY {d} COLUMNS EXCEEDS THE {d} PLOTTABLE COLUMNS OF THE '{s}' FILE", .{ step, ncol, path });

        return error.InvalidInput;
    }

    for (0..if (columns) |selected| selected.len else if (step > 0) step else ncol) |i| {
        const j, const index = .{ if (columns) |selected| selected[i] else i, lines.items.len };

        if (j >= ncol) {
            std.log.err("COLUMN {d} IS NOT AMONG THE {d} PLOTTABLE COLUMNS OF THE '{s}' FILE", .{ j, ncol, path });

            return error.InvalidInput;
        }

        var line = createLine(A, j);

        if (step > 0) line.nframe, line.frame_stride = .{ @intCast((ncol - 1 - j) / step + 1), @intCast(step * @sizeOf(f64)) };

        line.label = try createLabel(arena, "{s}:{d}", .{ std.fs.path.basename(path), j }, index);

        line.hidden = columns == null and index >= NCYCLE;

        try lines.append(arena, line);
    }
}

/// Sets the label, position, and style of every line, keeping the defaults for the lines without a value.
fn applyLineOptions(lines: []viewer.ViewerLine, opt: Options, arena: Allocator) !void {
    inline for (.{ "alphas", "colors", "legends", "markers", "offsets", "scales", "widths" }) |field| {
        const count = if (@field(opt, field)) |values| values.len else 0;

        if (count > lines.len) {
            var name: [field.len]u8 = undefined;

            std.log.err("NUMBER OF {s} {d} EXCEEDS THE {d} PLOTTED LINES", .{ std.ascii.upperString(&name, field), count, lines.len });

            return error.InvalidInput;
        }
    }

    for (lines, 0..) |*line, i| {
        if (lineValue(opt.legends, i)) |legend| line.label = try createLabel(arena, "{s}", .{legend}, i);

        line.scale, line.offset = .{ lineValue(opt.scales, i) orelse 1, lineValue(opt.offsets, i) orelse 0 };

        line.width, line.alpha = .{ lineValue(opt.widths, i) orelse 2, lineValue(opt.alphas, i) orelse 1 };

        line.marker = @backingInt(lineValue(opt.markers, i) orelse .none);

        line.color = if (lineValue(opt.colors, i)) |color| parseColor(color).? else COLORS[i % NCYCLE][1];
    }
}

/// Returns the value of a line in an optional list, or null when the list or the value is missing.
fn lineValue(values: anytype, index: usize) std.meta.Child(std.meta.Child(@TypeOf(values))) {
    const list = values orelse return null;

    return if (index < list.len) list[index] else null;
}

/// Formats a line label with its index hidden behind '##', so that lines with equal labels stay separate.
fn createLabel(arena: Allocator, comptime fmt: []const u8, args: anytype, index: usize) ![*:0]const u8 {
    return (try std.fmt.allocPrintSentinel(arena, fmt ++ "##{d}", args ++ .{index}, 0)).ptr;
}

/// Views a column counted after the abscissa as an unlabeled and unstyled line, or the only column of a matrix over its row index.
fn createLine(A: Matrix(f64), column: usize) viewer.ViewerLine {
    const has_x = A.ncol() > 1;

    return .{
        .x = if (has_x) A.data.ptr else null,
        .y = A.data.ptr + column + @intFromBool(has_x),
        .count = @intCast(A.nrow()),
        .stride = @intCast(A.ncol() * @sizeOf(f64)),
        .nframe = 1,
    };
}

/// Copies an optional text into a null-terminated string for the C interface.
fn optionalZ(arena: Allocator, text: ?[]const u8) !?[*:0]const u8 {
    return (try arena.dupeSentinel(u8, text orelse return null, 0)).ptr;
}
