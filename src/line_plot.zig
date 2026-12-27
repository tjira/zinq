//! Plots columns of matrix files as lines over the grid in their first column.

const std = @import("std");

const Allocator = std.mem.Allocator;
const ArrayList = std.ArrayList;

const viewer = @import("cimport.zig").viewer;

const Matrix = @import("tensor.zig").Matrix;

const checkInvalidInput = @import("validation.zig").checkInvalidInput;
const openPlot = @import("viewer.zig").openPlot;
const readMatrix = @import("read_write.zig").readMatrix;

/// Number of lines shown at first when a file is plotted without selected columns, the number of distinct line colors.
const MAX_VISIBLE = 8;

/// Matrix files, their plotted columns, line labels, and axes, where null columns select all columns of all files or of one file.
pub const Options = struct {
    files: []const []const u8,
    columns: ?[]const ?[]const usize = null,
    legends: ?[]const []const u8 = null,
    title: ?[]const u8 = null,
    x: AxisOptions = .{},
    y: AxisOptions = .{},
};

/// Label, limits, and scale of an axis, where missing limits are fitted to the data.
pub const AxisOptions = struct {
    label: ?[]const u8 = null,
    limits: ?[2]f64 = null,
    logarithmic: bool = false,
};

/// Reads the files and shows the selected columns as lines in a window until it is closed.
pub fn run(io: std.Io, opt: Options, gpa: Allocator) !void {
    try checkInvalidInput(opt);

    var arena_state: std.heap.ArenaAllocator = .init(gpa);
    defer arena_state.deinit();

    const arena = arena_state.allocator();

    var lines: ArrayList(viewer.ViewerLine) = .empty;

    for (opt.files, 0..) |path, i| {
        const A = try readMatrix(f64, io, path, arena);

        try appendLines(&lines, path, if (opt.columns) |columns| columns[i] else null, A, arena);
    }

    if (opt.legends) |legends| try applyLegends(lines.items, legends, arena);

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
    });

    if (!opened) {
        std.log.err("PLOT WINDOW IS NOT AVAILABLE OR FAILED TO OPEN", .{});

        return error.ViewerNotOpened;
    }
}

/// Appends the selected columns of a matrix as lines, or all of them with only the first few visible.
fn appendLines(lines: *ArrayList(viewer.ViewerLine), path: []const u8, columns: ?[]const usize, A: Matrix(f64), arena: Allocator) !void {
    if (A.nrow() == 0 or A.ncol() == 0) {
        std.log.err("FILE '{s}' HOLDS NO DATA TO PLOT", .{path});

        return error.InvalidInput;
    }

    const ncol = @max(A.ncol() - 1, 1);

    for (0..if (columns) |selected| selected.len else ncol) |i| {
        const j, const index = .{ if (columns) |selected| selected[i] else i, lines.items.len };

        if (j >= ncol) {
            std.log.err("COLUMN {d} IS NOT AMONG THE {d} PLOTTABLE COLUMNS OF THE '{s}' FILE", .{ j, ncol, path });

            return error.InvalidInput;
        }

        var line = createLine(A, j);

        line.label = try createLabel(arena, "{s}:{d}", .{ std.fs.path.basename(path), j }, index);

        line.hidden = columns == null and index >= MAX_VISIBLE;

        try lines.append(arena, line);
    }
}

/// Replaces the labels of the first lines by the legends.
fn applyLegends(lines: []viewer.ViewerLine, legends: []const []const u8, arena: Allocator) !void {
    if (legends.len > lines.len) {
        std.log.err("NUMBER OF LEGENDS {d} EXCEEDS THE {d} PLOTTED LINES", .{ legends.len, lines.len });

        return error.InvalidInput;
    }

    for (legends, lines[0..legends.len], 0..) |legend, *line, i| line.label = try createLabel(arena, "{s}", .{legend}, i);
}

/// Formats a line label with its index hidden behind '##', so that lines with equal labels stay separate.
fn createLabel(arena: Allocator, comptime fmt: []const u8, args: anytype, index: usize) ![*:0]const u8 {
    return (try std.fmt.allocPrintSentinel(arena, fmt ++ "##{d}", args ++ .{index}, 0)).ptr;
}

/// Views a column counted after the abscissa as a line without a label, or the only column of a matrix over its row index.
fn createLine(A: Matrix(f64), column: usize) viewer.ViewerLine {
    const has_x = A.ncol() > 1;

    return .{
        .x = if (has_x) A.data.ptr else null,
        .y = A.data.ptr + column + @intFromBool(has_x),
        .count = @intCast(A.nrow()),
        .stride = @intCast(A.ncol() * @sizeOf(f64)),
    };
}

/// Copies an optional text into a null-terminated string for the C interface.
fn optionalZ(arena: Allocator, text: ?[]const u8) !?[*:0]const u8 {
    return (try arena.dupeSentinel(u8, text orelse return null, 0)).ptr;
}
