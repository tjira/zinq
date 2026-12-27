//! Plots columns of matrix files as lines over the grid in their first column.

const std = @import("std");

const Allocator = std.mem.Allocator;
const ArrayList = std.ArrayList;

const viewer = @import("cimport.zig").viewer;

const Matrix = @import("tensor.zig").Matrix;

const checkInvalidInput = @import("validation.zig").checkInvalidInput;
const openPlot = @import("viewer.zig").openPlot;
const readMatrix = @import("read_write.zig").readMatrix;

/// Names and 0xRRGGBB values of the line colors on the dark and on the white background.
const COLORS = [_]struct { []const u8, Color }{
    .{ "blue", .{ .dark = 0x338CED, .light = 0x257DE0 } },
    .{ "orange", .{ .dark = 0xE76624, .light = 0xD9581A } },
    .{ "teal", .{ .dark = 0x00A888, .light = 0x009479 } },
    .{ "yellow", .{ .dark = 0xD28E05, .light = 0xB88000 } },
    .{ "pink", .{ .dark = 0xE24D8B, .light = 0xE0538C } },
    .{ "green", .{ .dark = 0x0AAC23, .light = 0x008A17 } },
    .{ "violet", .{ .dark = 0x9887EF, .light = 0x6A4CE2 } },
    .{ "red", .{ .dark = 0xEB6263, .light = 0xDD3B3C } },
    .{ "cyan", .{ .dark = 0x22C3DD, .light = 0x008BA3 } },
    .{ "magenta", .{ .dark = 0xE858E0, .light = 0xC217B8 } },
    .{ "lime", .{ .dark = 0x9BD320, .light = 0x5F9100 } },
    .{ "gold", .{ .dark = 0xF2C530, .light = 0xA88400 } },
    .{ "brown", .{ .dark = 0xB9835A, .light = 0x8B5A2B } },
    .{ "olive", .{ .dark = 0xA3A33A, .light = 0x767600 } },
    .{ "navy", .{ .dark = 0x6F86D6, .light = 0x1F3A93 } },
    .{ "maroon", .{ .dark = 0xC75B73, .light = 0x8E1B3A } },
    .{ "black", .{ .dark = 0xFFFFFF, .light = 0x000000 } },
    .{ "white", .{ .dark = 0xFFFFFF, .light = 0x000000 } },
    .{ "gray", .{ .dark = 0x999999, .light = 0x777777 } },
};

/// Number of leading colors given to the lines in turn, where neighboring ones are distinguishable with color vision deficiency.
const NCYCLE = 8;

/// Width and height of an image in centimeters for every column and row of plots, which fits a column of a typical journal.
const PLOT_SIZE = [2]f64{ 8.5, 6.4 };

/// Largest width and height of an image in centimeters.
pub const MAX_IMAGE_SIZE = 100;

/// Plots filling a grid by rows, its numbers of rows and columns, which is a single row by default, and the common frame rate and image.
pub const Options = struct {
    plots: []const PlotOptions,
    layout: ?[2]usize = null,
    fps: u32 = 60,
    write: Write = .{},
};

/// Matrix files, their plotted columns, and axes, where null columns select all columns of all files or of one file.
/// The number of columns that every file advances by per frame animates it, where files without a positive number stay still.
pub const PlotOptions = struct {
    files: []const []const u8,
    columns: ?[]const ?[]const usize = null,
    animate: ?[]const usize = null,
    alphas: ?[]const ?f64 = null,
    colors: ?[]const ?[]const u8 = null,
    legends: ?[]const ?[]const u8 = null,
    markers: ?[]const ?Marker = null,
    offsets: ?[]const ?f64 = null,
    scales: ?[]const ?f64 = null,
    styles: ?[]const ?Style = null,
    widths: ?[]const ?f64 = null,
    title: ?[]const u8 = null,
    x: AxisOptions = .{},
    y: AxisOptions = .{},
};

/// Shape drawn at the points of a line, listed in the order of ImPlot after none.
pub const Marker = enum { none, circle, square, diamond, up, down, left, right, cross, plus, asterisk };

/// Pattern of a line, listed in the order of the viewer.
pub const Style = enum { solid, dashed, dotted, dashdot };

/// Path of a PNG image, which is saved instead of showing the window, its size in centimeters, resolution, and theme.
/// The size is a multiple of the size of a single plot by default.
pub const Write = struct {
    image: ?[]const u8 = null,
    size: ?[2]f64 = null,
    dpi: f64 = 600,
    theme: Theme = .light,
};

/// Background of an image, white for print or dark as in the window.
pub const Theme = enum { light, dark };

/// Label, limits, and scale of an axis, where missing limits are fitted to the data.
pub const AxisOptions = struct {
    label: ?[]const u8 = null,
    limits: ?[2]f64 = null,
    logarithmic: bool = false,
};

/// Color of a line as 0xRRGGBB on the dark and on the white background.
const Color = struct {
    dark: u32,
    light: u32,
};

/// Returns a color given by its name or by six hexadecimal digits, which hold for both backgrounds, or null when it is neither.
pub fn parseColor(text: []const u8) ?Color {
    for (COLORS) |color| if (std.mem.eql(u8, text, color[0])) return color[1];

    const digits = if (std.mem.startsWith(u8, text, "#")) text[1..] else text;

    if (digits.len != 6 or std.mem.indexOfNone(u8, digits, "0123456789abcdefABCDEF") != null) return null;

    const value = std.fmt.parseInt(u32, digits, 16) catch return null;

    return .{ .dark = value, .light = value };
}

/// Reads the files and saves the plots of the selected columns in an image or shows them in a window until it is closed.
pub fn run(io: std.Io, opt: Options, gpa: Allocator) !void {
    try checkInvalidInput(opt);

    var arena_state: std.heap.ArenaAllocator = .init(gpa);
    defer arena_state.deinit();

    const arena = arena_state.allocator();

    var matrices: ArrayList(Matrix(f64)) = .empty;
    defer for (matrices.items) |*A| A.deinit(gpa);

    const plots = try arena.alloc(viewer.ViewerPlot, opt.plots.len);

    for (opt.plots, plots) |*options, *plot| plot.* = try createPlot(io, options, &matrices, arena, gpa);

    const nrow, const ncol = opt.layout orelse .{ 1, plots.len };

    const size = opt.write.size orelse .{ PLOT_SIZE[0] * @as(f64, @floatFromInt(ncol)), PLOT_SIZE[1] * @as(f64, @floatFromInt(nrow)) };

    const opened = openPlot(.{
        .plots = plots.ptr,
        .nplot = plots.len,
        .nrow = @intCast(nrow),
        .ncol = @intCast(ncol),
        .fps = @floatFromInt(opt.fps),
        .image = .{
            .path = try optionalZ(arena, opt.write.image),
            .width = @min(size[0], MAX_IMAGE_SIZE),
            .height = @min(size[1], MAX_IMAGE_SIZE),
            .dpi = opt.write.dpi,
            .dark = opt.write.theme == .dark,
        },
    });

    if (!opened) {
        if (opt.write.image) |path| {
            std.log.err("PLOT COULD NOT BE SAVED TO THE '{s}' FILE", .{path});

            return error.PlotNotSaved;
        }

        std.log.err("PLOT WINDOW IS NOT AVAILABLE OR FAILED TO OPEN", .{});

        return error.ViewerNotOpened;
    }
}

/// Reads the files of one plot into the list of matrices, which own the plotted numbers, and views their selected columns as lines.
fn createPlot(io: std.Io, opt: *const PlotOptions, matrices: *ArrayList(Matrix(f64)), arena: Allocator, gpa: Allocator) !viewer.ViewerPlot {
    var lines: ArrayList(viewer.ViewerLine) = .empty;

    for (opt.files, 0..) |path, i| {
        try matrices.ensureUnusedCapacity(arena, 1);

        matrices.appendAssumeCapacity(try readMatrix(f64, io, path, gpa));

        const columns = if (opt.columns) |columns| columns[i] else null;

        const step = if (opt.animate) |steps| (if (i < steps.len) steps[i] else 0) else 0;

        try appendLines(&lines, path, columns, step, matrices.items[matrices.items.len - 1], arena);
    }

    try applyLineOptions(lines.items, opt.*, arena);

    if (opt.x.logarithmic and opt.x.limits == null) try checkLogarithmic(lines.items, .x);
    if (opt.y.logarithmic and opt.y.limits == null) try checkLogarithmic(lines.items, .y);

    return .{
        .title = try optionalZ(arena, opt.title),
        .xlabel = try optionalZ(arena, opt.x.label),
        .ylabel = try optionalZ(arena, opt.y.label),
        .xlim = if (opt.x.limits) |*limits| limits else null,
        .ylim = if (opt.y.limits) |*limits| limits else null,
        .xlog = opt.x.logarithmic,
        .ylog = opt.y.logarithmic,
        .lines = lines.items.ptr,
        .nline = lines.items.len,
    };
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

        line.label = (try std.fmt.allocPrintSentinel(arena, "{s}:{d}", .{ std.fs.path.basename(path), j }, 0)).ptr;

        line.hidden = columns == null and index >= NCYCLE;

        try lines.append(arena, line);
    }
}

/// Sets the label, position, and style of every line, keeping the defaults for the lines without a value.
fn applyLineOptions(lines: []viewer.ViewerLine, opt: PlotOptions, arena: Allocator) !void {
    inline for (.{ "alphas", "colors", "legends", "markers", "offsets", "scales", "styles", "widths" }) |field| {
        const count = if (@field(opt, field)) |values| values.len else 0;

        if (count > lines.len) {
            var name: [field.len]u8 = undefined;

            std.log.err("NUMBER OF {s} {d} EXCEEDS THE {d} PLOTTED LINES", .{ std.ascii.upperString(&name, field), count, lines.len });

            return error.InvalidInput;
        }
    }

    for (lines, 0..) |*line, i| {
        if (lineValue(opt.legends, i)) |legend| line.label = (try optionalZ(arena, legend)).?;

        line.scale, line.offset = .{ lineValue(opt.scales, i) orelse 1, lineValue(opt.offsets, i) orelse 0 };

        line.width, line.alpha = .{ lineValue(opt.widths, i) orelse 2, lineValue(opt.alphas, i) orelse 1 };

        line.marker = @backingInt(lineValue(opt.markers, i) orelse .none);

        line.style = @backingInt(lineValue(opt.styles, i) orelse .solid);

        const color = if (lineValue(opt.colors, i)) |text| parseColor(text).? else COLORS[i % NCYCLE][1];

        line.color, line.print_color = .{ color.dark, color.light };
    }
}

/// Returns the value of a line in an optional list, or null when the list or the value is missing.
fn lineValue(values: anytype, index: usize) std.meta.Child(std.meta.Child(@TypeOf(values))) {
    const list = values orelse return null;

    return if (index < list.len) list[index] else null;
}

/// Reports an error if no visible line has a positive coordinate, which a fitted logarithmic axis requires.
fn checkLogarithmic(lines: []const viewer.ViewerLine, axis: enum { x, y }) !void {
    for (lines) |line| if (!line.hidden) for (0..@intCast(line.count)) |i| for (0..if (axis == .x) 1 else @intCast(line.nframe)) |frame| {
        const row = i * @as(usize, @intCast(line.stride)) / @sizeOf(f64);

        const column = frame * @as(usize, @intCast(line.frame_stride)) / @sizeOf(f64);

        const x = if (line.x == null) @as(f64, @floatFromInt(i)) else line.x[row];

        const value = if (axis == .x) x else line.scale * line.y[row + column] + line.offset;

        if (value > 0 and std.math.isFinite(value)) return;
    };

    std.log.err("LOGARITHMIC AXIS '{s}' REQUIRES AT LEAST ONE POSITIVE VALUE OR ITS LIMITS", .{@tagName(axis)});

    return error.InvalidInput;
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
