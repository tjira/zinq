//! Plots columns of matrix files as lines over the grid in their first column.

const std = @import("std");

const Allocator = std.mem.Allocator;
const ArrayList = std.ArrayList;

const viewer = @import("cimport.zig").viewer;

const ZinqOptions = @import("main.zig").Options;
const FileOutput = @import("read_write.zig").FileOutput;
const Matrix = @import("tensor.zig").Matrix;

const captureLog = @import("viewer.zig").captureLog;
const checkInvalidInput = @import("validation.zig").checkInvalidInput;
const openPlot = @import("viewer.zig").openPlot;
const parse = @import("main.zig").parse;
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

/// Reader and writer of the files of the window, whose lines point to the matrices of all opened files in the arena.
const Session = struct {
    io: std.Io,

    arena: Allocator,

    /// Reads the files of the options into a figure, whose default colors continue after the given number of lines.
    fn load(self: *Session, opt: Options, nline: usize) !viewer.ViewerFigure {
        try checkInvalidInput(opt);

        const plots = try self.arena.alloc(viewer.ViewerPlot, opt.plots.len);

        for (opt.plots, plots) |*options, *plot| plot.* = try createPlot(self.io, options, nline, self.arena);

        var figure = try createFigure(opt, plots, self.arena);

        figure.ctx, figure.open_file, figure.save_input = .{ self, openFile, saveInput };

        return figure;
    }

    /// Reads the plots of an input file, which replace the options, or the lines of a matrix file.
    fn open(self: *Session, path: []const u8, is_input: bool, nline: usize) !viewer.ViewerFigure {
        if (!is_input) return self.load(.{ .plots = &.{.{ .files = &.{path} }} }, nline);

        return self.load(try readInput(self.io, path, self.arena), 0);
    }

    /// Opens a file and returns whether it succeeded, writing the name of an error that was not explained by a message.
    fn tryOpen(self: *Session, path: []const u8, is_input: bool, nline: usize, figure: *viewer.ViewerFigure, writer: *std.Io.Writer) bool {
        figure.* = self.open(path, is_input, nline) catch |err| {
            if (writer.end == 0) writer.writeAll(@errorName(err)) catch {};

            return false;
        };

        return true;
    }

    /// Writes the figure as it is shown to an input file without the missing options.
    fn save(self: *Session, figure: viewer.ViewerFigure, path: []const u8) !void {
        const plots = try self.arena.alloc(PlotOptions, figure.nplot);

        for (plots, figure.plots[0..plots.len]) |*plot, shown| plot.* = try describePlot(shown, self.arena);

        const image = figure.image;

        const opt: Options = .{
            .plots = plots,
            .layout = .{ @intCast(figure.nrow), @intCast(figure.ncol) },
            .fps = @trunc(figure.fps),
            .write = .{
                .size = if (image.fixed_size) .{ image.width, image.height } else null,
                .dpi = image.dpi,
                .theme = if (image.dark) .dark else .light,
            },
        };

        const input = .{ .zinq = .{.{ .line_plot = opt }} };

        var output: FileOutput = undefined;

        try output.open(self.io, path);
        defer output.close();

        const format: std.json.Stringify.Options = .{ .whitespace = .indent_4, .emit_null_optional_fields = false };

        try output.writer.interface.print("{f}\n", .{std.json.fmt(input, format)});

        try output.writer.interface.flush();
    }

    /// C callback opening a file and writing the first error message into a buffer.
    fn openFile(ctx: ?*anyopaque, path: [*c]const u8, is_input: bool, nline: usize, figure: [*c]viewer.ViewerFigure, err: [*c]u8, len: usize) callconv(.c) bool {
        const self: *Session = @ptrCast(@alignCast(ctx.?));

        return captureLog(err, len, tryOpen, .{ self, std.mem.span(path), is_input, nline, @as(*viewer.ViewerFigure, figure) });
    }

    /// C callback writing an input file and returning whether it succeeded.
    fn saveInput(ctx: ?*anyopaque, figure: [*c]const viewer.ViewerFigure, path: [*c]const u8) callconv(.c) bool {
        const self: *Session = @ptrCast(@alignCast(ctx.?));

        self.save(figure.*, std.mem.span(path)) catch return false;

        return true;
    }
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
    var arena_state: std.heap.ArenaAllocator = .init(gpa);
    defer arena_state.deinit();

    var session: Session = .{ .io = io, .arena = arena_state.allocator() };

    const figure = try session.load(opt, 0);

    if (!openPlot(&figure)) {
        if (opt.write.image) |path| {
            std.log.err("PLOT COULD NOT BE SAVED TO THE '{s}' FILE", .{path});

            return error.PlotNotSaved;
        }

        std.log.err("PLOT WINDOW IS NOT AVAILABLE OR FAILED TO OPEN", .{});

        return error.ViewerNotOpened;
    }
}

/// Returns the options of the first line plot in an input file, whose image is not saved because they are shown in the window.
fn readInput(io: std.Io, path: []const u8, arena: Allocator) !Options {
    const input = try parse(ZinqOptions, io, path, arena) orelse {
        std.log.err("INPUT FILE '{s}' DOES NOT EXIST", .{path});

        return error.FileNotFound;
    };

    for (input.value.zinq) |target| if (target == .line_plot) {
        var opt = target.line_plot;

        opt.write.image = null;

        return opt;
    };

    std.log.err("INPUT FILE '{s}' CONTAINS NO LINE PLOT", .{path});

    return error.InvalidInput;
}

/// Arranges the plots in a grid with a common frame rate and image, whose size is a multiple of that of a single plot by default.
fn createFigure(opt: Options, plots: []const viewer.ViewerPlot, arena: Allocator) !viewer.ViewerFigure {
    const nrow, const ncol = opt.layout orelse .{ 1, plots.len };

    const size = opt.write.size orelse .{ PLOT_SIZE[0] * @as(f64, @floatFromInt(ncol)), PLOT_SIZE[1] * @as(f64, @floatFromInt(nrow)) };

    return .{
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
            .fixed_size = opt.write.size != null,
        },
    };
}

/// Reads the files of one plot after the given number of lines and views the selected columns of their matrices as lines.
fn createPlot(io: std.Io, opt: *const PlotOptions, nline: usize, arena: Allocator) !viewer.ViewerPlot {
    var lines: ArrayList(viewer.ViewerLine) = .empty;

    for (opt.files, 0..) |path, i| {
        const A = try readMatrix(f64, io, path, arena);

        const columns = if (opt.columns) |columns| columns[i] else null;

        const step = if (opt.animate) |steps| (if (i < steps.len) steps[i] else 0) else 0;

        try appendLines(&lines, path, columns, step, nline, A, arena);
    }

    try applyLineOptions(lines.items, opt.*, nline, arena);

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

/// Appends the selected columns of a matrix as lines, or all of the first frame with only the first few lines of a plot visible.
fn appendLines(lines: *ArrayList(viewer.ViewerLine), path: []const u8, columns: ?[]const usize, step: usize, nline: usize, A: Matrix(f64), arena: Allocator) !void {
    if (A.nrow() == 0 or A.ncol() == 0) {
        std.log.err("FILE '{s}' HOLDS NO DATA TO PLOT", .{path});

        return error.InvalidInput;
    }

    const ncol, const file = .{ @max(A.ncol() - 1, 1), try optionalZ(arena, path) };

    if (step > ncol) {
        std.log.err("ANIMATION BY {d} COLUMNS EXCEEDS THE {d} PLOTTABLE COLUMNS OF THE '{s}' FILE", .{ step, ncol, path });

        return error.InvalidInput;
    }

    for (0..if (columns) |selected| selected.len else if (step > 0) step else ncol) |i| {
        const j, const index = .{ if (columns) |selected| selected[i] else i, nline + lines.items.len };

        if (j >= ncol) {
            std.log.err("COLUMN {d} IS NOT AMONG THE {d} PLOTTABLE COLUMNS OF THE '{s}' FILE", .{ j, ncol, path });

            return error.InvalidInput;
        }

        var line = createLine(A, j);

        if (step > 0) line.nframe, line.frame_stride = .{ @intCast((ncol - 1 - j) / step + 1), @intCast(step * @sizeOf(f64)) };

        line.label = (try std.fmt.allocPrintSentinel(arena, "{s}:{d}", .{ std.fs.path.basename(path), j }, 0)).ptr;

        line.path, line.hidden = .{ file.?, columns == null and index >= NCYCLE };

        try lines.append(arena, line);
    }
}

/// Sets the label, position, and style of every line, keeping the defaults for the lines without a value.
fn applyLineOptions(lines: []viewer.ViewerLine, opt: PlotOptions, nline: usize, arena: Allocator) !void {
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

        const color = if (lineValue(opt.colors, i)) |text| parseColor(text).? else COLORS[(nline + i) % NCYCLE][1];

        line.color, line.print_color = .{ color.dark, color.light };
    }
}

/// Returns the options that show a plot as it was changed in the window, with its visible lines or all of them if none is visible.
fn describePlot(plot: viewer.ViewerPlot, arena: Allocator) !PlotOptions {
    var lines: ArrayList(viewer.ViewerLine) = .empty;

    for (plot.lines[0..plot.nline]) |line| if (!line.hidden) try lines.append(arena, line);

    if (lines.items.len == 0) try lines.appendSlice(arena, plot.lines[0..plot.nline]);

    var files: ArrayList([]const u8), var columns: ArrayList(?[]const usize) = .{ .empty, .empty };

    var steps: ArrayList(usize), var start: usize = .{ .empty, 0 };

    const selected = try arena.alloc(usize, lines.items.len);

    for (lines.items, selected, 1..) |line, *column, end| {
        column.* = @intCast(line.column);

        if (end < lines.items.len and lines.items[end].path == line.path and lines.items[end].frame_stride == line.frame_stride) continue;

        try files.append(arena, std.mem.span(line.path));
        try columns.append(arena, selected[start..end]);
        try steps.append(arena, @as(usize, @intCast(line.frame_stride)) / @sizeOf(f64));

        start = end;
    }

    const colors, const legends = .{ try arena.alloc(?[]const u8, lines.items.len), try arena.alloc(?[]const u8, lines.items.len) };

    for (lines.items, colors, legends) |line, *color, *legend| {
        color.* = try formatColor(.{ .dark = line.color, .light = line.print_color }, arena);

        legend.* = std.mem.span(line.label);
    }

    return .{
        .files = files.items,
        .columns = columns.items,
        .animate = if (std.mem.allEqual(usize, steps.items, 0)) null else steps.items,
        .alphas = try collectValues(f64, lines.items, "alpha", 1, arena),
        .colors = colors,
        .legends = legends,
        .markers = try collectValues(Marker, lines.items, "marker", .none, arena),
        .offsets = try collectValues(f64, lines.items, "offset", 0, arena),
        .scales = try collectValues(f64, lines.items, "scale", 1, arena),
        .styles = try collectValues(Style, lines.items, "style", .solid, arena),
        .widths = try collectValues(f64, lines.items, "width", 2, arena),
        .title = describeLabel(plot.title),
        .x = .{ .label = describeLabel(plot.xlabel), .limits = plot.xlim[0..2].*, .logarithmic = plot.xlog },
        .y = .{ .label = describeLabel(plot.ylabel), .limits = plot.ylim[0..2].*, .logarithmic = plot.ylog },
    };
}

/// Returns a label of the plot, or null when it is empty.
fn describeLabel(label: [*c]const u8) ?[]const u8 {
    const text = std.mem.span(label);

    return if (text.len > 0) text else null;
}

/// Collects a property of the lines into a list of options, or returns null when all lines have the default value.
fn collectValues(comptime T: type, lines: []const viewer.ViewerLine, comptime field: []const u8, default: T, arena: Allocator) !?[]const ?T {
    const values, var is_default = .{ try arena.alloc(?T, lines.len), true };

    for (lines, values) |line, *value| {
        const number = if (T == f64) @field(line, field) else @as(T, @fromBackingInt(@intCast(@field(line, field))));

        value.*, is_default = .{ number, is_default and number == default };
    }

    return if (is_default) null else values;
}

/// Returns the name of a color, or its hexadecimal digits when it has none.
fn formatColor(color: Color, arena: Allocator) ![]const u8 {
    for (COLORS) |named| if (std.meta.eql(named[1], color)) return named[0];

    return try std.fmt.allocPrint(arena, "{x:0>6}", .{color.light});
}

/// Returns the value of a line in an optional list, or null when the list or the value is missing.
fn lineValue(values: anytype, index: usize) std.meta.Child(std.meta.Child(@TypeOf(values))) {
    const list = values orelse return null;

    return if (index < list.len) list[index] else null;
}

/// Reports an error if no visible line of a plot with any lines has a positive coordinate, which a fitted logarithmic axis requires.
fn checkLogarithmic(lines: []const viewer.ViewerLine, axis: enum { x, y }) !void {
    if (lines.len == 0) return;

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
        .column = @intCast(column),
    };
}

/// Copies an optional text into a null-terminated string for the C interface.
fn optionalZ(arena: Allocator, text: ?[]const u8) !?[*:0]const u8 {
    return (try arena.dupeSentinel(u8, text orelse return null, 0)).ptr;
}
