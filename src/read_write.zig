//! Utility functions for reading and writing matrix and tensor data, formatted printing, and molecular coordinates.

const std = @import("std");

const Matrix = @import("tensor.zig").Matrix;
const Tensor = @import("tensor.zig").Tensor;

const getSymbol = @import("constants.zig").getSymbol;
const isComplex = @import("value.zig").isComplex;
const primType = @import("value.zig").primType;

const A2BOHR = @import("constants.zig").A2BOHR;
const AMU2AU = @import("constants.zig").AMU2AU;
const AU2FS = @import("constants.zig").AU2FS;

/// Thread-local writer holding the last logged error, so that it is printed with the name of the error or shown in the viewer.
pub threadlocal var log_capture: ?*std.Io.Writer = null;

/// Physical quantity stored in an XYZ block, selecting the conversion from atomic units to output units.
pub const XyzQuantity = enum {
    momentum,
    position,

    /// Returns the factor converting Bohr to Å or a.u. momentum to amu Å/fs.
    fn factor(self: @This()) f64 {
        return switch (self) {
            .position => 1.0 / A2BOHR,
            .momentum => 1.0 / (AMU2AU * A2BOHR * AU2FS),
        };
    }
};

/// Buffered output file owning its handle and an 8 KiB write buffer, opened in place because the writer points into the buffer.
pub const FileOutput = struct {
    file: std.Io.File,

    io: std.Io,

    buffer: [8192]u8,

    writer: std.Io.File.Writer,

    /// Creates or truncates the file at path and binds the buffered writer to this instance.
    pub fn open(self: *@This(), io: std.Io, path: []const u8) !void {
        self.file, self.io = .{ try createFile(io, path), io };

        self.writer = self.file.writer(io, &self.buffer);
    }

    /// Closes the file handle; callers flush the writer before closing.
    pub fn close(self: *@This()) void {
        self.file.close(self.io);
    }
};

/// Wall-clock section timer that prints labelled elapsed times only when logging is enabled.
pub const Stopwatch = struct {
    io: std.Io,

    log: bool,

    start: std.Io.Timestamp,

    /// Starts a stopwatch bound to the output stream and logging flag.
    pub fn init(io: std.Io, log: bool) @This() {
        return .{ .io = io, .log = log, .start = std.Io.Timestamp.now(io, .real) };
    }

    /// Prints a section label and restarts the timer.
    pub fn begin(self: *@This(), comptime label: []const u8) !void {
        if (self.log) try printf(self.io, label, .{});

        self.start = std.Io.Timestamp.now(self.io, .real);
    }

    /// Prints the time elapsed since the last restart and a newline.
    pub fn end(self: *@This()) !void {
        if (self.log) try printf(self.io, "{f}\n", .{self.start.untilNow(self.io, .real)});
    }

    /// Prints a label followed by the time elapsed since the last restart and restarts the timer.
    pub fn lap(self: *@This(), comptime label: []const u8) !void {
        if (self.log) try printf(self.io, label ++ "{f}\n", .{self.start.untilNow(self.io, .real)});

        self.start = std.Io.Timestamp.now(self.io, .real);
    }

    /// Restarts the timer without printing.
    pub fn reset(self: *@This()) void {
        self.start = std.Io.Timestamp.now(self.io, .real);
    }
};

/// Returns an owned trajectory output path, zero-padded with the 1-based trajectory index when ntraj > 1.
pub fn getTrajectoryPath(path: []const u8, i: usize, ntraj: usize, gpa: std.mem.Allocator) ![]const u8 {
    if (ntraj <= 1) return try gpa.dupe(u8, path);

    const width = std.math.log10_int(ntraj) + 1;

    var num_buf: [32]u8 = undefined;

    const len = std.fmt.printInt(&num_buf, i + 1, 10, .lower, .{ .width = width, .fill = '0' });

    return try suffixPath(gpa, path, "{s}", .{num_buf[0..len]});
}

/// Creates or truncates a file, explaining a failure by its path.
pub fn createFile(io: std.Io, path: []const u8) !std.Io.File {
    return std.Io.Dir.cwd().createFile(io, path, .{}) catch |err| {
        std.log.err("FILE '{s}' COULD NOT BE CREATED", .{path});

        return err;
    };
}

/// Returns an owned copy of a path with a formatted tag inserted between the file stem and its extension.
pub fn suffixPath(gpa: std.mem.Allocator, path: []const u8, comptime fmt: []const u8, args: anytype) ![]const u8 {
    const ext = std.fs.path.extension(path);

    return try std.fmt.allocPrint(gpa, "{s}_" ++ fmt ++ "{s}", .{path[0 .. path.len - ext.len]} ++ args ++ .{ext});
}

/// Formats an elapsed wall-clock duration into a caller buffer for fixed-width iteration logs without a heap allocation.
pub fn formatElapsed(buf: []u8, elapsed: anytype) []const u8 {
    return std.fmt.bufPrint(buf, "{f}", .{elapsed}) catch buf[0..0];
}

/// Parses a JSON text whose strings the result may reference, storing the line and column reached when the text is invalid.
pub fn parseJson(comptime T: type, gpa: std.mem.Allocator, text: []const u8, position: *[2]u64) !std.json.Parsed(T) {
    var scanner = std.json.Scanner.initCompleteInput(gpa, text);
    defer scanner.deinit();

    var diagnostics: std.json.Diagnostics = .{};

    scanner.enableDiagnostics(&diagnostics);

    errdefer position.* = .{ diagnostics.getLine(), diagnostics.getColumn() };

    return try std.json.parseFromTokenSource(T, gpa, &scanner, .{});
}

/// Holds a logged error in the thread-local writer when one is installed and prints all other messages immediately.
pub fn logMessage(comptime level: std.log.Level, comptime scope: @EnumLiteral(), comptime format: []const u8, args: anytype) void {
    if (level != .err) return std.log.defaultLog(level, scope, format, args);

    const writer = log_capture orelse return std.debug.print("\n" ++ format ++ "\n", args);

    writer.end = 0;

    writer.print(format, args) catch {};
}

/// Formats and prints a string to standard output, flushing the writer buffer.
pub fn printf(io: std.Io, comptime format: []const u8, args: anytype) !void {
    var buffer: [4096]u8 = undefined;
    var writer = std.Io.File.stdout().writerStreaming(io, &buffer);

    try writer.interface.print(format, args);

    try writer.interface.flush();
}

/// Prints at most limit values in brackets with the given field width, marking omitted trailing values by an ellipsis.
pub fn printBracketed(comptime T: type, io: std.Io, values: []const T, width: usize, limit: usize) !void {
    try printf(io, "[", .{});

    for (values[0..@min(values.len, limit)], 0..) |x, j| {
        try printf(io, "{[0]d:[1].4}{[2]s}", .{ x, width, if (j == values.len - 1) "" else ", " });
    }

    try printf(io, "{s}] ", .{if (values.len > limit) "..." else ""});
}

/// Formats and prints atomic symbols and 3D nuclear coordinates in angstroms to standard output.
pub fn printGeometry(comptime T: type, io: std.Io, atoms: []const i32, coors: []const T, title: []const u8) !void {
    var buffer: [4096]u8 = undefined;

    var writer = std.Io.File.stdout().writerStreaming(io, &buffer);

    try writer.interface.print("\n{s}\n", .{title});

    try writeXyzAtoms(T, &writer.interface, atoms, coors, .position);

    try writer.interface.flush();
}

/// Prints a real or complex matrix with its dimensions to standard output.
pub fn printMatrix(comptime T: type, io: std.Io, A: Matrix(T)) !void {
    try printTensor(T, 2, io, A.asTensor());
}

/// Prints a multi-dimensional real or complex tensor with its dimensions to standard output.
pub fn printTensor(comptime T: type, comptime N: usize, io: std.Io, A: Tensor(T, N)) !void {
    var buffer: [8192]u8 = undefined;

    var writer = std.Io.File.stdout().writerStreaming(io, &buffer);

    try writeTensorTo(T, N, &writer.interface, A);
}

/// Reads a real or complex matrix from a text file, parsing dimensions and elements.
pub fn readMatrix(comptime T: type, io: std.Io, path: []const u8, allocator: std.mem.Allocator) !Matrix(T) {
    const ten = try readTensor(T, 2, io, path, allocator);

    return ten.asMatrix();
}

/// Reads a real or complex tensor from a text file whose header line holds the shape, streaming tokens of any line length.
pub fn readTensor(comptime T: type, comptime N: usize, io: std.Io, path: []const u8, allocator: std.mem.Allocator) !Tensor(T, N) {
    const content = std.Io.Dir.cwd().readFileAlloc(io, path, allocator, .unlimited) catch |err| {
        if (err != error.OutOfMemory) std.log.err("FILE '{s}' COULD NOT BE READ", .{path});

        return err;
    };

    defer allocator.free(content);

    const hdr_end = std.mem.indexOfScalar(u8, content, '\n') orelse content.len;

    const shape = parseShape(N, content[0..hdr_end]) catch |err| {
        std.log.err("FIRST LINE OF THE '{s}' FILE MUST CONSIST OF {d} TENSOR DIMENSIONS", .{ path, N });

        return err;
    };

    var A = try Tensor(T, N).init(shape, allocator);
    errdefer A.deinit(allocator);

    const U, const nper: usize = .{ primType(T), if (comptime isComplex(T)) 2 else 1 };

    var data_it, var i: usize = .{ std.mem.tokenizeAny(u8, content[hdr_end..], " \t\r\n"), 0 };

    while (data_it.next()) |elem| : (i += 1) {
        if (i >= nper * A.data.len) {
            std.log.err("FILE '{s}' HOLDS MORE THAN THE {d} NUMBERS GIVEN BY ITS DIMENSIONS", .{ path, nper * A.data.len });

            return error.InvalidDataLength;
        }

        const val = std.fmt.parseFloat(U, elem) catch |err| {
            std.log.err("VALUE '{s}' IN THE '{s}' FILE IS NOT A NUMBER", .{ elem, path });

            return err;
        };

        if (comptime isComplex(T)) {
            if (i % 2 == 0) A.data[i / 2].re = val else A.data[i / 2].im = val;
        }

        if (comptime !isComplex(T)) {
            A.data[i] = val;
        }
    }

    if (i != nper * A.data.len) {
        std.log.err("FILE '{s}' HOLDS {d} INSTEAD OF THE {d} NUMBERS GIVEN BY ITS DIMENSIONS", .{ path, i, nper * A.data.len });

        return error.IncompleteData;
    }

    return A;
}

/// Reads the header line of a tensor data file and determines the dimensional rank.
pub fn readTensorRank(io: std.Io, path: []const u8) !usize {
    var file = std.Io.Dir.cwd().openFile(io, path, .{}) catch |err| {
        std.log.err("FILE '{s}' COULD NOT BE READ", .{path});

        return err;
    };

    defer file.close(io);

    var buffer: [4096]u8 = undefined;
    var reader = file.reader(io, &buffer);

    const hdr_line = reader.interface.takeDelimiterInclusive('\n') catch |err| switch (err) {
        error.EndOfStream => reader.interface.buffered(),
        else => return err,
    };

    var hdr_it, var rank: usize = .{ std.mem.tokenizeAny(u8, hdr_line, " \t\r\n"), 0 };

    while (hdr_it.next()) |_| rank += 1;

    if (rank == 0) {
        std.log.err("FIRST LINE OF THE '{s}' FILE MUST CONSIST OF THE TENSOR DIMENSIONS", .{path});

        return error.InvalidFormat;
    }

    return rank;
}

/// Writes an input file with a single target, given as a struct with one field, without the missing options.
pub fn writeInput(io: std.Io, path: []const u8, target: anytype) !void {
    var output: FileOutput = undefined;

    try output.open(io, path);
    defer output.close();

    var json: std.json.Stringify = .{ .writer = &output.writer.interface, .options = .{ .whitespace = .indent_4 } };

    try writeJson(&json, .{ .zinq = [_]@TypeOf(target){target} });

    try output.writer.interface.writeByte('\n');

    try output.writer.interface.flush();
}

/// Writes real or complex matrix dimensions and elements to a file.
pub fn writeMatrix(comptime T: type, io: std.Io, fname: []const u8, A: Matrix(T)) !void {
    try writeTensor(T, 2, io, fname, A.asTensor());
}

/// Writes a matrix prepended with an evenly or logarithmically spaced coordinate/time grid column.
pub fn writeMatrixGrid(comptime T: type, io: std.Io, fname: []const u8, A: Matrix(T), start: primType(T), end: primType(T), logarithmic: bool) !void {
    const U = primType(T);

    var out: FileOutput = undefined;

    try out.open(io, fname);
    defer out.close();

    try out.writer.interface.print("{d} {d}\n", .{ A.nrow(), (if (comptime isComplex(T)) 2 * A.ncol() else A.ncol()) + 1 });

    const lo, const hi = if (logarithmic) .{ std.math.log10(start), std.math.log10(end) } else .{ start, end };

    const dt = if (A.nrow() > 1) (hi - lo) / @as(U, @floatFromInt(A.nrow() - 1)) else 0;

    for (0..A.nrow()) |i| {
        const x = lo + dt * @as(U, @floatFromInt(i));

        try out.writer.interface.print("{d:20.14} ", .{if (logarithmic) std.math.pow(U, 10, x) else x});

        try writeRow(T, &out.writer.interface, A.rowSlice(i));
    }

    try out.writer.interface.flush();
}

/// Writes A and B side by side, truncating B to whole elements within an optional file-column count.
pub fn writeMatrixHjoin(comptime T: type, io: std.Io, fname: []const u8, A: Matrix(T), B: Matrix(T), ncb: ?usize) !void {
    std.debug.assert(A.nrow() == B.nrow());

    const per: usize = if (comptime isComplex(T)) 2 else 1;

    const elems_B = @min(ncb orelse per * B.ncol(), per * B.ncol()) / per;

    var out: FileOutput = undefined;

    try out.open(io, fname);
    defer out.close();

    try out.writer.interface.print("{d} {d}\n", .{ A.nrow(), per * (A.ncol() + elems_B) });

    for (0..A.nrow()) |i| {
        for (A.rowSlice(i)) |val| {
            try writeElement(&out.writer.interface, val);

            try out.writer.interface.writeByte(' ');
        }

        try writeRow(T, &out.writer.interface, B.rowSlice(i)[0..elems_B]);
    }

    try out.writer.interface.flush();
}

/// Writes a multi-dimensional real or complex tensor to a file, serializing the shape and elements.
pub fn writeTensor(comptime T: type, comptime N: usize, io: std.Io, fname: []const u8, A: Tensor(T, N)) !void {
    var out: FileOutput = undefined;

    try out.open(io, fname);
    defer out.close();

    try writeTensorTo(T, N, &out.writer.interface, A);
}

/// Writes atomic symbols and 3D nuclear coordinates to a file in standard XYZ format with the comment line.
pub fn writeXyzFile(comptime T: type, io: std.Io, fname: []const u8, comment: []const u8, atoms: []const i32, coors: []const T) !void {
    var out: FileOutput = undefined;

    try out.open(io, fname);
    defer out.close();

    try out.writer.interface.print("{d}\n{s}\n", .{ atoms.len, comment });

    try writeXyzAtoms(T, &out.writer.interface, atoms, coors, .position);

    try out.writer.interface.flush();
}

/// Appends a single XYZ frame of positions or momenta with timestamp and optional electronic state to a writer.
pub fn writeXyzFrame(comptime T: type, writer: *std.Io.Writer, atoms: []const i32, values: []const T, time: T, state: ?usize, quantity: XyzQuantity) !void {
    try writer.print("{d}\nTIME = {d:.4} a.u. = {d:.4} fs", .{ atoms.len, time, time * AU2FS });

    if (state) |s| try writer.print(", STATE = {d}", .{s});

    try writer.writeByte('\n');

    try writeXyzAtoms(T, writer, atoms, values, quantity);
}

/// Writes all rows of a trajectory matrix as consecutive XYZ frames of positions or momenta.
pub fn writeXyzTrajectory(comptime T: type, io: std.Io, fname: []const u8, atoms: []const i32, R: Matrix(T), dt: primType(T), quantity: XyzQuantity) !void {
    var out: FileOutput = undefined;

    try out.open(io, fname);
    defer out.close();

    for (0..R.nrow()) |i| {
        try writeXyzFrame(T, &out.writer.interface, atoms, R.rowSlice(i), dt * @as(primType(T), @floatFromInt(i)), null, quantity);
    }

    try out.writer.interface.flush();
}

/// Writes a single real or complex floating-point element to the output writer stream.
fn writeElement(writer: *std.Io.Writer, val: anytype) !void {
    if (comptime isComplex(@TypeOf(val))) {
        return writer.print("{d:20.14} {d:20.14}", .{ val.re, val.im });
    }

    try writer.print("{d:20.14}", .{val});
}

/// Writes a value as indented JSON without the missing fields of structs, keeping every array that holds no structs on a single line.
fn writeJson(json: *std.json.Stringify, value: anytype) !void {
    switch (@typeInfo(@TypeOf(value))) {
        .optional => {
            if (value) |payload| try writeJson(json, payload) else try json.write(null);
        },
        .@"struct" => |info| {
            try json.beginObject();

            inline for (info.field_names) |name| {
                const field = @field(value, name);

                const missing = if (@typeInfo(@TypeOf(field)) == .optional) field == null else false;

                if (!missing) {
                    try json.objectField(name);

                    try writeJson(json, field);
                }
            }

            try json.endObject();
        },
        .array, .pointer => {
            if (comptime @typeInfo(std.meta.Elem(@TypeOf(value))) == .@"struct") {
                try json.beginArray();

                for (value) |elem| try writeJson(json, elem);

                try json.endArray();
            }

            if (comptime @typeInfo(std.meta.Elem(@TypeOf(value))) != .@"struct") {
                try json.beginWriteRaw();

                try writeJsonLine(json.writer, value);

                json.endWriteRaw();
            }
        },
        else => {
            try json.write(value);
        },
    }
}

/// Writes a scalar, a string, or a possibly nested array of them as JSON on a single line with comma and space separated elements.
fn writeJsonLine(writer: *std.Io.Writer, value: anytype) !void {
    const T = @TypeOf(value);

    if (@typeInfo(T) == .optional) {
        return if (value) |payload| writeJsonLine(writer, payload) else writer.writeAll("null");
    }

    if (comptime (@typeInfo(T) != .array and @typeInfo(T) != .pointer) or std.meta.Elem(T) == u8) {
        return std.json.Stringify.value(value, .{}, writer);
    }

    try writer.writeByte('[');

    for (value, 0..) |elem, i| {
        if (i > 0) try writer.writeAll(", ");

        try writeJsonLine(writer, elem);
    }

    try writer.writeByte(']');
}

/// Writes one space-separated row of real or complex elements terminated by a newline.
fn writeRow(comptime T: type, writer: *std.Io.Writer, row: []const T) !void {
    for (row, 0..) |val, j| {
        try writeElement(writer, val);

        try writer.writeByte(if (j == row.len - 1) '\n' else ' ');
    }

    if (row.len == 0) try writer.writeByte('\n');
}

/// Writes tensor dimensions and elements as a matrix with the leading half of the axes as rows.
fn writeTensorTo(comptime T: type, comptime N: usize, writer: *std.Io.Writer, A: Tensor(T, N)) !void {
    inline for (0..N) |d| {
        try writer.print("{d}{s}", .{ A.shape[d], if (d == N - 1) "\n" else " " });
    }

    const mat = A.asMatrix();

    for (0..mat.nrow()) |i| try writeRow(T, writer, mat.rowSlice(i));

    try writer.flush();
}

/// Writes atomic symbol lines with three converted Cartesian components per atom.
fn writeXyzAtoms(comptime T: type, writer: *std.Io.Writer, atoms: []const i32, values: []const T, quantity: XyzQuantity) !void {
    const f: T = @floatCast(quantity.factor());

    for (atoms, 0..) |z, i| {
        const sym = getSymbol(z) catch "X";

        const x, const y, const w = .{ values[3 * i] * f, values[3 * i + 1] * f, values[3 * i + 2] * f };

        try writer.print("{s:2} {d:20.14} {d:20.14} {d:20.14}\n", .{ sym, x, y, w });
    }
}

/// Parses exactly N dimensions from the header line of a tensor file.
fn parseShape(comptime N: usize, line: []const u8) ![N]usize {
    var words, var shape: [N]usize = .{ std.mem.tokenizeAny(u8, line, " \t\r"), undefined };

    for (&shape) |*dim| dim.* = try std.fmt.parseInt(usize, words.next() orelse return error.InvalidRank, 10);

    return if (words.next() == null) shape else error.InvalidRank;
}
