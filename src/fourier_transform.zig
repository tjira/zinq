//! Computes discrete Fourier transforms on multi-dimensional complex arrays using Cooley-Tukey algorithm.

const builtin = @import("builtin");
const std = @import("std");

const Allocator = std.mem.Allocator;
const Complex = std.math.Complex;
const FloatMode = std.builtin.FloatMode;

const Matrix = @import("tensor.zig").Matrix;
const Precision = @import("value.zig").Precision;
const RandomDistribution = @import("tensor.zig").RandomDistribution;
const Stopwatch = @import("read_write.zig").Stopwatch;
const Tensor = @import("tensor.zig").Tensor;

const fillDistribution = @import("random.zig").fillDistribution;
const primType = @import("value.zig").primType;
const printf = @import("read_write.zig").printf;
const printTensor = @import("read_write.zig").printTensor;
const readTensor = @import("read_write.zig").readTensor;
const readTensorRank = @import("read_write.zig").readTensorRank;
const resolveSeed = @import("random.zig").resolveSeed;
const sampleDistribution = @import("random.zig").sampleDistribution;
const seededPrng = @import("random.zig").seededPrng;
const writeTensor = @import("read_write.zig").writeTensor;

/// Whether the target rounds a product and sum only once in hardware, since the software emulation of this operation is slow.
const HAS_FMA = builtin.cpu.arch.isAARCH64() or builtin.cpu.has(.x86, .fma);

/// Configuration parameters for loading, executing, and saving discrete Fourier transforms.
pub const Options = struct {
    complex: bool = false,
    direction: Direction = .forward,
    log: FftLog = .{},
    precision: Precision = .f64,
    tensor: TensorSource,
    write: FftWrite = .{},
};

/// Parameters for pseudorandom tensor sampling across arbitrary multi-dimensional shapes.
pub const RandomOptions = struct {
    distribution: RandomDistribution = .{ .normal = .{} },
    seed: u64 = 0,
    shape: []const usize,
};

/// Discrete Fourier transform direction specifier for forward or backward transformation.
pub const Direction = enum(i32) {
    forward = -1,
    backward = 1,
};

/// Flags specifying terminal logging verbosity for Fourier transformed tensors.
pub const FftLog = struct {
    tensor: bool = false,
};

/// Destination paths for persisting computed Fourier transformed tensors to disk.
pub const FftWrite = struct {
    tensor: ?[]const u8 = null,
};

/// Input data source for loading multi-dimensional arrays from disk or procedural generation.
pub const TensorSource = union(enum) {
    file: []const u8,
    random: RandomOptions,
};

/// Generic container holding the computed Fourier transformed tensor.
pub fn Result(comptime T: type) type {
    return struct {
        matrix: Matrix(Complex(primType(T))),

        /// Deallocates memory associated with the result matrix.
        pub fn deinit(self: *@This(), gpa: Allocator) void {
            self.matrix.deinit(gpa);
        }
    };
}

/// Computes the normalized one-dimensional discrete Fourier transform using the radix-4 Cooley-Tukey algorithm and a table of roots.
pub fn fft(comptime T: type, output: []Complex(T), input: []const Complex(T), roots: []const Complex(T), comptime exp: i32) void {
    @setFloatMode(.optimized);

    std.debug.assert(output.len == input.len);

    if (output.ptr != input.ptr) {
        @memcpy(output, input);
    }

    if (output.len <= 1) return;

    if (comptime exp == 1) bitReverse(T, output);

    fftUnordered(T, output, roots, exp, .optimized);

    if (comptime exp == -1) bitReverse(T, output);

    if (comptime exp == 1) {
        const inv_n = @as(T, 1) / @as(T, @floatFromInt(output.len));

        for (output) |*val| {
            val.re *= inv_n;
            val.im *= inv_n;
        }
    }
}

/// Computes the multi-dimensional discrete Fourier transform using the scratch memory prepared by fftScratch.
pub fn fftn(comptime T: type, output: []Complex(T), input: []const Complex(T), shape: []const usize, comptime exp: i32, scratch: []Complex(T)) void {
    std.debug.assert(output.len == input.len);

    if (shape.len == 0 or output.len == 0) return;

    if (output.ptr != input.ptr) {
        @memcpy(output, input);
    }

    const roots, const line = .{ scratch[0 .. scratch.len / 2], scratch[scratch.len / 2 ..] };

    var stride_after: usize, var d: usize = .{ 1, shape.len };

    while (d > 0) {
        d -= 1;

        const n_d = shape[d];

        if (n_d <= 1) continue;

        var stride_before: usize = 1;

        for (0..d) |k| stride_before *= shape[k];

        if (stride_after == 1) for (0..stride_before) |p| {
            const base = p * n_d;

            fft(T, output[base .. base + n_d], output[base .. base + n_d], roots, exp);
        };

        if (stride_after > 1) {
            for (0..stride_before) |p| {
                const p_offset = p * n_d * stride_after;

                for (0..stride_after) |s| {
                    const base = p_offset + s;

                    for (0..n_d) |k| line[k] = output[base + k * stride_after];

                    fft(T, line[0..n_d], line[0..n_d], roots, exp);

                    for (0..n_d) |k| output[base + k * stride_after] = line[k];
                }
            }
        }

        stride_after *= n_d;
    }
}

/// Fills the table of roots of unity, storing exp(-i*pi*j/h) at the indices h+j for j<h, which serves all transforms up to its length.
pub fn fftRoots(comptime T: type, roots: []Complex(T)) void {
    var half: usize = 1;

    while (half < roots.len) : (half <<= 1) for (roots[half .. 2 * half], 0..) |*root, j| {
        const phi = -std.math.pi * @as(T, @floatFromInt(j)) / @as(T, @floatFromInt(half));

        root.* = Complex(T).init(@cos(phi), @sin(phi));
    };
}

/// Allocates the scratch memory of a multi-dimensional transform with a table of roots and a line of the longest axis length n.
pub fn fftScratch(comptime T: type, n: usize, gpa: Allocator) ![]Complex(T) {
    const scratch = try gpa.alloc(Complex(T), 2 * n);

    fftRoots(T, scratch[0..n]);

    return scratch;
}

/// Computes the unnormalized one-dimensional transform in place, where only the spectrum is in bit-reversed order.
pub fn fftUnordered(comptime T: type, x: []Complex(T), roots: []const Complex(T), comptime exp: i32, comptime mode: FloatMode) void {
    std.debug.assert(std.math.isPowerOfTwo(x.len) and roots.len >= x.len);

    const nlane = comptime @max(1, (std.simd.suggestVectorLength(T) orelse 1) / 2);

    const is_odd = @ctz(x.len) % 2 == 1;

    if (comptime exp == 1) if (is_odd) addPairs(T, x);

    var quarter: usize = if (comptime exp == -1) x.len / 4 else @as(usize, 1) << @intFromBool(is_odd);

    while (quarter > 0 and 4 * quarter <= x.len) : (quarter = if (comptime exp == -1) quarter / 4 else 4 * quarter) {
        if (quarter >= nlane) radix4Stage(T, nlane, x, roots, quarter, exp, mode) else radix4Stage(T, 1, x, roots, quarter, exp, mode);
    }

    if (comptime exp == -1) if (is_odd) addPairs(T, x);
}

/// Executes discrete Fourier transform on multi-dimensional tensors specified by options.
pub fn run(comptime T: type, io: std.Io, opt: Options, log: bool, gpa: Allocator) !Result(T) {
    const rank = switch (opt.tensor) {
        .file => |path| try readTensorRank(io, path),
        .random => |rand_opt| rand_opt.shape.len,
    };

    switch (rank) {
        inline 1...5 => |N| return try runRank(T, N, io, opt, log, gpa),
        else => {
            std.log.err("TENSOR OF RANK {d} IS NOT SUPPORTED, THE RANK MUST BE BETWEEN 1 AND 5", .{rank});

            return error.UnsupportedRank;
        },
    }
}

/// Replaces the neighboring elements by their sum and difference, which is the radix-2 stage without roots of unity.
fn addPairs(comptime T: type, x: []Complex(T)) void {
    var i: usize = 0;

    while (i < x.len) : (i += 2) {
        const u, const v = .{ x[i], x[i + 1] };

        x[i], x[i + 1] = .{ u.add(v), u.sub(v) };
    }
}

/// Permutes the elements between the natural and the bit-reversed order.
fn bitReverse(comptime T: type, x: []Complex(T)) void {
    const shift: std.math.Log2Int(usize) = @intCast(@bitSizeOf(usize) - @ctz(x.len));

    for (0..x.len) |i| {
        const j = @bitReverse(i) >> shift;

        if (i < j) std.mem.swap(Complex(T), &x[i], &x[j]);
    }
}

/// Initializes a complex tensor from an input file or procedurally sampled distribution.
fn initComplexTensor(comptime T: type, comptime N: usize, io: std.Io, source: TensorSource, complex: bool, gpa: Allocator) !Tensor(Complex(primType(T)), N) {
    switch (source) {
        .file => |path| {
            if (complex) {
                return try readTensor(Complex(primType(T)), N, io, path, gpa);
            }

            var real_ten = try readTensor(primType(T), N, io, path, gpa);
            defer real_ten.deinit(gpa);

            var A = try Tensor(Complex(primType(T)), N).init(real_ten.shape, gpa);

            for (0..A.data.len) |i| {
                A.data[i] = Complex(primType(T)).init(real_ten.data[i], 0);
            }

            return A;
        },
        .random => |rand_opt| return try sampleComplexTensor(T, N, io, rand_opt, complex, gpa),
    }
}

/// Multiplies interleaved complex numbers a by the roots w, or by their conjugates in the backward transform.
inline fn multiplyRoots(comptime T: type, comptime N: usize, a: @Vector(N, T), w: @Vector(N, T), comptime exp: i32, comptime mode: FloatMode) @Vector(N, T) {
    @setFloatMode(mode);

    const re = @shuffle(T, w, undefined, std.simd.iota(i32, N) & ~@as(@Vector(N, i32), @splat(1)));

    const im = @shuffle(T, w, undefined, std.simd.iota(i32, N) | @as(@Vector(N, i32), @splat(1)));

    const product = if (comptime exp == -1) rotate(T, N, a) * im else -(rotate(T, N, a) * im);

    return if (comptime HAS_FMA) @mulAdd(@Vector(N, T), a, re, product) else a * re + product;
}

/// Computes two radix-2 stages with blocks of four quarters at once, processing the given number of complex lanes together.
fn radix4Stage(comptime T: type, comptime nlane: usize, x: []Complex(T), roots: []const Complex(T), quarter: usize, comptime exp: i32, comptime mode: FloatMode) void {
    @setFloatMode(mode);

    const N = 2 * nlane;

    const values, const table = .{ std.mem.bytesAsSlice(T, std.mem.sliceAsBytes(x)), std.mem.bytesAsSlice(T, std.mem.sliceAsBytes(roots)) };

    const step = 2 * quarter;

    var i: usize = 0;

    while (i < values.len) : (i += 4 * step) {
        var j: usize = 0;

        while (j < step) : (j += N) {
            const w1: @Vector(N, T), const w2: @Vector(N, T) = .{ table[2 * step + j ..][0..N].*, table[step + j ..][0..N].* };

            var z: [4]@Vector(N, T) = undefined;

            inline for (&z, 0..) |*value, k| value.* = values[i + k * step + j ..][0..N].*;

            if (comptime exp == 1) {
                z[1] = multiplyRoots(T, N, z[1], w2, exp, mode);
                z[2] = multiplyRoots(T, N, z[2], w1, exp, mode);

                z[3] = multiplyRoots(T, N, multiplyRoots(T, N, z[3], w1, exp, mode), w2, exp, mode);

                const a, const b, const c, const d = .{ z[0] + z[1], z[0] - z[1], z[2] + z[3], rotate(T, N, z[2] - z[3]) };

                z = .{ a + c, b + d, a - c, b - d };
            }

            if (comptime exp == -1) {
                const a, const b, const c, const d = .{ z[0] + z[2], z[0] - z[2], z[1] + z[3], rotate(T, N, z[1] - z[3]) };

                z[0] = a + c;

                z[1] = multiplyRoots(T, N, a - c, w2, exp, mode);
                z[2] = multiplyRoots(T, N, b - d, w1, exp, mode);

                z[3] = multiplyRoots(T, N, multiplyRoots(T, N, b + d, w1, exp, mode), w2, exp, mode);
            }

            inline for (z, 0..) |value, k| values[i + k * step + j ..][0..N].* = value;
        }
    }
}

/// Multiplies interleaved complex numbers by the imaginary unit.
inline fn rotate(comptime T: type, comptime N: usize, a: @Vector(N, T)) @Vector(N, T) {
    const swapped = @shuffle(T, a, undefined, std.simd.iota(i32, N) ^ @as(@Vector(N, i32), @splat(1)));

    return swapped * @as(@Vector(N, T), std.simd.repeat(N, [_]T{ -1, 1 }));
}

/// Samples random complex tensor values from Gaussian or uniform distributions across shape bounds.
fn sampleComplexTensor(comptime T: type, comptime N: usize, io: std.Io, opt: RandomOptions, complex: bool, gpa: Allocator) !Tensor(Complex(primType(T)), N) {
    if (opt.shape.len != N) return error.InvalidRank;

    var shape: [N]usize = undefined;

    inline for (0..N) |i| shape[i] = opt.shape[i];

    var A = try Tensor(Complex(primType(T)), N).init(shape, gpa);
    errdefer A.deinit(gpa);

    var rng = seededPrng(resolveSeed(io, opt.seed));

    const U, const random = .{ primType(T), rng.random() };

    if (complex) fillDistribution(U, random, opt.distribution, std.mem.bytesAsSlice(U, std.mem.sliceAsBytes(A.data)));

    if (!complex) for (A.data) |*x| {
        x.* = Complex(U).init(sampleDistribution(U, random, opt.distribution), 0);
    };

    return A;
}

/// Executes the discrete Fourier transform pipeline for an N-dimensional tensor.
fn runRank(comptime T: type, comptime N: usize, io: std.Io, opt: Options, log: bool, gpa: Allocator) !Result(T) {
    const U = primType(T);

    var sw = Stopwatch.init(io, log);

    try sw.begin("\nINITIALIZE TENSOR: ");

    var A = try initComplexTensor(T, N, io, opt.tensor, opt.complex, gpa);
    errdefer A.deinit(gpa);

    try sw.end();

    for (A.shape) |dim| if (dim == 0 or !std.math.isPowerOfTwo(dim)) {
        std.log.err("TENSOR DIMENSION {d} MUST BE A POWER OF TWO", .{dim});

        return error.InvalidDimension;
    };

    try sw.begin("EXECUTE TRANSFORM: ");

    var max_dim: usize = 0;

    for (A.shape) |dim| max_dim = @max(max_dim, dim);

    const scratch = try fftScratch(U, max_dim, gpa);
    defer gpa.free(scratch);

    switch (opt.direction) {
        inline else => |dir| fftn(U, A.data, A.data, &A.shape, @backingInt(dir), scratch),
    }

    try sw.end();

    if (opt.write.tensor) |path| {
        try sw.begin("WRITE TENSOR DATA: ");

        try writeTensor(Complex(U), N, io, path, A);

        try sw.end();
    }

    if (opt.log.tensor) {
        try printf(io, "\nFOURIER TRANSFORM:\n", .{});

        try printTensor(Complex(U), N, io, A);
    }

    return .{ .matrix = A.asMatrix() };
}
