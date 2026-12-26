//! Tests of the discrete Fourier transform: direct summation, analytic transforms, inverse transforms, and symmetries.

const std = @import("std");
const zinq = @import("zinq");

const Complex = std.math.Complex;

const gpa = std.testing.allocator;

const Files = @import("../support.zig").Files;

/// Largest accepted deviation of numbers of the order of one that are equal in exact arithmetic.
const TOLERANCE = 1.5e-14;

/// Largest accepted deviation in single precision from numbers of the order of one in double precision.
const SINGLE_TOLERANCE = 3e-7;

// The axes have different lengths, which are even and odd powers of two, because the algorithm splits them differently.
test "Transforms of Tensors with One to Five Dimensions Equal the Direct Summation in Both Directions" {
    const shapes = [_][]const usize{ &.{1}, &.{2}, &.{32}, &.{64}, &.{ 16, 8 }, &.{ 2, 1, 16 }, &.{ 4, 2, 8, 2 }, &.{ 2, 4, 1, 2, 8 } };

    for (shapes) |shape| for ([_]zinq.fourier_transform.Direction{ .forward, .backward }) |direction| {
        const values = try randomValues(elementCount(shape));
        defer gpa.free(values);

        var res = try transform(f64, shape, values, direction);
        defer res.deinit(gpa);

        try std.testing.expectEqual(values.len, res.matrix.data.len);

        for (res.matrix.data, 0..) |value, k| try expectClose(directSum(shape, values, k, direction), value, TOLERANCE);
    };
}

// The transform of exp(i pi n^2 / N) is sqrt(N) exp(i pi / 4) exp(-i pi k^2 / N), to which every element contributes.
test "Transform of a Chirp Matches the Analytic Chirp for All Lengths up to 65536" {
    for (1..17) |power| {
        const n = @as(usize, 1) << @intCast(power);

        const values = try gpa.alloc(Complex(f64), n);
        defer gpa.free(values);

        for (values, 0..) |*value, i| value.* = chirp(i, n, 1);

        var res = try transform(f64, &.{n}, values, .forward);
        defer res.deinit(gpa);

        const scale = 1 / @sqrt(@as(f64, @floatFromInt(n)));

        const phase = Complex(f64).init(@sqrt(0.5), @sqrt(0.5));

        for (res.matrix.data, 0..) |value, k| {
            try expectClose(phase.mul(chirp(k, n, -1)), Complex(f64).init(scale * value.re, scale * value.im), TOLERANCE);
        }
    }
}

// This fixes the sign in the exponent and the order of the frequencies.
test "Plane Wave Is Transformed to a Single Peak at Its Wavenumbers" {
    var values: [16 * 32]Complex(f64) = undefined;

    for (&values, 0..) |*value, i| {
        const phase = 2 * std.math.pi * (@as(f64, @floatFromInt(3 * (i / 32))) / 16 + @as(f64, @floatFromInt(5 * (i % 32))) / 32);

        value.* = Complex(f64).init(@cos(phase), @sin(phase));
    }

    const peaks = [_]struct { usize, f64 }{ .{ 3 * 32 + 5, values.len }, .{ 13 * 32 + 27, 1 } };

    for ([_]zinq.fourier_transform.Direction{ .forward, .backward }, peaks) |direction, peak| {
        var res = try transform(f64, &.{ 16, 32 }, &values, direction);
        defer res.deinit(gpa);

        for (res.matrix.data, 0..) |value, k| {
            const height = if (k == peak[0]) peak[1] else 0;

            try expectClose(Complex(f64).init(height, 0), value, TOLERANCE * peak[1]);
        }
    }
}

// The inverse transform contains the normalization. The file holds 14 decimals.
test "Inverse Transform of a Written Real Tensor Restores It and Opposite Wavenumbers Are Conjugated" {
    var files = Files.init();
    defer files.deinit();

    const paths = .{ try files.path("A.mat"), try files.path("F.mat") };

    var A = try zinq.tensor.Tensor(f64, 3).init(.{ 4, 8, 16 }, gpa);
    defer A.deinit(gpa);

    var rng = std.Random.DefaultPrng.init(1);

    for (A.data) |*x| x.* = rng.random().float(f64) - 0.5;

    try zinq.read_write.writeTensor(f64, 3, std.testing.io, paths[0], A);

    var forward = try run(f64, .{ .tensor = .{ .file = paths[0] }, .write = .{ .tensor = paths[1] } });
    defer forward.deinit(gpa);

    for (forward.matrix.data, 0..) |value, k| {
        const opposite = 128 * ((4 - k / 128) % 4) + 16 * ((8 - k / 16 % 8) % 8) + (16 - k % 16) % 16;

        try expectClose(forward.matrix.data[opposite].conjugate(), value, TOLERANCE);
    }

    var backward = try run(f64, .{ .tensor = .{ .file = paths[1] }, .complex = true, .direction = .backward });
    defer backward.deinit(gpa);

    for (A.data, backward.matrix.data) |x, value| try expectClose(Complex(f64).init(x, 0), value, TOLERANCE);
}

// The values are divided by the square root of the number of elements, which is their typical magnitude.
test "Single-Precision Transform Agrees with the Double-Precision One" {
    const values = try randomValues(32 * 64);
    defer gpa.free(values);

    var double = try transform(f64, &.{ 32, 64 }, values, .forward);
    defer double.deinit(gpa);

    var single = try transform(f32, &.{ 32, 64 }, values, .forward);
    defer single.deinit(gpa);

    const scale = 1 / @sqrt(@as(f64, 32 * 64));

    for (double.matrix.data, single.matrix.data) |a, b| {
        try std.testing.expectApproxEqAbs(scale * a.re, scale * b.re, SINGLE_TOLERANCE);
        try std.testing.expectApproxEqAbs(scale * a.im, scale * b.im, SINGLE_TOLERANCE);
    }
}

// The element with zero wavenumber is the sum of all numbers, so it is real only for a real tensor.
test "Random Tensors Are Real or Complex as Requested and Repeated by Equal Seeds" {
    for ([_]bool{ false, true }) |complex| {
        var runs: [3]zinq.fourier_transform.Result(f64) = undefined;

        for (&runs, [_]u64{ 1, 1, 2 }) |*res, seed| {
            res.* = try run(f64, .{ .tensor = .{ .random = .{ .shape = &.{ 8, 4 }, .seed = seed } }, .complex = complex });
        }

        defer for (&runs) |*res| res.deinit(gpa);

        try std.testing.expectEqual(complex, runs[0].matrix.data[0].im != 0);

        try std.testing.expectEqualSlices(Complex(f64), runs[0].matrix.data, runs[1].matrix.data);

        for (runs[0].matrix.data, runs[2].matrix.data) |a, b| try std.testing.expect(a.re != b.re);
    }
}

/// Returns element n of the chirp exp(i sign pi n^2 / N), whose phase is reduced exactly before the division.
fn chirp(n: usize, length: usize, sign: f64) Complex(f64) {
    const phase = sign * std.math.pi * @as(f64, @floatFromInt(n * n % (2 * length))) / @as(f64, @floatFromInt(length));

    return Complex(f64).init(@cos(phase), @sin(phase));
}

/// Evaluates one element of the transform by the sum over all elements of a tensor in row-major order.
fn directSum(shape: []const usize, values: []const Complex(f64), k: usize, direction: zinq.fourier_transform.Direction) Complex(f64) {
    var sum = Complex(f64).init(0, 0);

    for (values, 0..) |value, n| {
        var phase: f64, var stride: usize = .{ 0, 1 };

        for (0..shape.len) |d| {
            const length = shape[shape.len - 1 - d];

            const product = (k / stride % length) * (n / stride % length) % length;

            phase += 2 * std.math.pi * @as(f64, @floatFromInt(product)) / @as(f64, @floatFromInt(length));

            stride *= length;
        }

        const sign: f64 = if (direction == .forward) -1 else 1;

        sum = sum.add(value.mul(Complex(f64).init(@cos(phase), sign * @sin(phase))));
    }

    const factor = if (direction == .forward) 1 else 1 / @as(f64, @floatFromInt(values.len));

    return Complex(f64).init(factor * sum.re, factor * sum.im);
}

/// Returns the number of elements of a tensor.
fn elementCount(shape: []const usize) usize {
    var count: usize = 1;

    for (shape) |length| count *= length;

    return count;
}

/// Expects both parts of a complex number to match.
fn expectClose(expected: Complex(f64), actual: Complex(f64), tolerance: f64) !void {
    try std.testing.expectApproxEqAbs(expected.re, actual.re, tolerance);
    try std.testing.expectApproxEqAbs(expected.im, actual.im, tolerance);
}

/// Returns complex numbers with parts between -0.5 and 0.5 from a fixed seed.
fn randomValues(count: usize) ![]Complex(f64) {
    const values = try gpa.alloc(Complex(f64), count);

    var rng = std.Random.DefaultPrng.init(1);

    for (values) |*value| value.* = .init(rng.random().float(f64) - 0.5, rng.random().float(f64) - 0.5);

    return values;
}

/// Runs the Fourier transform of the input.
fn run(comptime T: type, opt: zinq.fourier_transform.Options) !zinq.fourier_transform.Result(T) {
    return try zinq.fourier_transform.run(T, std.testing.io, opt, false, gpa);
}

/// Writes complex numbers with all their digits to a file and transforms them.
fn transform(comptime T: type, shape: []const usize, values: []const Complex(f64), direction: zinq.fourier_transform.Direction) !zinq.fourier_transform.Result(T) {
    var files = Files.init();
    defer files.deinit();

    var text = std.Io.Writer.Allocating.init(gpa);
    defer text.deinit();

    for (shape) |length| try text.writer.print("{d} ", .{length});

    try text.writer.writeByte('\n');

    for (values) |value| try text.writer.print("{e} {e}\n", .{ value.re, value.im });

    return try run(T, .{ .tensor = .{ .file = try files.create("A.mat", text.written()) }, .complex = true, .direction = direction });
}
