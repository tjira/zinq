//! Computes absorption or emission spectra from wavefunction autocorrelation functions via Fourier transform.

const std = @import("std");

const Allocator = std.mem.Allocator;
const Complex = std.math.Complex;

const Vector = @import("tensor.zig").Vector;

const fft = @import("fourier_transform.zig").fft;
const fftRoots = @import("fourier_transform.zig").fftRoots;

/// Fourier transforms a windowed and zero-padded autocorrelation function to the spectrum, whose lines integrate to the populations.
pub fn computeSpectrum(comptime T: type, acf: Vector(Complex(T)), dt: T, padding: usize, thresh: T, gpa: Allocator) !struct { Vector(Complex(T)), Vector(T) } {
    const decay = -@log(thresh);

    const n = try std.math.ceilPowerOfTwo(usize, @max((acf.length() + padding) * 2, 4) - 2);

    var acfp = try Vector(Complex(T)).initZero(n / 2 + 1, gpa);
    errdefer acfp.deinit(gpa);

    var spec = try Vector(T).init(n, gpa);
    errdefer spec.deinit(gpa);

    for (0..acf.length()) |i| {
        const x = @as(T, @floatFromInt(i)) / @as(T, @floatFromInt(acf.length()));

        const window = std.math.exp(-decay * x * x);

        acfp.ptr(i).* = Complex(T).init(acf.at(i).re * window, acf.at(i).im * window);
    }

    var full = try gpa.alloc(Complex(T), n);
    defer gpa.free(full);

    for (0..n / 2 + 1) |k| {
        full[k] = acfp.at(k);
    }

    full[n / 2].im = 0;

    for (n / 2 + 1..n) |k| {
        const orig = full[n - k];

        full[k] = Complex(T).init(orig.re, -orig.im);
    }

    const roots = try gpa.alloc(Complex(T), n);
    defer gpa.free(roots);

    fftRoots(T, roots);

    fft(T, full, full, roots, 1);

    const scale = @as(T, @floatFromInt(n)) * dt / (2 * std.math.pi);

    for (0..n) |i| {
        spec.ptr(i).* = full[i].re * scale;
    }

    for (0..n / 2) |i| {
        const j, const temp = .{ i + n / 2, spec.at(i) };

        spec.ptr(i).*, spec.ptr(j).* = .{ spec.at(j), temp };
    }

    return .{ acfp, spec };
}
