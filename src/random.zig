//! Seeded pseudorandom number generation shared by stochastic sampling, thermostats, and random tensor initialization.

const std = @import("std");

/// Creates the default pseudorandom generator from a user seed, decorrelating nearby seeds through one SplitMix64 step.
pub fn seededPrng(seed: u64) std.Random.DefaultPrng {
    var split_mix = std.Random.SplitMix64.init(seed);

    return std.Random.DefaultPrng.init(split_mix.next());
}

/// Draws one sample from a tagged normal (mean, std) or uniform (min, max) distribution option.
pub fn sampleDistribution(comptime T: type, random: std.Random, distribution: anytype) T {
    return switch (distribution) {
        .normal => |n| @as(T, @floatCast(n.mean)) + @as(T, @floatCast(n.std)) * random.floatNorm(T),
        .uniform => |u| @as(T, @floatCast(u.min)) + @as(T, @floatCast(u.max - u.min)) * random.float(T),
    };
}

/// Fills a slice with independent samples from a tagged normal or uniform distribution option.
pub fn fillDistribution(comptime T: type, random: std.Random, distribution: anytype, out: []T) void {
    for (out) |*x| x.* = sampleDistribution(T, random, distribution);
}

/// Returns the user seed, or one from the system entropy when it is zero, since a coarse clock repeats itself in quick successive calls.
pub fn resolveSeed(io: std.Io, seed: u64) u64 {
    if (seed != 0) return seed;

    var entropy: u64 = undefined;

    io.random(std.mem.asBytes(&entropy));

    return entropy;
}
