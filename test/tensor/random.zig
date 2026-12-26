//! Tests of random matrices: moments and limits of the distributions, symmetric matrices, and seeds.

const std = @import("std");
const zinq = @import("zinq");

const gpa = std.testing.allocator;

const solveTensor = @import("../support.zig").solveTensor;

/// Largest accepted deviation of a sampled quantity from its expectation value in units of its standard error.
const STANDARD_ERRORS = 3;

/// Number of rows and columns of the sampled matrices.
const N = 1000;

// The moments are m, s^2, and 3 s^4. The fourth confirms the shape, and the deviations of a sample are s, sqrt(2) s^2, and sqrt(96) s^4.
test "Normal Matrix Has the Requested Mean and Variance and the Kurtosis of a Normal Distribution" {
    const distribution = zinq.tensor.RandomDistribution{ .normal = .{ .mean = -2, .std = 1.5 } };

    var res = try solveTensor(f64, .{ .random = .{ .shape = .{ N, N }, .seed = 1, .distribution = distribution } });
    defer res.deinit(gpa);

    const variance = 1.5 * 1.5;

    const deviations = .{ 1.5, @sqrt(2.0) * variance, @sqrt(96.0) * variance * variance };

    try expectMoments(res.tensors[0], .{ -2, variance, 3 * variance * variance }, deviations);
}

// The moments of an interval of the width w are its center, w^2/12, and w^4/80.
test "Uniform Matrix Fills the Requested Interval with Constant Density" {
    const distribution = zinq.tensor.RandomDistribution{ .uniform = .{ .min = -3, .max = 5 } };

    var res = try solveTensor(f64, .{ .random = .{ .shape = .{ N, N }, .seed = 1, .distribution = distribution } });
    defer res.deinit(gpa);

    var min: f64, var max: f64 = .{ std.math.inf(f64), -std.math.inf(f64) };

    for (res.tensors[0].data) |x| min, max = .{ @min(min, x), @max(max, x) };

    try std.testing.expect(min >= -3 and min < -2.999 and max < 5 and max > 4.999);

    const w = 8.0;

    const deviations = .{ w / @sqrt(12.0), w * w / @sqrt(180.0), w * w * w * w / 60.0 };

    try expectMoments(res.tensors[0], .{ 1, w * w / 12.0, w * w * w * w / 80.0 }, deviations);
}

// The average keeps the diagonal and makes opposite elements exactly equal.
test "Symmetric Random Matrix Is the Average of the Ordinary Matrix and Its Transpose" {
    var ordinary = try solveTensor(f64, .{ .random = .{ .shape = .{ 20, 20 }, .seed = 1 } });
    defer ordinary.deinit(gpa);

    var symmetric = try solveTensor(f64, .{ .random = .{ .shape = .{ 20, 20 }, .seed = 1, .symmetric = true } });
    defer symmetric.deinit(gpa);

    const A, const B = .{ ordinary.tensors[0], symmetric.tensors[0] };

    for (0..20) |i| for (0..20) |j| {
        try std.testing.expectEqual((A.at(i, j) + A.at(j, i)) / 2, B.at(i, j));

        try std.testing.expectEqual(B.at(j, i), B.at(i, j));
    };
}

// A seed of zero stands for a random seed.
test "Equal Seeds Repeat a Random Matrix and Different or Zero Seeds Change It" {
    inline for (.{ f32, f64 }) |T| {
        for ([_]u64{ 1, 1, 0 }, [_]u64{ 1, 2, 0 }, [_]bool{ true, false, false }) |first, second, equal| {
            var a = try solveTensor(T, .{ .random = .{ .shape = .{ 3, 5 }, .seed = first } });
            defer a.deinit(gpa);

            var b = try solveTensor(T, .{ .random = .{ .shape = .{ 3, 5 }, .seed = second } });
            defer b.deinit(gpa);

            try std.testing.expectEqual([2]usize{ 3, 5 }, a.tensors[0].shape);

            try std.testing.expectEqual(equal, std.mem.eql(T, a.tensors[0].data, b.tensors[0].data));
        }
    }
}

/// Expects the mean and the second and fourth central moment to match within the standard errors given by the deviations of one sample.
fn expectMoments(A: zinq.tensor.Matrix(f64), moments: [3]f64, deviations: [3]f64) !void {
    var sums: [3]f64, const n = .{ .{ 0, 0, 0 }, @as(f64, @floatFromInt(A.data.len)) };

    for (A.data) |x| {
        const d = x - moments[0];

        sums[0] += x / n;
        sums[1] += d * d / n;

        sums[2] += d * d * d * d / n;
    }

    for (sums, moments, deviations) |sum, moment, deviation| {
        try std.testing.expectApproxEqAbs(moment, sum, STANDARD_ERRORS * deviation / @sqrt(n));
    }
}
