//! Shared numerical assertions for the regression tests.

const std = @import("std");

/// Asserts element-wise that every value of actual lies within tolerance of the matching expected reference value.
pub fn expectSliceApprox(expected: []const f64, actual: []const f64, tolerance: f64) !void {
    try std.testing.expectEqual(expected.len, actual.len);

    for (expected, actual) |e, a| try std.testing.expectApproxEqAbs(e, a, tolerance);
}
