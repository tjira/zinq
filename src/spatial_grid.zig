//! Uniform multidimensional coordinate and momentum grids for Fourier-based wavepacket dynamics and surface scans.

const std = @import("std");

const Allocator = std.mem.Allocator;

const Matrix = @import("tensor.zig").Matrix;

/// Generates a multidimensional discrete coordinate and momentum space grid.
pub fn Grid(comptime T: type) type {
    return struct {
        r: ?Matrix(T),
        k: ?Matrix(T),
        npoint: usize,

        dr: T,
        dk: T,

        lim: []const [2]T,
        cylindrical: bool,

        /// Allocates and initializes grid coordinates and momentum vectors.
        pub fn init(bounds: []const [2]T, npoint: u32, cylindrical: bool, optimize_memory: bool, gpa: Allocator) !@This() {
            const total_points = try std.math.powi(usize, npoint, bounds.len);

            const bounds_copy = try gpa.alloc([2]T, bounds.len);
            errdefer gpa.free(bounds_copy);

            @memcpy(bounds_copy, bounds);

            var dr: T = 1;

            for (0..bounds.len) |i| {
                const min = bounds[i][0];
                const max = bounds[i][1];

                dr *= (max - min) / @as(T, @floatFromInt(npoint));
            }

            const dk = dr / @as(T, @floatFromInt(total_points));

            if (optimize_memory) {
                return .{
                    .r = null,
                    .k = null,
                    .lim = bounds_copy,
                    .npoint = npoint,
                    .dr = dr,
                    .dk = dk,
                    .cylindrical = cylindrical,
                };
            }

            var r = try Matrix(T).init(total_points, bounds.len, gpa);
            errdefer r.deinit(gpa);

            var k = try Matrix(T).init(total_points, bounds.len, gpa);
            errdefer k.deinit(gpa);

            for (0..total_points) |i| {
                var temp = i;

                for (0..bounds.len) |l| {
                    const j = bounds.len - l - 1;

                    const n = @as(T, @floatFromInt(temp % npoint));

                    const min = bounds[j][0];
                    const max = bounds[j][1];

                    r.ptr(i, j).* = min + n * (max - min) / @as(T, @floatFromInt(npoint));

                    const dki = 2 * std.math.pi / (max - min);

                    k.ptr(i, j).* = (if (temp % npoint < npoint / 2) n else n - @as(T, @floatFromInt(npoint))) * dki;

                    temp /= npoint;
                }
            }

            return .{
                .r = r,
                .k = k,
                .lim = bounds_copy,
                .npoint = npoint,
                .dr = dr,
                .dk = dk,
                .cylindrical = cylindrical,
            };
        }

        /// Deallocates coordinate and momentum space grid matrices and boundaries.
        pub fn deinit(self: *@This(), gpa: Allocator) void {
            if (self.r) |*r| r.deinit(gpa);
            if (self.k) |*k| k.deinit(gpa);

            gpa.free(self.lim);
        }

        /// Calculates the momentum space coordinate along dimension j at grid index i.
        pub fn getK(self: @This(), i: usize, j: usize) T {
            if (self.k) |k| return k.at(i, j);

            const exponent, var div: usize = .{ self.lim.len - j - 1, 1 };

            for (0..exponent) |_| {
                div *= self.npoint;
            }

            const n_idx = (i / div) % self.npoint;

            const min = self.lim[j][0];
            const max = self.lim[j][1];

            const dki, const n = .{ 2 * std.math.pi / (max - min), @as(T, @floatFromInt(n_idx)) };

            return (if (n_idx < self.npoint / 2) n else n - @as(T, @floatFromInt(self.npoint))) * dki;
        }

        /// Calculates the grid coordinate value along dimension j at grid index i.
        pub fn getR(self: @This(), i: usize, j: usize) T {
            if (self.r) |r| return r.at(i, j);

            const exponent, var div: usize = .{ self.lim.len - j - 1, 1 };

            for (0..exponent) |_| {
                div *= self.npoint;
            }

            const n_idx = (i / div) % self.npoint;

            const min = self.lim[j][0];
            const max = self.lim[j][1];

            return min + @as(T, @floatFromInt(n_idx)) * (max - min) / @as(T, @floatFromInt(self.npoint));
        }

        /// Returns the number of dimensions/axes in the multi-dimensional grid.
        pub fn ncol(self: @This()) usize {
            if (self.r) |r| return r.ncol();

            return self.lim.len;
        }

        /// Returns the total number of grid points in the discrete coordinates space.
        pub fn nrow(self: @This()) usize {
            if (self.r) |r| return r.nrow();

            return std.math.pow(usize, self.npoint, self.lim.len);
        }
    };
}
