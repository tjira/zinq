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

            for (0..total_points) |i| for (0..bounds.len) |j| {
                const n = axisIndex(i, j, bounds.len, npoint);

                r.ptr(i, j).*, k.ptr(i, j).* = .{ coordinate(T, bounds[j], n, npoint), wavenumber(T, bounds[j], n, npoint) };
            };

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

            return wavenumber(T, self.lim[j], axisIndex(i, j, self.lim.len, self.npoint), self.npoint);
        }

        /// Calculates the grid coordinate value along dimension j at grid index i.
        pub fn getR(self: @This(), i: usize, j: usize) T {
            if (self.r) |r| return r.at(i, j);

            return coordinate(T, self.lim[j], axisIndex(i, j, self.lim.len, self.npoint), self.npoint);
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

/// Returns the point index along axis j of flat grid index i, with the last axis varying fastest.
pub fn axisIndex(i: usize, j: usize, ndim: usize, npoint: usize) usize {
    return (i / std.math.pow(usize, npoint, ndim - j - 1)) % npoint;
}

/// Returns the coordinate min + n (max - min) / npoint of point n on a periodic axis spanning the given bounds.
fn coordinate(comptime T: type, bounds: [2]T, n: usize, npoint: usize) T {
    return bounds[0] + @as(T, @floatFromInt(n)) * (bounds[1] - bounds[0]) / @as(T, @floatFromInt(npoint));
}

/// Returns the FFT-ordered wavenumber 2 pi n / L of point n, folding the upper half of the indices to negative frequencies.
fn wavenumber(comptime T: type, bounds: [2]T, n: usize, npoint: usize) T {
    const shifted = @as(T, @floatFromInt(n)) - if (n < npoint / 2) 0 else @as(T, @floatFromInt(npoint));

    return shifted * 2 * std.math.pi / (bounds[1] - bounds[0]);
}
