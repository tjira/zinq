//! Rigid-body properties of atomic point masses: total mass, center of mass, inertia tensor, angular momentum, and vector products.

const Matrix = @import("tensor.zig").Matrix;
const Vector = @import("tensor.zig").Vector;

const syevd = @import("linear_algebra.zig").syevd;

/// Principal moment, relative to the largest, below which an axis carries no rotation, so I_min < INERTIA_RTOL I_max is linear.
pub const INERTIA_RTOL = 1e-4;

/// Principal moments of inertia in ascending order and the principal axes as the columns of a row-major 3x3 matrix.
pub fn PrincipalAxes(comptime T: type) type {
    return struct {
        moments: [3]T,

        axes: [9]T,

        /// Diagonalizes the inertia tensor about the center of mass.
        pub fn init(inertia: [9]T) !@This() {
            var self: @This() = undefined;

            var I_copy = inertia;

            var moments, var axes = .{ Vector(T).fromSlice(&self.moments), Matrix(T).fromSlice(3, 3, &self.axes) };

            try syevd(T, &moments, &axes, Matrix(T).fromSlice(3, 3, &I_copy));

            return self;
        }

        /// Returns the unit vector e_k along principal axis k.
        pub fn axis(self: @This(), k: usize) [3]T {
            return .{ self.axes[k], self.axes[3 + k], self.axes[6 + k] };
        }

        /// Returns the velocity e_k x r of the point r under a unit angular velocity about principal axis k.
        pub fn rotation(self: @This(), k: usize, r: [3]T) [3]T {
            return cross(T, self.axis(k), r);
        }
    };
}

/// Returns the total mass of point masses whose mass of atom k is stored at m[k * stride].
pub fn totalMass(comptime T: type, m: []const T, natom: usize, stride: usize) T {
    var total: T = 0;

    for (0..natom) |k| total += m[k * stride];

    return total;
}

/// Returns the center of mass of Cartesian point masses r, reading the mass of atom k from m[k * stride].
pub fn centerOfMass(comptime T: type, r: []const T, m: []const T, stride: usize) [3]T {
    const natom = r.len / 3;

    var com = [3]T{ 0, 0, 0 };

    for (0..natom) |k| for (0..3) |c| {
        com[c] += m[k * stride] * r[3 * k + c];
    };

    const total = totalMass(T, m, natom, stride);

    for (0..3) |c| com[c] /= total;

    return com;
}

/// Returns the row-major inertia tensor I = sum m (|r|^2 1 - r r^T) about the point c, reading masses from m[k * stride].
pub fn inertiaTensor(comptime T: type, r: []const T, m: []const T, stride: usize, c: [3]T) [9]T {
    var inertia = [9]T{ 0, 0, 0, 0, 0, 0, 0, 0, 0 };

    for (0..r.len / 3) |k| {
        const d = [3]T{ r[3 * k] - c[0], r[3 * k + 1] - c[1], r[3 * k + 2] - c[2] };

        const d2 = d[0] * d[0] + d[1] * d[1] + d[2] * d[2];

        for (0..3) |i| for (0..3) |j| {
            inertia[3 * i + j] += m[k * stride] * ((if (i == j) d2 else 0) - d[i] * d[j]);
        };
    }

    return inertia;
}

/// Returns the cross product u x v of two Cartesian vectors.
pub fn cross(comptime T: type, u: [3]T, v: [3]T) [3]T {
    return .{ u[1] * v[2] - u[2] * v[1], u[2] * v[0] - u[0] * v[2], u[0] * v[1] - u[1] * v[0] };
}

/// Returns the dot product u . v of two Cartesian vectors.
pub fn dot(comptime T: type, u: [3]T, v: [3]T) T {
    return u[0] * v[0] + u[1] * v[1] + u[2] * v[2];
}

/// Returns the Euclidean distance |a - b| between two Cartesian points.
pub fn distance(comptime T: type, a: [3]T, b: [3]T) T {
    const d = [3]T{ a[0] - b[0], a[1] - b[1], a[2] - b[2] };

    return @sqrt(d[0] * d[0] + d[1] * d[1] + d[2] * d[2]);
}

/// Returns the total angular momentum L = sum (r - c) x p of Cartesian positions r and momenta p about the point c.
pub fn angularMomentum(comptime T: type, r: []const T, p: []const T, c: [3]T) [3]T {
    var L = [3]T{ 0, 0, 0 };

    for (0..r.len / 3) |k| {
        const d = [3]T{ r[3 * k] - c[0], r[3 * k + 1] - c[1], r[3 * k + 2] - c[2] };

        L[0] += d[1] * p[3 * k + 2] - d[2] * p[3 * k + 1];
        L[1] += d[2] * p[3 * k + 0] - d[0] * p[3 * k + 2];
        L[2] += d[0] * p[3 * k + 1] - d[1] * p[3 * k + 0];
    }

    return L;
}

/// Returns true if principal axis k has a moment above INERTIA_RTOL times the largest, the test shared by all rigid-body projections.
pub fn isRotationalAxis(comptime T: type, moments: [3]T, k: usize) bool {
    return moments[k] > INERTIA_RTOL * @max(moments[0], @max(moments[1], moments[2]));
}

/// Returns the number of rotational degrees of freedom, 3 for a nonlinear molecule, 2 for a linear one, and 0 for an atom.
pub fn rotationalAxes(comptime T: type, moments: [3]T) usize {
    var count: usize = 0;

    for (0..3) |k| count += @intFromBool(isRotationalAxis(T, moments, k));

    return count;
}
