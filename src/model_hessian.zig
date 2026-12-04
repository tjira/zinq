//! Lindh model Hessian with distance-dependent force constants for the primitive internal coordinates of a molecule.

const std = @import("std");

const Allocator = std.mem.Allocator;

const Matrix = @import("tensor.zig").Matrix;
const Primitive = @import("internal_coordinates.zig").Primitive;

const flooredInv = @import("linear_algebra.zig").flooredInv;
const gemm = @import("linear_algebra.zig").gemm;
const symmetricMatrixFunction = @import("linear_algebra.zig").symmetricMatrixFunction;

/// Lower bound of the model force constants and Hessian eigenvalues in atomic units, keeping the inverse model bounded.
const K_MIN = 1e-3;

/// Exponents alpha_ij in bohr^-2 of the Lindh decay factor for the periodic table row pairs (H-He, Li-Ne, beyond).
const ALPHA = [3][3]f64{ .{ 1.0, 0.3949, 0.3949 }, .{ 0.3949, 0.28, 0.28 }, .{ 0.3949, 0.28, 0.28 } };

/// Reference distances r_ref,ij in bohr of the Lindh decay factor for the periodic table row pairs.
const R_REF = [3][3]f64{ .{ 1.35, 2.10, 2.53 }, .{ 2.10, 2.87, 3.40 }, .{ 2.53, 3.40, 3.40 } };

/// Lindh force constant prefactor k_r of bond stretches in atomic units.
const K_BOND = 0.45;

/// Lindh force constant prefactor k_phi of angle and linear bends in atomic units.
const K_ANGLE = 0.15;

/// Lindh force constant prefactor k_tau of torsions in atomic units.
const K_DIHEDRAL = 0.005;

/// Writes the floored Lindh force constants k = k_X prod rho of all primitives at the given geometry.
pub fn lindhForceConstants(comptime T: type, prims: []const Primitive, atoms: []const i32, coors: []const T, k: []T) void {
    for (prims, k) |p, *kj| {
        const a, const b, const c, const d = p.atoms;

        const rho_ab, const rho_bc, const rho_cd = .{ rho(T, atoms, coors, a, b), rho(T, atoms, coors, b, c), rho(T, atoms, coors, c, d) };

        const kp: T = switch (p.kind) {
            .bond => K_BOND * rho_ab,
            .angle, .linear_bend => K_ANGLE * rho_ab * rho_bc,
            .dihedral => K_DIHEDRAL * rho_ab * rho_bc * rho_cd,
            .improper => K_DIHEDRAL * rho_ab * rho_bc * rho(T, atoms, coors, b, d),
        };

        kj.* = @max(kp, K_MIN);
    }
}

/// Returns the inverse of the Cartesian model Hessian B^T K B with every eigenvalue floored, so rigid-body modes stay bounded.
pub fn cartesianInverse(comptime T: type, B: Matrix(T), k: []const T, gpa: Allocator) !Matrix(T) {
    var KB = try B.clone(gpa);
    defer KB.deinit(gpa);

    for (k, 0..) |kj, i| for (KB.rowSlice(i)) |*x| {
        x.* *= kj;
    };

    var H = try Matrix(T).init(B.ncol(), B.ncol(), gpa);
    defer H.deinit(gpa);

    gemm(T, &H, B, KB, 1, 0, true, false);

    return symmetricMatrixFunction(T, H, flooredInv(T), K_MIN, gpa);
}

/// Returns the Lindh decay factor rho_ij = exp(alpha_ij (r_ref,ij^2 - r_ij^2)) of two atoms.
fn rho(comptime T: type, atoms: []const i32, coors: []const T, i: usize, j: usize) T {
    const ri, const rj = .{ row(atoms[i]), row(atoms[j]) };

    var r2: T = 0;

    for (0..3) |l| r2 += (coors[3 * i + l] - coors[3 * j + l]) * (coors[3 * i + l] - coors[3 * j + l]);

    return @exp(@as(T, @floatCast(ALPHA[ri][rj])) * (@as(T, @floatCast(R_REF[ri][rj] * R_REF[ri][rj])) - r2));
}

/// Returns the Lindh periodic table row index: 0 for H-He, 1 for Li-Ne, and 2 for all heavier elements.
fn row(Z: i32) usize {
    return if (Z <= 2) 0 else if (Z <= 10) 1 else 2;
}
