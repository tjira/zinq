//! Contracts two-electron repulsion integrals and derivatives with density matrices.

const std = @import("std");

const Matrix = @import("tensor.zig").Matrix;
const Tensor = @import("tensor.zig").Tensor;

/// Contracts integral derivatives with densities for the gradient, sum dg_{mlns}(P_mn P_ls - x P_ms P_ln), streaming dg contiguously.
pub fn contractGradient(comptime T: type, dg: Tensor(T, 5), coord: usize, P: Matrix(T), exch_factor: T) T {
    @setFloatMode(.optimized);

    const nbf = P.nrow();

    const D, const P_d = .{ dg.data[coord * nbf * nbf * nbf * nbf ..], P.data };

    var g_val: T = 0;

    for (0..nbf) |mu| for (0..nbf) |lambda| for (0..nbf) |nu| {
        const row = D[((mu * nbf + lambda) * nbf + nu) * nbf ..][0..nbf];

        const p_mn, const p_ln = .{ P_d[mu * nbf + nu], P_d[lambda * nbf + nu] };

        for (row, 0..) |v, sigma| {
            g_val += v * (p_mn * P_d[lambda * nbf + sigma] - exch_factor * P_d[mu * nbf + sigma] * p_ln);
        }
    };

    return 0.5 * g_val;
}

/// Contracts integral derivatives with the density into the Fock response F_mn += P_ls(dg_mlns - x dg_msln), streaming dg contiguously.
pub fn contractFockDerivative(comptime T: type, F_x: *Matrix(T), dg: Tensor(T, 5), coord: usize, P: Matrix(T), exch_factor: T) void {
    @setFloatMode(.optimized);

    const nbf = F_x.nrow();

    const D, const P_d, const F = .{ dg.data[coord * nbf * nbf * nbf * nbf ..], P.data, F_x.data };

    for (0..nbf) |mu| for (0..nbf) |lambda| for (0..nbf) |k| {
        const row = D[((mu * nbf + lambda) * nbf + k) * nbf ..][0..nbf];

        const p_kl, var f_mk: T = .{ exch_factor * P_d[k * nbf + lambda], 0 };

        for (row, 0..) |v, sigma| {
            f_mk += P_d[lambda * nbf + sigma] * v;

            F[mu * nbf + sigma] -= p_kl * v;
        }

        F[mu * nbf + k] += f_mk;
    };
}

/// Contracts integrals with a ground state or response density into V_ls += P_mn(g_mlns - x g_mnls), streaming g contiguously.
pub fn contractResponseHessian(comptime T: type, V_x: *Matrix(T), g: Tensor(T, 4), P_x: Matrix(T), exch_factor: T) void {
    @setFloatMode(.optimized);

    const nbf = V_x.nrow();

    std.debug.assert(g.shape[0] == nbf and g.shape[1] == nbf and g.shape[2] == nbf and g.shape[3] == nbf);

    std.debug.assert(P_x.shape[0] == nbf and P_x.shape[1] == nbf);

    const V, const P_d = .{ V_x.data, P_x.data };

    for (0..nbf) |a| for (0..nbf) |b| for (0..nbf) |c| {
        const row = g.data[((a * nbf + b) * nbf + c) * nbf ..][0..nbf];

        const p_ac, const p_ab = .{ P_d[a * nbf + c], exch_factor * P_d[a * nbf + b] };

        for (row, 0..) |v, d| {
            V[b * nbf + d] += p_ac * v;
            V[c * nbf + d] -= p_ab * v;
        }
    };
}
