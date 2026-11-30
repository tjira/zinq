//! Computes potential energy gradients, nonadiabatic couplings, and nuclear forces for trajectory ensembles.

const std = @import("std");

const Allocator = std.mem.Allocator;
const Complex = std.math.Complex;

const Ensemble = @import("ensemble.zig").Ensemble;
const Matrix = @import("tensor.zig").Matrix;
const Potential = @import("potential.zig").Potential;
const ScalarDual = @import("dual.zig").ScalarDual;

const syevdBatch = @import("linear_algebra.zig").syevdBatch;

/// Helper struct managing memory for potential energy gradients and wavefunctions.
pub fn GradientBuffer(comptime T: type) type {
    return struct {
        adia: bool,

        r_dual: Matrix(ScalarDual(T)),
        V_dual: Matrix(ScalarDual(T)),

        V: Matrix(T),
        W: Matrix(T),
        U: Matrix(T),

        U_prev: Matrix(T),
        grad_V: Matrix(T),
        grad_H: Matrix(T),

        /// Allocates memory for dual numbers and gradients needed in force evaluations.
        pub fn init(ndim: usize, nstate: usize, ntraj: usize, adia: bool, gpa: Allocator) !@This() {
            var r_dual = try Matrix(ScalarDual(T)).init(ntraj, ndim, gpa);
            errdefer r_dual.deinit(gpa);

            var V_dual = try Matrix(ScalarDual(T)).init(ntraj, nstate * nstate, gpa);
            errdefer V_dual.deinit(gpa);

            var V = try Matrix(T).init(ntraj, nstate * nstate, gpa);
            errdefer V.deinit(gpa);

            var W = try Matrix(T).init(ntraj, nstate, gpa);
            errdefer W.deinit(gpa);

            var U = try Matrix(T).init(ntraj, nstate * nstate, gpa);
            errdefer U.deinit(gpa);

            var U_prev = try Matrix(T).init(ntraj, nstate * nstate, gpa);
            errdefer U_prev.deinit(gpa);

            U_prev.fill(std.math.nan(T));

            var grad_V = try Matrix(T).init(ntraj, ndim * nstate * nstate, gpa);
            errdefer grad_V.deinit(gpa);

            const grad_H = try Matrix(T).initZero(ntraj, ndim * nstate * nstate, gpa);

            return .{
                .r_dual = r_dual,
                .V_dual = V_dual,
                .U_prev = U_prev,
                .grad_V = grad_V,
                .grad_H = grad_H,

                .V = V,
                .W = W,
                .U = U,

                .adia = adia,
            };
        }

        /// Deallocates gradient matrices, eigenvalues, and eigenvectors.
        pub fn deinit(self: *@This(), gpa: Allocator) void {
            self.r_dual.deinit(gpa);
            self.V_dual.deinit(gpa);

            self.V.deinit(gpa);
            self.W.deinit(gpa);
            self.U.deinit(gpa);

            self.U_prev.deinit(gpa);
            self.grad_V.deinit(gpa);
            self.grad_H.deinit(gpa);
        }

        /// Sets accelerations from mean-field or single-state forces F = -sum_kl Re(c_k* c_l) <k|grad H|l>.
        pub fn apply(self: *@This(), ensemble: *Ensemble(T), pot: Potential(T), coefs: ?*const Matrix(Complex(T))) void {
            const n = pot.nstate();

            for (0..ensemble.r.nrow()) |i| for (0..ensemble.r.ncol()) |j| {
                const off = j * n * n;

                var der: T = 0;

                if (coefs) |coef| for (0..n) |k| for (0..n) |l| {
                    const rho_kl = coef.at(i, k).conjugate().mul(coef.at(i, l)).re;

                    der += rho_kl * (if (self.adia and k != l) self.grad_H.at(i, off + k * n + l) else self.grad_V.at(i, off + k * n + l));
                };

                if (coefs == null) der = self.grad_V.at(i, off + ensemble.s.at(i) * (n + 1));

                ensemble.a.ptr(i, j).* = -der / ensemble.m[j];
            };
        }

        /// Evaluates the potential and its gradients using automatic differentiation or direct ab initio evaluation.
        pub fn update(self: *@This(), r: Matrix(T), pot: *Potential(T), time: T, states: ?[]const usize) !void {
            switch (pot.*) {
                .ab_initio => |*ab| {
                    try ab.updateGradients(&self.V, &self.grad_V, r, states);

                    const n = pot.nstate();

                    if (self.adia) for (0..self.V.nrow()) |i| for (0..n) |k| {
                        self.W.ptr(i, k).* = self.V.at(i, k * n + k);

                        for (0..n) |l| self.U.ptr(i, k * n + l).* = if (k == l) 1 else 0;
                    };

                    if (self.adia) for (0..self.V.nrow()) |i| for (0..r.ncol()) |j| for (0..n) |k| for (0..n) |l| {
                        const idx = j * n * n + k * n + l;

                        self.grad_H.ptr(i, idx).* = (self.V.at(i, l * n + l) - self.V.at(i, k * n + k)) * self.grad_V.at(i, idx);
                    };
                },

                inline else => {
                    try pot.evalBatch(T, &self.V, r, time);

                    if (self.adia) {
                        try syevdBatch(T, &self.W, &self.U, self.V);

                        alignEigenvectorPhases(T, &self.U, &self.U_prev, pot.nstate());
                    }

                    try self.evalDualGradients(r, pot.*, time);
                },
            }
        }

        /// Evaluates potential gradients across all coordinates using automatic differentiation.
        fn evalDualGradients(self: *@This(), r: Matrix(T), pot: Potential(T), time: T) !void {
            const nstate = pot.nstate();

            for (0..r.nrow()) |i| for (0..r.ncol()) |j| {
                for (0..r.ncol()) |k| {
                    self.r_dual.ptr(i, k).* = ScalarDual(T).init(r.at(i, k), if (k == j) 1 else 0);
                }

                const v_row, const r_row = .{ self.V_dual.rowSlice(i), self.r_dual.rowSlice(i) };

                try pot.eval(ScalarDual(T), v_row, r_row, ScalarDual(T).init(time, 0));

                if (self.adia) {
                    transformAdiabaticGradients(T, self, i, j, nstate);
                }

                if (!self.adia) {
                    for (0..nstate * nstate) |k| {
                        self.grad_V.ptr(i, j * nstate * nstate + k).* = self.V_dual.at(i, k).der;
                    }
                }
            };
        }
    };
}

/// Aligns eigenvector column signs between consecutive steps to ensure phase continuity.
fn alignEigenvectorPhases(comptime T: type, U: *Matrix(T), U_prev: *Matrix(T), nstate: usize) void {
    if (std.math.isNan(U_prev.at(0, 0))) {
        @memcpy(U_prev.data, U.data);

        return;
    }

    for (0..U.nrow()) |i| for (0..nstate) |k| {
        var overlap: T = 0;

        for (0..nstate) |a| {
            const u_k = U.at(i, a * nstate + k);

            overlap += u_k * U_prev.at(i, a * nstate + k);
        }

        if (overlap < 0) for (0..nstate) |a| {
            U.ptr(i, a * nstate + k).* = -U.at(i, a * nstate + k);
        };
    };

    @memcpy(U_prev.data, U.data);
}

/// Transforms diabatic dual gradients to the adiabatic basis, storing <k|grad H|l> and the couplings d_kl = <k|grad H|l>/(E_l - E_k).
fn transformAdiabaticGradients(comptime T: type, gb: *GradientBuffer(T), i: usize, j: usize, nstate: usize) void {
    for (0..nstate) |k| for (0..nstate) |l| {
        var sum: T = 0;

        for (0..nstate) |a| for (0..nstate) |b| {
            sum += gb.U.at(i, a * nstate + k) * gb.U.at(i, b * nstate + l) * gb.V_dual.at(i, a * nstate + b).der;
        };

        const idx, const dE = .{ j * nstate * nstate + k * nstate + l, gb.W.at(i, l) - gb.W.at(i, k) };

        gb.grad_H.ptr(i, idx).* = sum;

        gb.grad_V.ptr(i, idx).* = if (k == l) sum else if (@abs(dE) < 1e-14) 0 else sum / dE;
    };
}
