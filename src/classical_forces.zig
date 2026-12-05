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

            const grad_H = try Matrix(T).initZero(ntraj, ndim * nstate * nstate, gpa);

            return .{
                .r_dual = r_dual,
                .V_dual = V_dual,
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

            self.grad_H.deinit(gpa);
        }

        /// Sets accelerations from mean-field or single-state forces F = -sum_kl Re(c_k* c_l) <k|grad H|l>.
        pub fn setAccelerations(self: *@This(), ensemble: *Ensemble(T), pot: Potential(T), coefs: ?*const Matrix(Complex(T))) void {
            const n = pot.nstate();

            for (0..ensemble.r.nrow()) |i| for (0..ensemble.r.ncol()) |j| {
                const off = j * n * n;

                var der: T = 0;

                if (coefs) |coef| for (0..n) |k| for (0..n) |l| {
                    const rho_kl = coef.at(i, k).conjugate().mul(coef.at(i, l)).re;

                    der += rho_kl * self.grad_H.at(i, off + k * n + l);
                };

                if (coefs == null) der = self.grad_H.at(i, off + ensemble.s.at(i) * (n + 1));

                ensemble.a.ptr(i, j).* = -der / ensemble.m[j];
            };
        }

        /// Evaluates the model Hamiltonian and diagonalizes it when an adiabatic basis is required.
        pub fn evaluateModelPotential(self: *@This(), r: Matrix(T), pot: Potential(T), time: T) !void {
            try pot.evaluateBatch(T, &self.V, r, time);

            if (self.adia) try syevdBatch(T, &self.W, &self.U, self.V);
        }

        /// Evaluates energies, gradients, and couplings in the adiabatic electronic structure basis.
        pub fn updateAbInitio(self: *@This(), r: Matrix(T), pot: *Potential(T), states: ?[]const usize, nacv: *Matrix(T)) !void {
            try pot.ab_initio.updateGradients(&self.V, &self.grad_H, nacv, r, states);

            const n = pot.nstate();

            for (0..r.nrow()) |i| {
                self.copyAbInitioEnergies(i, n);

                for (0..n) |k| for (0..n) |l| {
                    self.U.ptr(i, k * n + l).* = if (k == l) 1 else 0;
                };

                for (0..r.ncol()) |j| for (0..n) |k| for (k + 1..n) |l| {
                    const off = j * n * n;

                    const value = (self.W.at(i, l) - self.W.at(i, k)) * nacv.at(i, off + k * n + l);

                    self.grad_H.ptr(i, off + k * n + l).*, self.grad_H.ptr(i, off + l * n + k).* = .{ value, value };
                };
            }
        }

        /// Refreshes the active-state force after an ab initio surface hop.
        pub fn updateAbInitioAfterHop(self: *@This(), r: Matrix(T), pot: *Potential(T), i: usize, state: usize) !void {
            try pot.ab_initio.updateTrajectoryGradient(&self.V, &self.grad_H, r, i, state);

            self.copyAbInitioEnergies(i, pot.nstate());
        }

        /// Evaluates Hamiltonian derivatives by automatic differentiation in the already selected electronic basis.
        pub fn evaluateModelGradients(self: *@This(), r: Matrix(T), pot: Potential(T), time: T) !void {
            const nstate = pot.nstate();

            for (0..r.nrow()) |i| for (0..r.ncol()) |j| {
                for (0..r.ncol()) |k| {
                    self.r_dual.ptr(i, k).* = ScalarDual(T).init(r.at(i, k), if (k == j) 1 else 0);
                }

                const v_row, const r_row = .{ self.V_dual.rowSlice(i), self.r_dual.rowSlice(i) };

                try pot.evaluate(ScalarDual(T), v_row, r_row, ScalarDual(T).init(time, 0));

                if (self.adia) {
                    transformAdiabaticGradients(T, self, i, j, nstate);
                }

                if (!self.adia) {
                    for (0..nstate * nstate) |k| {
                        self.grad_H.ptr(i, j * nstate * nstate + k).* = self.V_dual.at(i, k).der;
                    }
                }
            };
        }

        /// Extracts the energies from the diagonal Hamiltonian returned by electronic structure.
        fn copyAbInitioEnergies(self: *@This(), i: usize, n: usize) void {
            for (0..n) |k| self.W.ptr(i, k).* = self.V.at(i, k * (n + 1));
        }
    };
}

/// Transforms the diabatic Hamiltonian derivative into the adiabatic basis as U^T (grad H) U.
fn transformAdiabaticGradients(comptime T: type, gb: *GradientBuffer(T), i: usize, j: usize, nstate: usize) void {
    const U = gb.U.rowMatrix(i, nstate, nstate);

    const derivatives = gb.V_dual.rowSlice(i);

    var out = Matrix(T).fromSlice(nstate, nstate, gb.grad_H.rowSlice(i)[j * nstate * nstate ..][0 .. nstate * nstate]);

    for (0..nstate) |k| for (0..nstate) |l| {
        var sum: T = 0;

        for (0..nstate) |a| for (0..nstate) |b| {
            sum += U.at(a, k) * U.at(b, l) * derivatives[a * nstate + b].der;
        };

        out.ptr(k, l).* = sum;
    };
}
