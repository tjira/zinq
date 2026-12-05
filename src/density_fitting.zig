//! Implements auxiliary basis metric inversion and 3-center integral transformations for density fitting.

const std = @import("std");

const Allocator = std.mem.Allocator;

const DualTensor = @import("dual.zig").DualTensor;
const Matrix = @import("tensor.zig").Matrix;
const Tensor = @import("tensor.zig").Tensor;
const Vector = @import("tensor.zig").Vector;

const copyBlock = @import("tensor.zig").copyBlock;

const dot = @import("linear_algebra.zig").dot;
const foldSpinDensity = @import("spin_analysis.zig").foldSpinDensity;
const gemm = @import("linear_algebra.zig").gemm;
const gemv = @import("linear_algebra.zig").gemv;
const geru = @import("linear_algebra.zig").geru;
const assembleMatrixFunction = @import("linear_algebra.zig").assembleMatrixFunction;
const syevd = @import("linear_algebra.zig").syevd;
const truncatedInvSqrt = @import("linear_algebra.zig").truncatedInvSqrt;

/// Relative and absolute cutoffs below which eigenvalues of the Coulomb metric are discarded as linearly dependent.
const METRIC_RTOL = 1e-10;
const METRIC_ATOL = 1e-14;

/// Configuration flags selecting memory allocation for density fitting workspace buffers.
pub const RiFlags = struct {
    exchange: bool = false,
    generalized: bool = false,
    response: bool = false,
};

/// Auxiliary Coulomb integral classes to make available: metric J, 3-center I, fitted tensor B, and the nuclear derivatives of J and I.
pub const FittingRequest = struct {
    metric: bool = false,
    three_center: bool = false,
    fitted: bool = false,
    metric_d1: bool = false,
    three_center_d1: bool = false,
};

/// Spectral decomposition and inverse square root of the auxiliary Coulomb metric.
pub fn MetricDecomposition(comptime T: type) type {
    return struct {
        J_inv_half: Matrix(T),

        U: Matrix(T),
        W: Vector(T),

        /// Decomposes the auxiliary Coulomb metric into eigenvectors, eigenvalues, and inverse square root.
        pub fn init(J: Matrix(T), gpa: Allocator) !@This() {
            const naux = J.nrow();

            var W = try Vector(T).init(naux, gpa);
            errdefer W.deinit(gpa);

            var U = try Matrix(T).init(naux, naux, gpa);
            errdefer U.deinit(gpa);

            var J_inv_half = try Matrix(T).init(naux, naux, gpa);
            errdefer J_inv_half.deinit(gpa);

            try syevd(T, &W, &U, J);

            try assembleMatrixFunction(T, &J_inv_half, U, W, truncatedInvSqrt(T), metricCutoff(T, W), gpa);

            return .{ .J_inv_half = J_inv_half, .U = U, .W = W };
        }

        /// Deallocates the decomposed metric matrices and eigenvalue vector.
        pub fn deinit(self: *@This(), gpa: Allocator) void {
            self.J_inv_half.deinit(gpa);

            self.U.deinit(gpa);
            self.W.deinit(gpa);
        }

        /// Returns true if the spectral cutoff discards a linearly dependent auxiliary direction of the Coulomb metric.
        pub fn truncated(self: @This()) bool {
            return std.mem.min(T, self.W.data) <= metricCutoff(T, self.W);
        }
    };
}

/// Holds 3-center density fitting integrals and their nuclear derivative tensor.
pub fn FittingDeriv(comptime T: type) type {
    return struct { B: Tensor(T, 3), dB: Tensor(T, 3) };
}

/// Scratch memory buffers and decomposed metric for density fitting derivative evaluation.
pub fn FittingDerivativeWorkspace(comptime T: type) type {
    return struct {
        decomp: MetricDecomposition(T),

        M_kernel: Matrix(T),
        dB_ao: Tensor(T, 3),

        dJ_inv_half: Matrix(T),

        /// Allocates metric decomposition and intermediate scratch matrices for fitting derivatives.
        pub fn init(J: Matrix(T), B_shape: [3]usize, gpa: Allocator) !@This() {
            const naux = J.nrow();

            var decomp = try MetricDecomposition(T).init(J, gpa);
            errdefer decomp.deinit(gpa);

            var M_kernel = try buildMetricDerivKernel(T, decomp.W, gpa);
            errdefer M_kernel.deinit(gpa);

            var dJ_inv_half = try Matrix(T).init(naux, naux, gpa);
            errdefer dJ_inv_half.deinit(gpa);

            var dB_ao = try Tensor(T, 3).initZero(B_shape, gpa);
            errdefer dB_ao.deinit(gpa);

            return .{ .decomp = decomp, .M_kernel = M_kernel, .dJ_inv_half = dJ_inv_half, .dB_ao = dB_ao };
        }

        /// Deallocates all decomposed metrics and scratch matrices.
        pub fn deinit(self: *@This(), gpa: Allocator) void {
            self.dB_ao.deinit(gpa);

            self.dJ_inv_half.deinit(gpa);

            self.M_kernel.deinit(gpa);

            self.decomp.deinit(gpa);
        }

        /// Evaluates metric and 3-center integral derivatives for a given nuclear coordinate.
        pub fn evaluate(self: *@This(), dJ_coord: Matrix(T), dI_coord: Tensor(T, 3), I_3c: Tensor(T, 3), gpa: Allocator) !void {
            try evaluateMetricDeriv(T, &self.dJ_inv_half, dJ_coord, self.decomp.U, self.M_kernel, gpa);

            evaluateFittingTensorDeriv(T, &self.dB_ao, dI_coord, I_3c, self.decomp.J_inv_half, self.dJ_inv_half);
        }

        /// Evaluates 3-center fitting tensor derivatives for a Cartesian coordinate and returns a dual tensor.
        pub fn evaluateCoord(self: *@This(), ints: anytype, coord: usize, gpa: Allocator) !DualTensor(T, 3) {
            try self.evaluate(ints.dJ.?.slice(coord).asMatrix(), ints.dI.?.slice(coord), ints.I.?, gpa);

            return DualTensor(T, 3).fromTensors(ints.B.?, self.dB_ao);
        }
    };
}

/// Preallocated scratch buffers and auxiliary metric matrices for density fitting evaluation.
pub fn RiWorkspace(comptime T: type) type {
    return struct {
        dC_occ: ?Matrix(T) = null,
        W_resp: ?Matrix(T) = null,

        C_occ: ?Matrix(T) = null,
        P_tot: ?Vector(T) = null,
        q_aux: ?Vector(T) = null,
        q_der: ?Vector(T) = null,
        v_vec: ?Vector(T) = null,
        W_der: ?Matrix(T) = null,
        W_exc: ?Matrix(T) = null,

        /// Allocates intermediate tensors and auxiliary vectors for density fitting calculations.
        pub fn init(nbf: usize, naux: usize, nocc: usize, flags: RiFlags, gpa: Allocator) !@This() {
            var self: @This() = .{};
            errdefer self.deinit(gpa);

            const nspin, const nbf_sq = .{ if (flags.generalized) 2 * nbf else nbf, nbf * nbf };

            self.q_aux = try Vector(T).initZero(naux, gpa);

            if (flags.generalized) {
                self.P_tot = try Vector(T).initZero(nbf_sq, gpa);
                self.v_vec = try Vector(T).initZero(nbf_sq, gpa);
            }

            if (flags.exchange) {
                self.W_exc = try Matrix(T).initZero(nspin, nocc * naux, gpa);

                self.C_occ = try Matrix(T).initZero(nspin, nocc, gpa);
            }

            if (flags.response) {
                self.q_der = try Vector(T).initZero(naux, gpa);

                self.W_der = try Matrix(T).initZero(nspin, nocc * naux, gpa);

                self.W_resp = try Matrix(T).initZero(nspin, nocc * naux, gpa);

                self.dC_occ = try Matrix(T).initZero(nspin, nocc, gpa);
            }

            return self;
        }

        /// Deallocates all scratch tensors and auxiliary matrices stored in the density fitting workspace.
        pub fn deinit(self: *@This(), gpa: Allocator) void {
            if (self.dC_occ) |*m| m.deinit(gpa);
            if (self.W_resp) |*m| m.deinit(gpa);

            if (self.C_occ) |*m| m.deinit(gpa);
            if (self.P_tot) |*v| v.deinit(gpa);
            if (self.q_aux) |*v| v.deinit(gpa);
            if (self.q_der) |*v| v.deinit(gpa);
            if (self.v_vec) |*v| v.deinit(gpa);
            if (self.W_der) |*m| m.deinit(gpa);
            if (self.W_exc) |*m| m.deinit(gpa);
        }

        /// Contracts the 3-center density fitting tensor with the density matrix to form the Coulomb Fock contribution.
        pub fn contractCoulomb(self: *@This(), F: *Matrix(T), B: Tensor(T, 3), P: Matrix(T)) void {
            const B_mat = B.asMatrix();

            gemv(T, &self.q_aux.?, B_mat, self.foldDensity(P, B.shape[0]), 1, 0, true);

            self.addCoulomb(F, B_mat, self.q_aux.?);
        }

        /// Contracts 3-center fitting tensors with molecular orbital coefficients to form the exchange Fock matrix.
        pub fn contractExchange(self: *@This(), F: *Matrix(T), B: Tensor(T, 3), C: Matrix(T), exch_factor: T) void {
            self.updateExchange(B, C);

            const scale: T = if (C.shape[0] != B.shape[0]) -exch_factor else -2.0 * exch_factor;

            gemm(T, F, self.W_exc.?, self.W_exc.?, scale, 1, false, true);
        }

        /// Contracts 3-center fitting tensors with density and orbitals to form the Coulomb and exchange Fock matrix.
        pub fn contractFock(self: *@This(), F: *Matrix(T), B: Tensor(T, 3), P: Matrix(T), C: Matrix(T), exch_factor: T) void {
            self.contractCoulomb(F, B, P);

            if (exch_factor > 0) {
                self.contractExchange(F, B, C, exch_factor);
            }
        }

        /// Contracts fitting tensors with perturbed MO coefficients to evaluate exchange response.
        pub fn contractExchangeResponse(self: *@This(), V_x: *Matrix(T), B: Tensor(T, 3), dC_x: Matrix(T)) void {
            copyBlock(&self.dC_occ.?, dC_x, 0, 0);

            halfTransform(T, &self.W_resp.?, self.dC_occ.?, B);

            gemm(T, V_x, self.W_resp.?, self.W_exc.?, -1.0, 1.0, false, true);
            gemm(T, V_x, self.W_exc.?, self.W_resp.?, -1.0, 1.0, false, true);
        }

        /// Contracts 3-center fitting tensors with response density and perturbed orbitals, exchange only when allocated.
        pub fn contractResponseHessian(self: *@This(), V_x: *Matrix(T), B: Tensor(T, 3), P_x: Matrix(T), dC_x: Matrix(T)) void {
            self.contractCoulomb(V_x, B, P_x);

            if (self.W_exc != null) self.contractExchangeResponse(V_x, B, dC_x);
        }

        /// Contracts fitting tensor derivatives with density and orbitals to form the 2e Fock response, exchange only when allocated.
        pub fn contractFockDerivative(self: *@This(), F_x: *Matrix(T), B: Tensor(T, 3), dB: Tensor(T, 3), P: Matrix(T), C: Matrix(T)) void {
            const B_mat, const dB_mat, const P_vec = .{ B.asMatrix(), dB.asMatrix(), self.foldDensity(P, B.shape[0]) };

            gemv(T, &self.q_aux.?, B_mat, P_vec, 1, 0, true);

            gemv(T, &self.q_der.?, dB_mat, P_vec, 1, 0, true);

            self.addCoulomb(F_x, dB_mat, self.q_aux.?);

            self.addCoulomb(F_x, B_mat, self.q_der.?);

            if (self.W_exc == null) return;

            copyBlock(&self.C_occ.?, C, 0, 0);

            halfTransform(T, &self.W_der.?, self.C_occ.?, dB);

            gemm(T, F_x, self.W_der.?, self.W_exc.?, -1.0, 1.0, false, true);
            gemm(T, F_x, self.W_exc.?, self.W_der.?, -1.0, 1.0, false, true);
        }

        /// Contracts 3-center and 2-center derivative integrals with density and fitting coefficients for gradients.
        pub fn contractGradient(self: *@This(), G: *Matrix(T), ints: anytype, C: Matrix(T), P: Matrix(T), exch_factor: T, gpa: Allocator) !void {
            const nbf, const naux, const nat = .{ ints.B.?.shape[0], ints.J.?.nrow(), G.nrow() };

            const nbf_sq = nbf * nbf;

            var decomp = try MetricDecomposition(T).init(ints.J.?, gpa);
            defer decomp.deinit(gpa);

            const J_inv_half = decomp.J_inv_half;

            const B_mat = ints.B.?.asMatrix();

            var w_aux = try Vector(T).initZero(naux, gpa);
            defer w_aux.deinit(gpa);

            const P_vec = self.foldDensity(P, nbf);

            gemv(T, &self.q_aux.?, B_mat, P_vec, 1, 0, true);

            gemv(T, &w_aux, J_inv_half, self.q_aux.?, 1, 0, false);

            var Y = try Matrix(T).initZero(nbf_sq, naux, gpa);
            defer Y.deinit(gpa);

            geru(T, &Y, P_vec, w_aux, 1.0);

            var Z = try Matrix(T).initZero(naux, naux, gpa);
            defer Z.deinit(gpa);

            geru(T, &Z, w_aux, w_aux, -0.5);

            var Y_fitted = if (decomp.truncated()) try Matrix(T).initZero(nbf_sq, naux, gpa) else null;
            defer if (Y_fitted) |*y| y.deinit(gpa);

            if (Y_fitted) |*y| geru(T, y, P_vec, self.q_aux.?, 1);

            if (exch_factor > 0) {
                self.updateExchange(ints.B.?, C);

                const nocc = self.C_occ.?.shape[1];

                var B_mo = try Matrix(T).initZero(nocc, nocc * naux, gpa);
                defer B_mo.deinit(gpa);

                gemm(T, &B_mo, self.C_occ.?, self.W_exc.?, 1, 0, true, false);

                const B_mo_mat = B_mo.reshape(nocc * nocc, naux);

                var w_mo = try Matrix(T).initZero(nocc * nocc, naux, gpa);
                defer w_mo.deinit(gpa);

                gemm(T, &w_mo, B_mo_mat, J_inv_half, 1, 0, false, false);

                const z_factor: T = if (P.shape[0] != nbf) 0.5 * exch_factor else 2.0 * exch_factor;

                gemm(T, &Z, w_mo, w_mo, z_factor, 1.0, true, false);

                var D_exc = try Matrix(T).init(nbf_sq, naux, gpa);
                defer D_exc.deinit(gpa);

                const y_factor: T = if (P.shape[0] != nbf) exch_factor else 4.0 * exch_factor;

                var T_all = try Matrix(T).init(nocc, nbf * naux, gpa);
                defer T_all.deinit(gpa);

                var D_flat = D_exc.reshape(nbf, nbf * naux);

                for (0..self.C_occ.?.nrow() / nbf) |sigma| {
                    const C_sigma = self.C_occ.?.sliceRows(sigma * nbf, nbf);

                    for (0..nocc) |i| {
                        var T_i = T_all.rowMatrix(i, nbf, naux);

                        gemm(T, &T_i, C_sigma, B_mo_mat.sliceRows(i * nocc, nocc), 1, 0, false, false);
                    }

                    gemm(T, &D_flat, C_sigma, T_all, y_factor, if (sigma == 0) 0 else 1, false, false);
                }

                gemm(T, &Y, D_exc, J_inv_half, -1.0, 1.0, false, false);

                if (Y_fitted) |y| for (y.data, D_exc.data) |*v, d| {
                    v.* -= d;
                };
            }

            if (Y_fitted) |y| try contractTruncatedMetricAdjoint(T, &Z, decomp, ints.I.?.asMatrix(), y, gpa);

            const Y_vec = Y.asVector();
            const Z_vec = Z.asVector();

            for (0..nat) |A_atom| for (0..3) |alpha| {
                const coord = 3 * A_atom + alpha;

                const dI_vec = ints.dI.?.slice(coord).asVector();
                const dJ_vec = ints.dJ.?.slice(coord).asVector();

                G.ptr(A_atom, alpha).* += dot(T, Y_vec, dI_vec) + dot(T, Z_vec, dJ_vec);
            };
        }

        /// Transforms 3-center fitting tensors to half-MO basis scratch buffers.
        pub fn updateExchange(self: *@This(), B: Tensor(T, 3), C: Matrix(T)) void {
            copyBlock(&self.C_occ.?, C, 0, 0);

            halfTransform(T, &self.W_exc.?, self.C_occ.?, B);
        }

        /// Adds the fitted Coulomb matrix B q to F, to both diagonal spin blocks when F is a generalized spin-orbital matrix.
        fn addCoulomb(self: *@This(), F: *Matrix(T), B_mat: Matrix(T), q: Vector(T)) void {
            const nbf = std.math.sqrt(B_mat.nrow());

            if (F.nrow() == nbf) {
                var F_vec = F.asVector();

                return gemv(T, &F_vec, B_mat, q, 1, 1, false);
            }

            const v_vec = &self.v_vec.?;

            gemv(T, v_vec, B_mat, q, 1, 0, false);

            for (0..nbf) |mu| for (0..nbf) |nu| {
                F.ptr(mu, nu).* += v_vec.at(mu * nbf + nu);

                F.ptr(mu + nbf, nu + nbf).* += v_vec.at(mu * nbf + nu);
            };
        }

        /// Returns the spatial density as a flat vector, summing the alpha-alpha and beta-beta blocks of a generalized density.
        fn foldDensity(self: *@This(), P: Matrix(T), nbf: usize) Vector(T) {
            if (P.shape[0] == nbf) return P.asVector();

            foldSpinDensity(T, self.P_tot.?.data, P, nbf);

            return self.P_tot.?;
        }
    };
}

/// Fitting integrals of a Hartree-Fock reference (JK basis) set aside while a correlated method fits its terms in another (RI-C) basis.
pub fn ReferenceFitting(comptime T: type) type {
    return struct {
        J: ?Matrix(T) = null,

        I: ?Tensor(T, 3) = null,
        B: ?Tensor(T, 3) = null,

        dJ: ?Tensor(T, 3) = null,
        dI: ?Tensor(T, 4) = null,
        dB: ?Tensor(T, 4) = null,

        J_inv_half: ?Matrix(T) = null,

        /// Frees the set-aside reference fitting integrals.
        pub fn deinit(self: *@This(), gpa: Allocator) void {
            inline for (@typeInfo(@This()).@"struct".field_names) |field| if (@field(self, field)) |*integrals| integrals.deinit(gpa);
        }

        /// Returns a non-owning copy of the integrals with the reference fitting tensors in place of the correlated ones, or ints if none.
        pub fn view(self: @This(), ints: anytype) @TypeOf(ints) {
            if (self.B == null) return ints;

            var ref = ints;

            inline for (@typeInfo(@This()).@"struct".field_names) |field| @field(ref, field) = @field(self, field);

            return ref;
        }
    };
}

/// Evaluates the auxiliary Coulomb integrals of a correlated method, returning those of a reference fitted in another auxiliary basis.
pub fn buildFittingIntegrals(comptime T: type, ints: anytype, aux_basis: []const u8, ref_basis: ?[]const u8, needs_derivs: bool, nthreads: usize, gpa: Allocator) !ReferenceFitting(T) {
    const req: FittingRequest = .{
        .metric = true,
        .three_center = needs_derivs,
        .fitted = true,
        .metric_d1 = needs_derivs,
        .three_center_d1 = needs_derivs,
    };

    var ref: ReferenceFitting(T) = .{};
    errdefer ref.deinit(gpa);

    if (ref_basis != null and !std.mem.eql(u8, ref_basis.?, aux_basis)) {
        inline for (@typeInfo(ReferenceFitting(T)).@"struct".field_names) |field| {
            @field(ref, field) = @field(ints, field);

            @field(ints, field) = null;
        }
    }

    try ensureFittingIntegrals(T, ints, aux_basis, req, nthreads, gpa);

    return ref;
}

/// Computes the still missing requested auxiliary Coulomb classes (P|Q), (pq|P), B = (pq|Q)J^{-1/2}, and their derivatives.
pub fn ensureFittingIntegrals(comptime T: type, ints: anytype, aux_basis: []const u8, req: FittingRequest, nthreads: usize, gpa: Allocator) !void {
    const need_fit = req.fitted and ints.B == null;

    if ((req.metric or need_fit) and ints.J == null) ints.J = try ints.sys.coulomb2c(aux_basis, nthreads, gpa);

    if ((req.three_center or need_fit) and ints.I == null) ints.I = try ints.sys.coulomb3c(aux_basis, nthreads, gpa);

    if (need_fit) {
        if (ints.J_inv_half == null) ints.J_inv_half = try inverseSqrtMetric(T, ints.J.?, gpa);

        ints.B = try Tensor(T, 3).initZero(ints.I.?.shape, gpa);

        contractMetric(T, &ints.B.?, ints.I.?, ints.J_inv_half.?);
    }

    if (req.metric_d1 and ints.dJ == null) ints.dJ = try ints.sys.coulomb2cD1(aux_basis, nthreads, gpa);

    if (req.three_center_d1 and ints.dI == null) ints.dI = try ints.sys.coulomb3cD1(aux_basis, nthreads, gpa);
}

/// Evaluates the Daleckii-Krein divided differences (f(w_p) - f(w_q))/(w_p - w_q) of the truncated inverse square root f.
pub fn buildMetricDerivKernel(comptime T: type, W: Vector(T), gpa: Allocator) !Matrix(T) {
    const naux, const cutoff, const f = .{ W.shape[0], metricCutoff(T, W), truncatedInvSqrt(T) };

    var M = try Matrix(T).init(naux, naux, gpa);

    for (0..naux) |p| for (p..naux) |q| {
        const wp, const wq = .{ W.at(p), W.at(q) };

        const fp, const fq = .{ f(wp, cutoff), f(wq, cutoff) };

        const kernel = if (fp > 0 and fq > 0) -fp * fq / (@sqrt(wp) + @sqrt(wq)) else if (fp == fq) 0 else (fp - fq) / (wp - wq);

        M.ptr(p, q).*, M.ptr(q, p).* = .{ kernel, kernel };
    };

    return M;
}

/// Contracts 3-center Coulomb integrals with the inverse square root of the auxiliary metric using BLAS gemm.
pub fn contractMetric(comptime T: type, B_ao: *Tensor(T, 3), I_3c: Tensor(T, 3), J_inv_half: Matrix(T)) void {
    const I_mat = I_3c.asMatrix();

    var B_mat = B_ao.asMatrix();

    gemm(T, &B_mat, I_mat, J_inv_half, 1, 0, false, false);
}

/// Contracts 3-center integral and metric derivatives to evaluate fitting tensor gradient.
pub fn evaluateFittingTensorDeriv(comptime T: type, dB_ao: *Tensor(T, 3), dI_3c: Tensor(T, 3), I_3c: Tensor(T, 3), J_inv_half: Matrix(T), dJ_inv_half: Matrix(T)) void {
    const I_mat, const dI_mat = .{ I_3c.asMatrix(), dI_3c.asMatrix() };

    var dB_mat = dB_ao.asMatrix();

    gemm(T, &dB_mat, dI_mat, J_inv_half, 1, 0, false, false);
    gemm(T, &dB_mat, I_mat, dJ_inv_half, 1, 1, false, false);
}

/// Evaluates the nuclear derivative of the inverse square root metric via Daleckii-Krein.
pub fn evaluateMetricDeriv(comptime T: type, dJ_inv_half: *Matrix(T), dJ: Matrix(T), U: Matrix(T), M: Matrix(T), gpa: Allocator) !void {
    const naux = dJ.nrow();

    var tmp1 = try Matrix(T).init(naux, naux, gpa);
    defer tmp1.deinit(gpa);

    var tmp2 = try Matrix(T).init(naux, naux, gpa);
    defer tmp2.deinit(gpa);

    gemm(T, &tmp1, U, dJ, 1, 0, true, false);

    gemm(T, &tmp2, tmp1, U, 1, 0, false, false);

    for (0..naux) |p| for (0..naux) |q| {
        tmp1.ptr(p, q).* = M.at(p, q) * tmp2.at(p, q);
    };

    gemm(T, &tmp2, U, tmp1, 1, 0, false, false);

    gemm(T, dJ_inv_half, tmp2, U, 1, 0, false, true);
}

/// Returns the symmetric inverse square root J^{-1/2} of the auxiliary Coulomb metric evaluated by diagonalization.
pub fn inverseSqrtMetric(comptime T: type, J: Matrix(T), gpa: Allocator) !Matrix(T) {
    var decomp = try MetricDecomposition(T).init(J, gpa);

    defer {
        decomp.U.deinit(gpa);
        decomp.W.deinit(gpa);
    }

    return decomp.J_inv_half;
}

/// Pulls the fitted energy derivative back through the self-adjoint Fréchet derivative of the truncated metric inverse square root.
fn contractTruncatedMetricAdjoint(comptime T: type, Z: *Matrix(T), decomp: MetricDecomposition(T), I: Matrix(T), Y: Matrix(T), gpa: Allocator) !void {
    var kernel = try buildMetricDerivKernel(T, decomp.W, gpa);
    defer kernel.deinit(gpa);

    var adjoint = try Matrix(T).init(Z.nrow(), Z.ncol(), gpa);
    defer adjoint.deinit(gpa);

    gemm(T, &adjoint, I, Y, 1, 0, true, false);

    adjoint.symmetrize();

    try evaluateMetricDeriv(T, Z, adjoint, decomp.U, kernel, gpa);
}

/// Half-transforms the fitting tensor into W[(s mu), (i P)] = sum_nu C[(s nu), i] B[mu, nu, P] for every spin block s of C.
fn halfTransform(comptime T: type, W: *Matrix(T), C_occ: Matrix(T), B: Tensor(T, 3)) void {
    const nbf, const naux, const nocc = .{ B.shape[0], B.shape[2], C_occ.ncol() };

    for (0..C_occ.nrow() / nbf) |sigma| {
        const C_sigma = C_occ.sliceRows(sigma * nbf, nbf);

        for (0..nbf) |mu| {
            var W_mu = W.rowMatrix(sigma * nbf + mu, nocc, naux);

            gemm(T, &W_mu, C_sigma, B.slice(mu).asMatrix(), 1, 0, true, false);
        }
    }
}

/// Returns the relative eigenvalue cutoff below which auxiliary metric directions are treated as linearly dependent.
fn metricCutoff(comptime T: type, W: Vector(T)) T {
    var w_max: T = 0;

    for (W.data) |w| w_max = @max(w_max, w);

    return @max(METRIC_ATOL, METRIC_RTOL * w_max);
}
