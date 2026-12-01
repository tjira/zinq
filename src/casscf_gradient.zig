//! Evaluates analytic nuclear gradients for state-averaged and state-specific CASSCF and RI-CASSCF methods.

const std = @import("std");

const Allocator = std.mem.Allocator;

const CasState = @import("casscf_orbital.zig").CasState;
const DualMatrix = @import("dual.zig").DualMatrix;
const DualTensor = @import("dual.zig").DualTensor;
const FittingDerivativeWorkspace = @import("density_fitting.zig").FittingDerivativeWorkspace;
const FittingDeriv = @import("density_fitting.zig").FittingDeriv;
const GeneralizedFockRiWorkspace = @import("casscf_orbital.zig").GeneralizedFockRiWorkspace;
const OrbitalPair = @import("casscf_orbital.zig").OrbitalPair;
const TwoElectron = @import("casscf_orbital.zig").TwoElectron;
const HartreeFockResult = @import("hartree_fock.zig").Result;
const Matrix = @import("tensor.zig").Matrix;
const Tensor = @import("tensor.zig").Tensor;
const Vector = @import("tensor.zig").Vector;

const accumulateDensityGradient = @import("slater_condon.zig").accumulateDensityGradient;
const ao2mo_1e = @import("integral_transform.zig").ao2mo_1e;
const ao2mo_2e = @import("integral_transform.zig").ao2mo_2e;
const ao2mo_3c = @import("integral_transform.zig").ao2mo_3c;
const b2ms = @import("integral_transform.zig").b2ms;
const buildActRdm = @import("reduced_density_matrix.zig").buildActRdm;
const buildGeneralizedFock = @import("casscf_orbital.zig").buildGeneralizedFock;
const buildGeneralizedFockDerivRi = @import("casscf_orbital.zig").buildGeneralizedFockDerivRi;
const buildNonRedundantPairs = @import("casscf_orbital.zig").buildNonRedundantPairs;
const buildOrbitalHessian = @import("casscf_orbital.zig").buildOrbitalHessian;
const buildStateAveragedActRdm = @import("reduced_density_matrix.zig").buildStateAveragedActRdm;
const freeMatrices = @import("tensor.zig").freeMatrices;
const gemm = @import("linear_algebra.zig").gemm;
const getrf = @import("linear_algebra.zig").getrf;
const getrs = @import("linear_algebra.zig").getrs;
const initMatrices = @import("tensor.zig").initMatrices;
const scatterSpatialToSpin = @import("integral_transform.zig").scatterSpatialToSpin;
const scatterSpatialToSpin1e = @import("integral_transform.zig").scatterSpatialToSpin1e;

/// Scratch memory buffers for evaluating non-relaxed perturbed molecular orbital coefficients.
fn NonRelaxedOrbitalWorkspace(comptime T: type) type {
    return struct {
        temp: Matrix(T),
        S_mo: Matrix(T),

        /// Allocates intermediate scratch matrices for non-relaxed orbital coefficient evaluation.
        pub fn init(nbf: usize, nmo: usize, gpa: Allocator) !@This() {
            var temp = try Matrix(T).init(nbf, nmo, gpa);
            errdefer temp.deinit(gpa);

            var S_mo = try Matrix(T).init(nmo, nmo, gpa);
            errdefer S_mo.deinit(gpa);

            return .{ .temp = temp, .S_mo = S_mo };
        }

        /// Deallocates intermediate scratch matrices.
        pub fn deinit(self: *@This(), gpa: Allocator) void {
            self.S_mo.deinit(gpa);
            self.temp.deinit(gpa);
        }

        /// Evaluates non-relaxed perturbed coefficients dC = -0.5 * C * (C^T * dS * C).
        pub fn evaluate(self: *@This(), dC: *Matrix(T), C: Matrix(T), dS_ao: Matrix(T)) void {
            gemm(T, &self.temp, dS_ao, C, 1, 0, false, false);

            gemm(T, &self.S_mo, C, self.temp, 1, 0, true, false);

            gemm(T, dC, C, self.S_mo, -0.5, 0, false, false);
        }
    };
}

/// Converged SA-CASSCF orbitals, MO integrals, and full CI eigenpairs defining the coupled-perturbed MCSCF response problem.
fn ResponseContext(comptime T: type) type {
    return struct {
        cas: CasState(T),

        h_mo: Matrix(T),
        E_ci: Vector(T),
        C_ci: Matrix(T),

        two_e: TwoElectron(T),

        pairs: []const OrbitalPair,

        /// Evaluates the orbital gradient g_k = 2(F_pq - F_qp) of the symmetrized transition RDMs between CI eigenvectors I and J.
        pub fn orbitalGradient(self: @This(), g: *Matrix(T), states: [2]usize, gpa: Allocator) !void {
            const sp = self.cas.space;

            var D, var d = try buildActRdm(T, self.cas.dets, self.C_ci, states, sp.ncore, sp.nact, gpa);

            defer {
                D.deinit(gpa);
                d.deinit(gpa);
            }

            try self.orbitalGradientFromRdm(g, D, d, gpa);
        }

        /// Evaluates the orbital gradient g_k = 2(F_pq - F_qp) of the generalized Fock matrix built from the active RDMs D and d.
        pub fn orbitalGradientFromRdm(self: @This(), g: *Matrix(T), D: Matrix(T), d: Tensor(T, 4), gpa: Allocator) !void {
            const nmo = self.cas.space.nmo;

            var F = try Matrix(T).init(nmo, nmo, gpa);
            defer F.deinit(gpa);

            switch (self.two_e) {
                inline else => |t| try buildGeneralizedFock(T, &F, self.h_mo, t, D, d, self.cas.space, gpa),
            }

            for (self.pairs, 0..) |pair, k| g.ptr(k, 0).* = 2 * (F.at(pair.p, pair.q) - F.at(pair.q, pair.p));
        }
    };
}

/// CI rotation between eigenvectors I and J with weight difference dw, gap dE, and orbital gradient g of their transition RDMs.
fn CiRotation(comptime T: type) type {
    return struct {
        I: usize,
        J: usize,

        dw: T,
        dE: T,

        g: Matrix(T),
    };
}

/// CP-MCSCF solver that folds the diagonal CI-CI block of the SA-CASSCF Hessian into the orbital Hessian by a Schur complement.
fn CpMcscf(comptime T: type) type {
    return struct {
        ctx: ResponseContext(T),

        A_LU: Matrix(T),

        ipiv: []i32,

        rots: std.ArrayList(CiRotation(T)),

        /// Builds A + sum_IJ 2(w_I - w_J) / (E_J - E_I) g_IJ g_IJ^T from the SA orbital Hessian A and LU-factorizes it.
        pub fn init(ctx: ResponseContext(T), rdm_sa: anytype, gpa: Allocator) !@This() {
            const nrot = ctx.pairs.len;

            var A_LU = try Matrix(T).initZero(nrot, nrot, gpa);
            errdefer A_LU.deinit(gpa);

            const ipiv = try gpa.alloc(i32, nrot);
            errdefer gpa.free(ipiv);

            var rots = try collectRotations(ctx, gpa);
            errdefer freeRotations(&rots, gpa);

            switch (ctx.two_e) {
                inline else => |t| try buildOrbitalHessian(T, &A_LU, ctx.h_mo, t, rdm_sa, ctx.pairs, ctx.cas.space, gpa),
            }

            for (rots.items) |rot| gemm(T, &A_LU, rot.g, rot.g, 2 * rot.dw / rot.dE, 1, false, true);

            try getrf(T, &A_LU, ipiv);

            return .{ .ctx = ctx, .A_LU = A_LU, .ipiv = ipiv, .rots = rots };
        }

        /// Frees the factorized Hessian, pivots, and CI rotation gradients.
        pub fn deinit(self: *@This(), gpa: Allocator) void {
            freeRotations(&self.rots, gpa);

            gpa.free(self.ipiv);

            self.A_LU.deinit(gpa);
        }

        /// Solves A_eff Z = -g_s and adds the CI multiplier density z_IJ (w_I - w_J)(c_I c_J^T + c_J c_I^T), z_IJ = g_IJ.Z / dE, to X.
        pub fn solve(self: @This(), Z: *Matrix(T), X: *Matrix(T), s: usize, gpa: Allocator) !void {
            var neg_g = try Matrix(T).init(self.ctx.pairs.len, 1, gpa);
            defer neg_g.deinit(gpa);

            try self.ctx.orbitalGradient(&neg_g, .{ s, s }, gpa);

            for (neg_g.data) |*x| x.* = -x.*;

            try getrs(T, Z, self.A_LU, self.ipiv, neg_g);

            for (self.rots.items) |rot| {
                var z: T = 0;

                for (rot.g.data, Z.data) |a, b| z += a * b;

                addSymmetricOuter(T, X, self.ctx.C_ci, .{ rot.I, rot.J }, rot.dw * z / rot.dE);
            }
        }

        /// Enumerates CI rotations I < J with w_I != w_J and nonzero orbital coupling, subtracting the RDM-free core gradient.
        fn collectRotations(ctx: ResponseContext(T), gpa: Allocator) !std.ArrayList(CiRotation(T)) {
            const w, const nrot, const sp = .{ ctx.cas.weights, ctx.pairs.len, ctx.cas.space };

            var rots: std.ArrayList(CiRotation(T)) = .empty;
            errdefer freeRotations(&rots, gpa);

            var g_core = try Matrix(T).init(nrot, 1, gpa);
            defer g_core.deinit(gpa);

            var D_zero = try Matrix(T).initZero(sp.nact, sp.nact, gpa);
            defer D_zero.deinit(gpa);

            var d_zero = try Tensor(T, 4).initZero(.{ sp.nact, sp.nact, sp.nact, sp.nact }, gpa);
            defer d_zero.deinit(gpa);

            try ctx.orbitalGradientFromRdm(&g_core, D_zero, d_zero, gpa);

            for (0..w.len) |I| for (I + 1..ctx.C_ci.ncol()) |J| {
                const dw = w[I] - if (J < w.len) w[J] else 0;

                if (dw == 0) continue;

                var g = try Matrix(T).init(nrot, 1, gpa);
                errdefer g.deinit(gpa);

                try ctx.orbitalGradient(&g, .{ I, J }, gpa);

                var gmax: T = 0;

                for (g.data, g_core.data) |*x, c| {
                    x.* -= c;

                    gmax = @max(gmax, @abs(x.*));
                }

                if (gmax < 1e-12) {
                    g.deinit(gpa);

                    continue;
                }

                const dE = ctx.E_ci.at(J) - ctx.E_ci.at(I);

                if (@abs(dE) < 1e-8) {
                    std.log.err("DEGENERATE CI STATES '{d}' AND '{d}' COUPLE TO THE ORBITALS IN THE SA-CASSCF RESPONSE", .{ I, J });

                    return error.InvalidInput;
                }

                try rots.append(gpa, .{ .I = I, .J = J, .dw = dw, .dE = dE, .g = g });
            };

            return rots;
        }

        /// Frees the orbital gradients of all CI rotations and the rotation list.
        fn freeRotations(rots: *std.ArrayList(CiRotation(T)), gpa: Allocator) void {
            for (rots.items) |*rot| rot.g.deinit(gpa);

            rots.deinit(gpa);
        }
    };
}

/// Computes analytic CASSCF state gradients from CI eigenpairs ci = (E, C) by dual number differentiation and orbital-CI CP-MCSCF response.
pub fn calculateCasscfGradient(comptime T: type, hfres: HartreeFockResult(T), C: Matrix(T), ci: anytype, cas: CasState(T), states: []const u32, gpa: Allocator) ![]Matrix(T) {
    const dets, const weights, const space, const C_ci = .{ cas.dets, cas.weights, cas.space, ci[1] };

    const grads = try initMatrices(T, states.len, hfres.ints.sys.atoms.len, 3, gpa);
    errdefer freeMatrices(T, grads, gpa);

    var grad_nuc = try hfres.ints.sys.nuclearRepulsionGradient(gpa);
    defer grad_nuc.deinit(gpa);

    for (grads) |g| @memcpy(g.data, grad_nuc.data);

    const natoms, const nocc = .{ hfres.ints.sys.atoms.len, space.nocc() };

    const nbf, const nmo, const nsp = .{ C.nrow(), space.nmo, 2 * nocc };

    const pairs = try buildNonRedundantPairs(space, gpa);
    defer gpa.free(pairs);

    var D_act_sa, var d_act_sa = try buildStateAveragedActRdm(T, dets, C_ci, weights, space.ncore, space.nact, gpa);

    defer {
        D_act_sa.deinit(gpa);
        d_act_sa.deinit(gpa);
    }

    const is_ri, const naux: usize = .{ hfres.ints.B != null, if (hfres.ints.B) |B| B.shape[2] else 0 };

    const relax = weights.len > 1 and pairs.len > 0;

    var h_mo_conv = try Matrix(T).init(nmo, nmo, gpa);
    defer h_mo_conv.deinit(gpa);

    try ao2mo_1e(T, &h_mo_conv, hfres.ints.H.?, C, gpa);

    var two_e_conv: ?TwoElectron(T) = if (relax) try TwoElectron(T).transform(hfres.ints, C, gpa) else null;
    defer if (two_e_conv) |*t| t.deinit(gpa);

    const Z = try initMatrices(T, states.len, pairs.len, 1, gpa);
    defer freeMatrices(T, Z, gpa);

    const X = try initMatrices(T, states.len, dets.len, dets.len, gpa);
    defer freeMatrices(T, X, gpa);

    for (states, X) |s, *x| addSymmetricOuter(T, x, C_ci, .{ s, s }, 0.5);

    if (two_e_conv) |two_e| {
        const ctx: ResponseContext(T) = .{ .h_mo = h_mo_conv, .two_e = two_e, .cas = cas, .E_ci = ci[0], .C_ci = C_ci, .pairs = pairs };

        var cp = try CpMcscf(T).init(ctx, .{ D_act_sa, d_act_sa }, gpa);
        defer cp.deinit(gpa);

        for (states, Z, X) |s, *z, *x| try cp.solve(z, x, s, gpa);
    }

    var deriv_ws: ?FittingDerivativeWorkspace(T) = null;

    if (is_ri) {
        deriv_ws = try FittingDerivativeWorkspace(T).init(hfres.ints.J.?, hfres.ints.B.?.shape, gpa);
    }

    defer if (deriv_ws) |*w| w.deinit(gpa);

    var fock_ws: ?GeneralizedFockRiWorkspace(T) = null;

    if (two_e_conv) |two_e| if (two_e == .ri) {
        fock_ws = try GeneralizedFockRiWorkspace(T).init(two_e.ri, D_act_sa, d_act_sa, space, gpa);
    };

    defer if (fock_ws) |*w| w.deinit(gpa);

    var unrel_ws = try NonRelaxedOrbitalWorkspace(T).init(nbf, nmo, gpa);
    defer unrel_ws.deinit(gpa);

    var dC = try Matrix(T).init(nbf, nmo, gpa);
    defer dC.deinit(gpa);

    var h_mo_d = try DualMatrix(T).init(nmo, nmo, gpa);
    defer h_mo_d.deinit(gpa);

    var B_mo_d: DualTensor(T, 3) = undefined;
    var g_mo_d: DualTensor(T, 4) = undefined;
    var g_ms_d: DualTensor(T, 4) = undefined;

    var g_ms: Tensor(T, 4) = undefined;

    if (is_ri) {
        B_mo_d = try DualTensor(T, 3).initZero(.{ nmo, nmo, naux }, gpa);

        g_ms_d = try DualTensor(T, 4).initZero(.{ nsp, nsp, nsp, nsp }, gpa);
    }

    if (!is_ri) {
        g_mo_d = try DualTensor(T, 4).init(.{ nmo, nmo, nmo, nmo }, gpa);

        g_ms = try Tensor(T, 4).initZero(.{ nsp, nsp, nsp, nsp }, gpa);
    }

    defer {
        if (is_ri) {
            B_mo_d.deinit(gpa);
            g_ms_d.deinit(gpa);
        }

        if (!is_ri) {
            g_mo_d.deinit(gpa);

            g_ms.deinit(gpa);
        }
    }

    var h_ms = try Matrix(T).initZero(nsp, nsp, gpa);
    defer h_ms.deinit(gpa);

    var dF_gen = try Matrix(T).initZero(nmo, nmo, gpa);
    defer dF_gen.deinit(gpa);

    for (0..3 * natoms) |coord| {
        unrel_ws.evaluate(&dC, C, hfres.ints.dS.?.slice(coord).asMatrix());

        const C_d = DualMatrix(T).fromMatrices(C, dC);

        try ao2mo_1e(T, &h_mo_d, DualMatrix(T).fromMatrices(hfres.ints.H.?, hfres.ints.dH.?.slice(coord).asMatrix()), C_d, gpa);

        h_ms.zero();

        scatterSpatialToSpin1e(&h_ms, h_mo_d.der, nocc);

        if (is_ri) {
            try ao2mo_3c(T, &B_mo_d, try deriv_ws.?.evaluateCoord(hfres.ints, coord, gpa), C_d, gpa);

            try b2ms(T, &g_ms_d, B_mo_d, gpa);
        }

        if (!is_ri) {
            try ao2mo_2e(T, &g_mo_d, DualTensor(T, 4).fromTensors(hfres.ints.g.?, hfres.ints.dg.?.slice(coord)), C_d, gpa);

            g_ms.zero();

            scatterSpatialToSpin(&g_ms, g_mo_d.der, nocc);
        }

        accumulateDensityGradient(T, grads, coord, X, dets, h_ms, if (is_ri) g_ms_d.der else g_ms);

        if (relax) {
            if (is_ri) {
                const f_deriv: FittingDeriv(T) = .{ .B = two_e_conv.?.ri, .dB = B_mo_d.der };

                try buildGeneralizedFockDerivRi(T, &dF_gen, h_mo_d.der, f_deriv, .{ D_act_sa, d_act_sa }, space, fock_ws.?, gpa);
            }

            if (!is_ri) {
                try buildGeneralizedFock(T, &dF_gen, h_mo_d.der, g_mo_d.der, D_act_sa, d_act_sa, space, gpa);
            }

            for (Z, grads) |z, *g| {
                var resp: T = 0;

                for (pairs, 0..) |pair, k| resp += z.at(k, 0) * 2 * (dF_gen.at(pair.p, pair.q) - dF_gen.at(pair.q, pair.p));

                g.ptr(coord / 3, coord % 3).* -= resp;
            }
        }
    }

    return grads;
}

/// Adds scale * (c_I c_J^T + c_J c_I^T) of CI eigenvector columns I and J to the symmetric determinant-space density X.
fn addSymmetricOuter(comptime T: type, X: *Matrix(T), C_ci: Matrix(T), states: [2]usize, scale: T) void {
    const I, const J = states;

    for (0..X.nrow()) |m| for (0..X.ncol()) |n| {
        X.ptr(m, n).* += scale * (C_ci.at(m, I) * C_ci.at(n, J) + C_ci.at(m, J) * C_ci.at(n, I));
    };
}
