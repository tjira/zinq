//! Evaluates analytic nuclear gradients for state-averaged and state-specific CASSCF and RI-CASSCF methods.

const std = @import("std");

const Allocator = std.mem.Allocator;

const CasState = @import("casscf_orbital.zig").CasState;
const DualMatrix = @import("dual.zig").DualMatrix;
const DualTensor = @import("dual.zig").DualTensor;
const FittingDerivativeWorkspace = @import("density_fitting.zig").FittingDerivativeWorkspace;
const FittingDeriv = @import("density_fitting.zig").FittingDeriv;
const GeneralizedFockRiWorkspace = @import("casscf_orbital.zig").GeneralizedFockRiWorkspace;
const TwoElectron = @import("casscf_orbital.zig").TwoElectron;
const HartreeFockResult = @import("hartree_fock.zig").Result;
const Matrix = @import("tensor.zig").Matrix;
const Tensor = @import("tensor.zig").Tensor;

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
const slater = @import("slater_condon.zig").slater;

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

/// Computes analytic nuclear gradients of CASSCF state energies using dual number differentiation and CP-MCSCF response.
pub fn calculateCasscfGradient(comptime T: type, hfres: HartreeFockResult(T), C: Matrix(T), C_ci: Matrix(T), cas: CasState(T), states: []const u32, gpa: Allocator) ![]Matrix(T) {
    const dets, const weights, const space = .{ cas.dets, cas.weights, cas.space };

    const grads = try initMatrices(T, states.len, hfres.ints.sys.atoms.len, 3, gpa);
    errdefer freeMatrices(T, grads, gpa);

    var grad_nuc = try hfres.ints.sys.nuclearRepulsionGradient(gpa);
    defer grad_nuc.deinit(gpa);

    for (grads) |g| @memcpy(g.data, grad_nuc.data);

    const natoms, const nocc = .{ hfres.ints.sys.atoms.len, space.nocc() };

    const nbf, const nmo, const nsp = .{ C.nrow(), space.nmo, 2 * nocc };

    const pairs = try buildNonRedundantPairs(space, gpa);
    defer gpa.free(pairs);

    const nrot = pairs.len;

    var D_act_sa, var d_act_sa = try buildStateAveragedActRdm(T, dets, C_ci, weights, space.ncore, space.nact, gpa);

    defer {
        D_act_sa.deinit(gpa);
        d_act_sa.deinit(gpa);
    }

    const Z_mat = try gpa.alloc(Matrix(T), states.len);

    var z_done: usize = 0;

    defer {
        for (Z_mat[0..z_done]) |*z| z.deinit(gpa);

        gpa.free(Z_mat);
    }

    const is_ri, const naux: usize = .{ hfres.ints.B != null, if (hfres.ints.B) |B| B.shape[2] else 0 };

    const relax = weights.len > 1 and nrot > 0;

    var h_mo_conv = try Matrix(T).init(nmo, nmo, gpa);
    defer h_mo_conv.deinit(gpa);

    try ao2mo_1e(T, &h_mo_conv, hfres.ints.H.?, C, gpa);

    var two_e_conv: ?TwoElectron(T) = if (relax) try TwoElectron(T).transform(hfres.ints, C, gpa) else null;
    defer if (two_e_conv) |*t| t.deinit(gpa);

    for (states, 0..) |_, s_idx| {
        Z_mat[s_idx] = try Matrix(T).initZero(nrot, 1, gpa);

        z_done += 1;
    }

    if (two_e_conv) |two_e| {
        var A_LU = try Matrix(T).initZero(nrot, nrot, gpa);
        defer A_LU.deinit(gpa);

        switch (two_e) {
            inline else => |t| try buildOrbitalHessian(T, &A_LU, h_mo_conv, t, .{ D_act_sa, d_act_sa }, pairs, space, gpa),
        }

        const ipiv = try gpa.alloc(i32, nrot);
        defer gpa.free(ipiv);

        try getrf(T, &A_LU, ipiv);

        var F_gen_s = try Matrix(T).initZero(nmo, nmo, gpa);
        defer F_gen_s.deinit(gpa);

        var neg_g = try Matrix(T).init(nrot, 1, gpa);
        defer neg_g.deinit(gpa);

        for (states, 0..) |s, s_idx| {
            var D_s, var d_s = try buildActRdm(T, dets, C_ci, s, space.ncore, space.nact, gpa);

            defer {
                D_s.deinit(gpa);
                d_s.deinit(gpa);
            }

            switch (two_e) {
                inline else => |t| try buildGeneralizedFock(T, &F_gen_s, h_mo_conv, t, D_s, d_s, space, gpa),
            }

            for (pairs, 0..) |pair, k| {
                neg_g.ptr(k, 0).* = -2 * (F_gen_s.at(pair.p, pair.q) - F_gen_s.at(pair.q, pair.p));
            }

            try getrs(T, &Z_mat[s_idx], A_LU, ipiv, neg_g);
        }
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

    if (is_ri) {
        B_mo_d = try DualTensor(T, 3).initZero(.{ nmo, nmo, naux }, gpa);

        g_ms_d = try DualTensor(T, 4).initZero(.{ nsp, nsp, nsp, nsp }, gpa);
    }

    if (!is_ri) {
        g_mo_d = try DualTensor(T, 4).init(.{ nmo, nmo, nmo, nmo }, gpa);
    }

    defer {
        if (is_ri) {
            B_mo_d.deinit(gpa);
            g_ms_d.deinit(gpa);
        }

        if (!is_ri) {
            g_mo_d.deinit(gpa);
        }
    }

    var h_ms = try Matrix(T).initZero(nsp, nsp, gpa);
    defer h_ms.deinit(gpa);

    var g_ms = try Tensor(T, 4).initZero(.{ nsp, nsp, nsp, nsp }, gpa);
    defer g_ms.deinit(gpa);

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

        var g_ms_der: Tensor(T, 4) = undefined;

        if (is_ri) {
            g_ms_der = g_ms_d.der;
        }

        if (!is_ri) {
            g_ms_der = g_ms;
        }

        for (0..dets.len) |m| for (m..dets.len) |n| {
            const factor: T = if (m == n) 1 else 2;

            const der = slater(T, dets[m], dets[n], h_ms, g_ms_der);

            for (states, 0..) |s, s_idx| {
                grads[s_idx].ptr(coord / 3, coord % 3).* += factor * C_ci.at(m, s) * C_ci.at(n, s) * der;
            }
        };

        if (relax) {
            if (is_ri) {
                const f_deriv: FittingDeriv(T) = .{ .B = two_e_conv.?.ri, .dB = B_mo_d.der };

                try buildGeneralizedFockDerivRi(T, &dF_gen, h_mo_d.der, f_deriv, .{ D_act_sa, d_act_sa }, space, fock_ws.?, gpa);
            }

            if (!is_ri) {
                try buildGeneralizedFock(T, &dF_gen, h_mo_d.der, g_mo_d.der, D_act_sa, d_act_sa, space, gpa);
            }

            for (states, 0..) |_, s_idx| {
                var resp: T = 0;

                for (pairs, 0..) |pair, k| {
                    const B_k = 2 * (dF_gen.at(pair.p, pair.q) - dF_gen.at(pair.q, pair.p));

                    resp += Z_mat[s_idx].at(k, 0) * B_k;
                }

                grads[s_idx].ptr(coord / 3, coord % 3).* -= resp;
            }
        }
    }

    return grads;
}
