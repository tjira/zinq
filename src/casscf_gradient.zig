//! Evaluates analytic CASSCF state gradients with CP-MCSCF response and the lowest curvature of the CI-relaxed orbital Hessian.

const std = @import("std");

const Allocator = std.mem.Allocator;

const CasSpace = @import("casscf_orbital.zig").CasSpace;
const CasState = @import("casscf_orbital.zig").CasState;
const DualCoulomb = @import("analytic_gradient.zig").DualCoulomb;
const DualMatrix = @import("dual.zig").DualMatrix;
const DualTensor = @import("dual.zig").DualTensor;
const FittingDeriv = @import("density_fitting.zig").FittingDeriv;
const GeneralizedFockRiWorkspace = @import("casscf_orbital.zig").GeneralizedFockRiWorkspace;
const OrbitalPair = @import("casscf_orbital.zig").OrbitalPair;
const TwoElectron = @import("casscf_orbital.zig").TwoElectron;
const HartreeFockResult = @import("hartree_fock.zig").Result;
const Matrix = @import("tensor.zig").Matrix;
const Tensor = @import("tensor.zig").Tensor;
const Vector = @import("tensor.zig").Vector;

const accumulateDensityGradient = @import("slater_condon.zig").accumulateDensityGradient;
const ao2mo1e = @import("integral_transform.zig").ao2mo1e;
const ao2mo2e = @import("integral_transform.zig").ao2mo2e;
const ao2mo3c = @import("integral_transform.zig").ao2mo3c;
const b2ms = @import("integral_transform.zig").b2ms;
const buildActRdm = @import("reduced_density_matrix.zig").buildActRdm;
const buildGeneralizedFock = @import("casscf_orbital.zig").buildGeneralizedFock;
const buildGeneralizedFockDerivRi = @import("casscf_orbital.zig").buildGeneralizedFockDerivRi;
const buildNonRedundantPairs = @import("casscf_orbital.zig").buildNonRedundantPairs;
const buildOrbitalHessian = @import("casscf_orbital.zig").buildOrbitalHessian;
const buildStateAveragedActRdm = @import("reduced_density_matrix.zig").buildStateAveragedActRdm;
const calculateAnalyticGradient = @import("analytic_gradient.zig").calculateAnalyticGradient;
const freeMatrices = @import("tensor.zig").freeMatrices;
const gemm = @import("linear_algebra.zig").gemm;
const getrf = @import("linear_algebra.zig").getrf;
const getrs = @import("linear_algebra.zig").getrs;
const initMatrices = @import("tensor.zig").initMatrices;
const scatterSpatialToSpin = @import("integral_transform.zig").scatterSpatialToSpin;
const scatterSpatialToSpin1e = @import("integral_transform.zig").scatterSpatialToSpin1e;
const syevd = @import("linear_algebra.zig").syevd;

/// Largest element of the transition orbital gradient of a state pair below which the pair does not enter the SA-CASSCF response.
const COUPLING_MIN = 1e-12;

/// CI energy gap (Eh) below which coupled states are degenerate and their rotation in the SA-CASSCF response is undefined.
const DEGENERACY_THRESHOLD = 1e-8;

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

        /// Tells whether the CI gap vanishes, which makes the relaxation of the pair under orbital rotations undefined.
        pub fn isDegenerate(self: @This()) bool {
            return @abs(self.dE) < DEGENERACY_THRESHOLD;
        }
    };
}

/// Lowest eigenvalue of the CI-relaxed orbital Hessian and its normalized eigenvector over the non-redundant orbital pairs.
pub fn OrbitalMode(comptime T: type) type {
    return struct {
        curvature: T,

        direction: Matrix(T),

        /// Frees the eigenvector.
        pub fn deinit(self: *@This(), gpa: Allocator) void {
            self.direction.deinit(gpa);
        }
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
            const ipiv = try gpa.alloc(i32, ctx.pairs.len);
            errdefer gpa.free(ipiv);

            var rots = try collectRotations(T, ctx, gpa);
            errdefer freeRotations(T, &rots, gpa);

            for (rots.items) |rot| if (rot.isDegenerate()) {
                std.log.err("DEGENERATE CI STATES {d} AND {d} COUPLE TO THE ORBITALS IN THE SA-CASSCF RESPONSE", .{ rot.I, rot.J });

                return error.InvalidInput;
            };

            var A_LU = try buildRelaxedHessian(T, ctx, rots.items, rdm_sa, gpa);
            errdefer A_LU.deinit(gpa);

            try getrf(T, &A_LU, ipiv);

            return .{ .ctx = ctx, .A_LU = A_LU, .ipiv = ipiv, .rots = rots };
        }

        /// Frees the factorized Hessian, pivots, and CI rotation gradients.
        pub fn deinit(self: *@This(), gpa: Allocator) void {
            freeRotations(T, &self.rots, gpa);

            gpa.free(self.ipiv);

            self.A_LU.deinit(gpa);
        }

        /// Solves A_eff Z = -g_s and adds the CI multiplier density z_IJ (w_I - w_J)(c_I c_J^T + c_J c_I^T), z_IJ = g_IJ.Z / dE, to X.
        pub fn solve(self: @This(), Z: *Matrix(T), X: *Matrix(T), s: usize, gpa: Allocator) !void {
            var neg_g = try Matrix(T).init(self.ctx.pairs.len, 1, gpa);
            defer neg_g.deinit(gpa);

            try self.ctx.orbitalGradient(&neg_g, .{ s, s }, gpa);

            neg_g.muls(-1);

            try getrs(T, Z, self.A_LU, self.ipiv, neg_g);

            for (self.rots.items) |rot| {
                var z: T = 0;

                for (rot.g.data, Z.data) |a, b| z += a * b;

                addSymmetricOuter(T, X, self.ctx.C_ci, .{ rot.I, rot.J }, rot.dw * z / rot.dE);
            }
        }
    };
}

/// Dual Slater-Condon contraction of the relaxed CI densities X and the CP-MCSCF orbital term -Z.B^x for the gradient engine.
fn CasscfContraction(comptime T: type) type {
    return struct {
        dets: []const []const usize,

        space: CasSpace,

        pairs: []const OrbitalPair,

        X: []const Matrix(T),
        Z: []const Matrix(T),

        D_act_sa: Matrix(T),
        g_ms: ?Tensor(T, 4),

        d_act_sa: Tensor(T, 4),
        two_e: ?TwoElectron(T),

        fock_ws: ?GeneralizedFockRiWorkspace(T),

        h_ms: Matrix(T),

        dF_gen: ?Matrix(T),

        B_mo_d: ?DualTensor(T, 3),
        g_ms_d: ?DualTensor(T, 4),
        g_mo_d: ?DualTensor(T, 4),

        h_mo_d: DualMatrix(T),

        /// Allocates the per-coordinate MO buffers for fitted (naux given) or four-center integrals and the RI Fock derivative workspace.
        pub fn init(cas: CasState(T), pairs: []const OrbitalPair, rdm_sa: anytype, two_e: ?TwoElectron(T), resp: anytype, naux: ?usize, gpa: Allocator) !@This() {
            const nmo, const nsp = .{ cas.space.nmo, 2 * cas.space.nocc() };

            var self: @This() = .{
                .dets = cas.dets,
                .space = cas.space,
                .pairs = pairs,
                .X = resp[0],
                .Z = resp[1],
                .D_act_sa = rdm_sa[0],
                .d_act_sa = rdm_sa[1],
                .two_e = two_e,
                .fock_ws = null,
                .h_mo_d = try DualMatrix(T).init(nmo, nmo, gpa),
                .h_ms = undefined,
                .dF_gen = null,
                .B_mo_d = null,
                .g_ms_d = null,
                .g_mo_d = null,
                .g_ms = null,
            };

            errdefer self.h_mo_d.deinit(gpa);

            self.h_ms = try Matrix(T).initZero(nsp, nsp, gpa);
            errdefer self.h_ms.deinit(gpa);

            errdefer self.deinitOptional(gpa);

            if (naux) |n| {
                self.B_mo_d = try DualTensor(T, 3).initZero(.{ nmo, nmo, n }, gpa);

                self.g_ms_d = try DualTensor(T, 4).initZero(.{ nsp, nsp, nsp, nsp }, gpa);
            }

            if (naux == null) {
                self.g_mo_d = try DualTensor(T, 4).init(.{ nmo, nmo, nmo, nmo }, gpa);

                self.g_ms = try Tensor(T, 4).initZero(.{ nsp, nsp, nsp, nsp }, gpa);
            }

            if (two_e != null) self.dF_gen = try Matrix(T).initZero(nmo, nmo, gpa);

            if (two_e) |t| if (t == .ri) {
                self.fock_ws = try GeneralizedFockRiWorkspace(T).init(t.ri, rdm_sa[0], rdm_sa[1], cas.space, gpa);
            };

            return self;
        }

        /// Frees the per-coordinate MO buffers and the RI Fock derivative workspace.
        pub fn deinit(self: *@This(), gpa: Allocator) void {
            self.deinitOptional(gpa);

            self.h_ms.deinit(gpa);

            self.h_mo_d.deinit(gpa);
        }

        /// Adds sum_mn X_mn dH_mn of the dual MO integrals of coord and, if state averaged, the orbital response -Z.B^x.
        pub fn accumulate(self: *@This(), grads: []Matrix(T), coord: usize, C_d: DualMatrix(T), H_d: DualMatrix(T), two_d: DualCoulomb(T), gpa: Allocator) !void {
            const nocc, const dets = .{ self.space.nocc(), self.dets };

            try ao2mo1e(T, &self.h_mo_d, H_d, C_d, gpa);

            self.h_ms.zero();

            scatterSpatialToSpin1e(&self.h_ms, self.h_mo_d.der, nocc);

            switch (two_d) {
                .ri => |B_d| {
                    try ao2mo3c(T, &self.B_mo_d.?, B_d, C_d, gpa);

                    try b2ms(T, &self.g_ms_d.?, self.B_mo_d.?, gpa);

                    accumulateDensityGradient(T, grads, coord, self.X, dets, self.h_ms, self.g_ms_d.?.der);
                },
                .four => |g_d| {
                    try ao2mo2e(T, &self.g_mo_d.?, g_d, C_d, gpa);

                    self.g_ms.?.zero();

                    scatterSpatialToSpin(&self.g_ms.?, self.g_mo_d.?.der, nocc);

                    accumulateDensityGradient(T, grads, coord, self.X, dets, self.h_ms, self.g_ms.?);
                },
            }

            if (self.two_e) |two_e| try self.accumulateOrbitalResponse(grads, coord, two_e, gpa);
        }

        /// Subtracts sum_k Z_k 2(dF_pq - dF_qp) of the derivative generalized Fock matrix built from the state-averaged RDMs.
        fn accumulateOrbitalResponse(self: *@This(), grads: []Matrix(T), coord: usize, two_e: TwoElectron(T), gpa: Allocator) !void {
            const rdm_sa, const space, const dF_gen = .{ .{ self.D_act_sa, self.d_act_sa }, self.space, &self.dF_gen.? };

            if (two_e == .ri) {
                const f_deriv: FittingDeriv(T) = .{ .B = two_e.ri, .dB = self.B_mo_d.?.der };

                try buildGeneralizedFockDerivRi(T, dF_gen, self.h_mo_d.der, f_deriv, rdm_sa, space, self.fock_ws.?, gpa);
            }

            if (two_e != .ri) {
                try buildGeneralizedFock(T, dF_gen, self.h_mo_d.der, self.g_mo_d.?.der, self.D_act_sa, self.d_act_sa, space, gpa);
            }

            for (self.Z, grads) |z, *g| {
                var resp: T = 0;

                for (self.pairs, 0..) |pair, k| resp += z.at(k, 0) * 2 * (dF_gen.at(pair.p, pair.q) - dF_gen.at(pair.q, pair.p));

                g.ptr(coord / 3, coord % 3).* -= resp;
            }
        }

        /// Frees the optional integral buffers, the derivative Fock matrix, and the RI Fock derivative workspace that were allocated.
        fn deinitOptional(self: *@This(), gpa: Allocator) void {
            if (self.fock_ws) |*w| w.deinit(gpa);

            if (self.dF_gen) |*m| m.deinit(gpa);
            if (self.g_mo_d) |*t| t.deinit(gpa);
            if (self.g_ms_d) |*t| t.deinit(gpa);
            if (self.B_mo_d) |*t| t.deinit(gpa);

            if (self.g_ms) |*t| t.deinit(gpa);
        }
    };
}

/// Computes analytic CASSCF state gradients from CI eigenpairs ci = (E, C) with the shared engine and orbital-CI CP-MCSCF response.
pub fn calculateCasscfGradient(comptime T: type, hfres: HartreeFockResult(T), C: Matrix(T), ci: anytype, cas: CasState(T), states: []const u32, gpa: Allocator) ![]Matrix(T) {
    const dets, const weights, const space, const C_ci = .{ cas.dets, cas.weights, cas.space, ci[1] };

    const pairs = try buildNonRedundantPairs(space, gpa);
    defer gpa.free(pairs);

    var D_act_sa, var d_act_sa = try buildStateAveragedActRdm(T, dets, C_ci, weights, space.ncore, space.nact, gpa);

    defer {
        D_act_sa.deinit(gpa);
        d_act_sa.deinit(gpa);
    }

    const relax = weights.len > 1 and pairs.len > 0;

    var two_e_conv: ?TwoElectron(T) = if (relax) try TwoElectron(T).transform(hfres.ints, C, gpa) else null;
    defer if (two_e_conv) |*t| t.deinit(gpa);

    const Z = try initMatrices(T, states.len, pairs.len, 1, gpa);
    defer freeMatrices(T, Z, gpa);

    const X = try initMatrices(T, states.len, dets.len, dets.len, gpa);
    defer freeMatrices(T, X, gpa);

    for (states, X) |s, *x| addSymmetricOuter(T, x, C_ci, .{ s, s }, 0.5);

    if (two_e_conv) |two_e| {
        var h_mo_conv = try Matrix(T).init(space.nmo, space.nmo, gpa);
        defer h_mo_conv.deinit(gpa);

        try ao2mo1e(T, &h_mo_conv, hfres.ints.H.?, C, gpa);

        const ctx: ResponseContext(T) = .{ .h_mo = h_mo_conv, .two_e = two_e, .cas = cas, .E_ci = ci[0], .C_ci = C_ci, .pairs = pairs };

        var cp = try CpMcscf(T).init(ctx, .{ D_act_sa, d_act_sa }, gpa);
        defer cp.deinit(gpa);

        for (states, Z, X) |s, *z, *x| try cp.solve(z, x, s, gpa);
    }

    const naux: ?usize = if (hfres.ints.B) |B| B.shape[2] else null;

    var method = try CasscfContraction(T).init(cas, pairs, .{ D_act_sa, d_act_sa }, two_e_conv, .{ X, Z }, naux, gpa);
    defer method.deinit(gpa);

    return calculateAnalyticGradient(T, hfres.ints, C, .none, &method, states.len, gpa);
}

/// Finds the lowest mode of the CI-relaxed orbital Hessian, or null if a degenerate CI pair coupled to the orbitals leaves it undefined.
pub fn lowestOrbitalMode(comptime T: type, ints: anytype, C: Matrix(T), ci: anytype, cas: CasState(T), pairs: []const OrbitalPair, gpa: Allocator) !?OrbitalMode(T) {
    const space, const nrot = .{ cas.space, pairs.len };

    var rdm_sa = try buildStateAveragedActRdm(T, cas.dets, ci[1], cas.weights, space.ncore, space.nact, gpa);

    defer {
        rdm_sa[0].deinit(gpa);
        rdm_sa[1].deinit(gpa);
    }

    var h_mo = try Matrix(T).init(space.nmo, space.nmo, gpa);
    defer h_mo.deinit(gpa);

    try ao2mo1e(T, &h_mo, ints.H.?, C, gpa);

    var two_e = try TwoElectron(T).transform(ints, C, gpa);
    defer two_e.deinit(gpa);

    const ctx: ResponseContext(T) = .{ .h_mo = h_mo, .two_e = two_e, .cas = cas, .E_ci = ci[0], .C_ci = ci[1], .pairs = pairs };

    var rots = try collectRotations(T, ctx, gpa);
    defer freeRotations(T, &rots, gpa);

    for (rots.items) |rot| if (rot.isDegenerate()) return null;

    var A = try buildRelaxedHessian(T, ctx, rots.items, rdm_sa, gpa);
    defer A.deinit(gpa);

    A.muls(-1);

    var W = try Vector(T).init(nrot, gpa);
    defer W.deinit(gpa);

    var U = try Matrix(T).init(nrot, nrot, gpa);
    defer U.deinit(gpa);

    try syevd(T, &W, &U, A);

    var direction = try Matrix(T).init(nrot, 1, gpa);

    for (0..nrot) |k| direction.ptr(k, 0).* = U.at(k, 0);

    return .{ .curvature = W.at(0), .direction = direction };
}

/// Adds scale * (c_I c_J^T + c_J c_I^T) of CI eigenvector columns I and J to the symmetric determinant-space density X.
fn addSymmetricOuter(comptime T: type, X: *Matrix(T), C_ci: Matrix(T), states: [2]usize, scale: T) void {
    const I, const J = states;

    for (0..X.nrow()) |m| for (0..X.ncol()) |n| {
        X.ptr(m, n).* += scale * (C_ci.at(m, I) * C_ci.at(n, J) + C_ci.at(m, J) * C_ci.at(n, I));
    };
}

/// Builds the negative CI-relaxed orbital Hessian A + sum_IJ 2(w_I - w_J) / (E_J - E_I) g_IJ g_IJ^T of the state-averaged energy.
fn buildRelaxedHessian(comptime T: type, ctx: ResponseContext(T), rots: []const CiRotation(T), rdm_sa: anytype, gpa: Allocator) !Matrix(T) {
    var A = try Matrix(T).initZero(ctx.pairs.len, ctx.pairs.len, gpa);
    errdefer A.deinit(gpa);

    switch (ctx.two_e) {
        inline else => |t| try buildOrbitalHessian(T, &A, ctx.h_mo, t, rdm_sa, ctx.pairs, ctx.cas.space, gpa),
    }

    for (rots) |rot| gemm(T, &A, rot.g, rot.g, 2 * rot.dw / rot.dE, 1, false, true);

    return A;
}

/// Enumerates CI rotations I < J with w_I != w_J and nonzero orbital coupling, subtracting the RDM-free core gradient.
fn collectRotations(comptime T: type, ctx: ResponseContext(T), gpa: Allocator) !std.ArrayList(CiRotation(T)) {
    const w, const nrot, const sp = .{ ctx.cas.weights, ctx.pairs.len, ctx.cas.space };

    var rots: std.ArrayList(CiRotation(T)) = .empty;
    errdefer freeRotations(T, &rots, gpa);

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

        if (gmax < COUPLING_MIN) {
            g.deinit(gpa);

            continue;
        }

        try rots.append(gpa, .{ .I = I, .J = J, .dw = dw, .dE = ctx.E_ci.at(J) - ctx.E_ci.at(I), .g = g });
    };

    return rots;
}

/// Frees the orbital gradients of all CI rotations and the rotation list.
fn freeRotations(comptime T: type, rots: *std.ArrayList(CiRotation(T)), gpa: Allocator) void {
    for (rots.items) |*rot| rot.g.deinit(gpa);

    rots.deinit(gpa);
}
