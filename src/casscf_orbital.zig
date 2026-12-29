//! Implements CASSCF orbital optimization: generalized Fock matrices, orbital gradient, Hessian, and Cayley rotation.

const std = @import("std");

const Allocator = std.mem.Allocator;

const cblas = @import("cimport.zig").cblas;

const Matrix = @import("tensor.zig").Matrix;
const Tensor = @import("tensor.zig").Tensor;
const DavidsonGuess = @import("davidson.zig").Guess;
const DavidsonOptions = @import("davidson.zig").Options;
const FittingDeriv = @import("density_fitting.zig").FittingDeriv;
const Vector = @import("tensor.zig").Vector;

const ao2mo1e = @import("integral_transform.zig").ao2mo1e;
const ao2mo2e = @import("integral_transform.zig").ao2mo2e;
const ao2mo3c = @import("integral_transform.zig").ao2mo3c;
const copyBlock = @import("tensor.zig").copyBlock;
const davidsonSolveBest = @import("davidson.zig").solveBest;
const gemm = @import("linear_algebra.zig").gemm;
const gemv = @import("linear_algebra.zig").gemv;
const getrf = @import("linear_algebra.zig").getrf;
const getrs = @import("linear_algebra.zig").getrs;
const syevd = @import("linear_algebra.zig").syevd;

/// Davidson residual threshold of the augmented Hessian eigenvector relative to the orbital gradient norm.
const AUGMENTED_RESIDUAL = 1e-3;

/// Smallest Davidson residual threshold of the augmented Hessian, kept near floating-point resolution so tiny gradients still yield steps.
const AUGMENTED_RESIDUAL_MIN = 1e-14;

/// Davidson iterations for the augmented Hessian, after which the best Ritz vector is taken as the step direction.
const AUGMENTED_ITERATIONS = 50;

/// Davidson subspace size for the single augmented Hessian root before the subspace collapses.
const AUGMENTED_SUBSPACE = 30;

/// Floor of the diagonal orbital Hessian magnitude, which keeps near-degenerate pairs from huge rotations and preconditioner corrections.
const HESSIAN_DIAGONAL_FLOOR = 0.1;

/// Largest single rotation angle of a diagonal Hessian orbital step.
const MAX_DIAGONAL_STEP = 0.2;

/// Defines orbital subspace dimensions partitioned into core, active, and molecular orbital counts.
pub const CasSpace = struct {
    ncore: usize,

    nact: usize,

    nmo: usize,

    /// Splits nel electrons into a closed-shell core and nact_el active electrons, rejecting spaces that exceed nmo orbitals.
    pub fn init(nel: usize, nact_el: usize, nact: usize, nmo: usize) !@This() {
        if (nact_el > nel or (nel - nact_el) % 2 != 0) {
            std.log.err("ACTIVE ELECTRONS MUST BE LESS THAN OR EQUAL TO TOTAL ELECTRONS WITH CLOSED SHELL CORE", .{});

            return error.InvalidInput;
        }

        const space: @This() = .{ .ncore = (nel - nact_el) / 2, .nact = nact, .nmo = nmo };

        if (space.nocc() > nmo) {
            std.log.err("ACTIVE PLUS CORE ORBITALS EXCEED MOLECULAR ORBITAL COUNT", .{});

            return error.InvalidInput;
        }

        return space;
    }

    /// Returns the total number of occupied spatial orbitals including core and active subspaces.
    pub fn nocc(self: @This()) usize {
        return self.ncore + self.nact;
    }

    /// Returns the total number of unoccupied virtual spatial orbitals.
    pub fn nvir(self: @This()) usize {
        return self.nmo - self.ncore - self.nact;
    }

    /// Counts independent rotations between the core, active, and virtual subspaces.
    pub fn nrot(self: @This()) usize {
        return self.nocc() * self.nvir() + self.ncore * self.nact;
    }
};

/// Orbital index pair representing a non-redundant rotation parameter between subspaces.
pub const OrbitalPair = struct {
    p: usize,
    q: usize,
};

/// Holds multiconfiguration determinant basis, state weights, and active space partitioning.
pub fn CasState(comptime T: type) type {
    return struct {
        dets: []const []const usize,
        weights: []const T,
        space: CasSpace,
    };
}

/// Molecular-orbital two-electron integrals held either as RI fitting tensors B_pq^P or full physicist-order tensors <pq|rs>.
pub fn TwoElectron(comptime T: type) type {
    return union(enum) {
        ri: Tensor(T, 3),

        full: Tensor(T, 4),

        /// Transforms the AO fitting tensor or four-index integrals of the integral set to the MO basis of C.
        pub fn transform(ints: anytype, C: Matrix(T), gpa: Allocator) !@This() {
            const nmo = C.ncol();

            if (ints.B) |B| {
                var B_mo = try Tensor(T, 3).initZero(.{ nmo, nmo, B.shape[2] }, gpa);
                errdefer B_mo.deinit(gpa);

                try ao2mo3c(T, &B_mo, B, C, gpa);

                return .{ .ri = B_mo };
            }

            var g_mo = try Tensor(T, 4).init(.{ nmo, nmo, nmo, nmo }, gpa);
            errdefer g_mo.deinit(gpa);

            try ao2mo2e(T, &g_mo, ints.g.?, C, gpa);

            return .{ .full = g_mo };
        }

        /// Frees the transformed integral tensor.
        pub fn deinit(self: *@This(), gpa: Allocator) void {
            switch (self.*) {
                inline else => |*t| t.deinit(gpa),
            }
        }
    };
}

/// Intermediate density fitting contractions with active density matrices for generalized Fock derivative evaluations.
pub fn GeneralizedFockRiWorkspace(comptime T: type) type {
    return struct {
        v_core: Vector(T),

        W: Tensor(T, 3),
        Q: Tensor(T, 3),

        v_act: Vector(T),

        /// Precomputes and caches 3-center contractions with active 1- and 2-RDMs for derivative evaluations.
        pub fn init(B_mo: Tensor(T, 3), D_act: Matrix(T), d_act: Tensor(T, 4), space: CasSpace, gpa: Allocator) !@This() {
            @setFloatMode(.optimized);

            const nact, const naux = .{ space.nact, B_mo.shape[2] };

            var v_core = try Vector(T).initZero(naux, gpa);
            errdefer v_core.deinit(gpa);

            accumulateCoreAux(T, &v_core, B_mo, space.ncore);

            var v_act = try Vector(T).initZero(naux, gpa);
            errdefer v_act.deinit(gpa);

            accumulateActiveAux(T, &v_act, B_mo, D_act, space);

            var W = try Tensor(T, 3).initZero(.{ space.ncore, nact, naux }, gpa);
            errdefer W.deinit(gpa);

            accumulateExchangeAux(T, &W, B_mo, D_act, space);

            var Q = try Tensor(T, 3).initZero(.{ nact, nact, naux }, gpa);
            errdefer Q.deinit(gpa);

            accumulateRdmAux(T, &Q, B_mo, d_act, space);

            return .{ .v_core = v_core, .v_act = v_act, .W = W, .Q = Q };
        }

        /// Releases cached density fitting intermediate tensors.
        pub fn deinit(self: *@This(), gpa: Allocator) void {
            self.v_core.deinit(gpa);

            self.W.deinit(gpa);
            self.Q.deinit(gpa);

            self.v_act.deinit(gpa);
        }
    };
}

/// Slope g^T k, curvature k^T A k, and norm of the full augmented Hessian step k, which define the energy model of any shortened step.
pub fn AugmentedStep(comptime T: type) type {
    return struct {
        slope: T,

        curvature: T,

        norm: T,

        /// Returns the second-order model energy change g^T k + k^T A k / 2 of the step scaled by s.
        pub fn predict(self: @This(), s: T) T {
            return s * self.slope + 0.5 * s * s * self.curvature;
        }
    };
}

/// Two-electron integrals differentiated by the orbital rotation generator E_pq - E_qp, evaluated lazily from the unrotated tensor.
fn RotatedIntegrals(comptime T: type) type {
    return struct {
        g: Tensor(T, 4),

        p: usize,
        q: usize,

        shape: [4]usize,

        /// Returns the rotated element as the sum over index positions of g with p replaced by q, minus g with q replaced by p.
        pub fn at(self: @This(), idx: [4]usize) T {
            var sum: T = 0;

            inline for (0..4) |k| {
                if (idx[k] == self.p) {
                    var j = idx;

                    j[k] = self.q;

                    sum += self.g.at(j);
                }

                if (idx[k] == self.q) {
                    var j = idx;

                    j[k] = self.p;

                    sum -= self.g.at(j);
                }
            }

            return sum;
        }
    };
}

/// Two-electron integrals differentiated along a general antisymmetric rotation kappa, evaluated lazily from the unrotated tensor.
fn KappaRotatedIntegrals(comptime T: type) type {
    return struct {
        g: Tensor(T, 4),
        shape: [4]usize,

        kappa: Matrix(T),

        /// Returns the first-order change of g_pqrs, the sum over index positions of kappa_sp g with p replaced by s.
        pub fn at(self: @This(), idx: [4]usize) T {
            var sum: T = 0;

            inline for (0..4) |k| for (0..self.shape[k]) |s| {
                const val = self.kappa.at(s, idx[k]);

                if (val == 0) continue;

                var j = idx;

                j[k] = s;

                sum += val * self.g.at(j);
            };

            return sum;
        }
    };
}

/// Augmented orbital Hessian [[A, g], [g^T, 0]] applied to row vectors through integrals rotated by each trial step, never stored.
fn AugmentedHessian(comptime T: type) type {
    return struct {
        space: CasSpace,

        two_e: TwoElectron(T),

        h: Matrix(T),
        g: Matrix(T),

        rdm: struct { Matrix(T), Tensor(T, 4) },

        pairs: []const OrbitalPair,

        /// Writes the products S = M C of the augmented Hessian M with the row vectors C.
        pub fn apply(self: @This(), S: []T, C: []const T, gpa: Allocator) !void {
            const n = self.pairs.len + 1;

            for (0..C.len / n) |r| try self.sigma(S[r * n ..][0..n], C[r * n ..][0..n], gpa);
        }

        /// Writes the downhill step kappa = x / x_n of the eigenvector x and returns its slope, curvature, and norm, or null if unusable.
        fn step(self: @This(), kappa: *Matrix(T), x: []T, sigma_x: []T, gpa: Allocator) !?AugmentedStep(T) {
            const nrot = self.pairs.len;

            if (!std.math.isNormal(x[nrot])) return null;

            for (x[0..nrot]) |*x_i| x_i.* /= x[nrot];

            x[nrot] = 0;

            try self.sigma(sigma_x, x, gpa);

            const sign: T = if (sigma_x[nrot] > 0) -1 else 1;

            var curvature: T, var norm_squared: T = .{ 0, 0 };

            for (self.pairs, x[0..nrot], sigma_x[0..nrot]) |pair, k_i, s_i| {
                kappa.set(pair.p, pair.q, sign * k_i);

                kappa.set(pair.q, pair.p, -sign * k_i);

                curvature, norm_squared = .{ curvature + k_i * s_i, norm_squared + k_i * k_i };
            }

            if (!std.math.isFinite(curvature + norm_squared) or norm_squared == 0) return null;

            return .{ .slope = -@abs(sigma_x[nrot]), .curvature = curvature, .norm = @sqrt(norm_squared) };
        }

        /// Fills the diagonal with floored occupation-weighted diagonal Fock differences and zero for the step row, returning |g|.
        fn diagonal(self: @This(), diag: []T, F_diag: Vector(T)) T {
            const nc, const nocc, const D_act = .{ self.space.ncore, self.space.nocc(), self.rdm[0] };

            var norm_squared: T = 0;

            for (self.pairs, 0..) |pair, i| {
                const p, const q = .{ pair.p, pair.q };

                const weight: T = if (q >= nc) 2 * D_act.at(q - nc, q - nc) else if (p < nocc) 2 * (2 - D_act.at(p - nc, p - nc)) else 4;

                const value = weight * (F_diag.at(p) - F_diag.at(q));

                diag[i] = std.math.copysign(@max(HESSIAN_DIAGONAL_FLOOR, @abs(value)), value);

                norm_squared += self.g.at(p, q) * self.g.at(p, q);
            }

            diag[self.pairs.len] = 0;

            return @sqrt(norm_squared);
        }

        /// Computes [A k + g c_n, g^T k] for one row c = [k, c_n], with A k the rotated gradient derivative minus [g, kappa] / 2.
        fn sigma(self: @This(), s: []T, c: []const T, gpa: Allocator) !void {
            const nrot, const nmo = .{ self.pairs.len, self.space.nmo };

            var kappa = try Matrix(T).initZero(nmo, nmo, gpa);
            defer kappa.deinit(gpa);

            for (self.pairs, c[0..nrot]) |pair, c_i| {
                kappa.set(pair.p, pair.q, c_i);

                kappa.set(pair.q, pair.p, -c_i);
            }

            var dF = try Matrix(T).init(nmo, nmo, gpa);
            defer dF.deinit(gpa);

            try self.fockDerivative(&dF, kappa, gpa);

            var comm = try Matrix(T).init(nmo, nmo, gpa);
            defer comm.deinit(gpa);

            gemm(T, &comm, self.g, kappa, 1, 0, false, false);

            gemm(T, &comm, kappa, self.g, -1, 1, false, false);

            s[nrot] = 0;

            for (self.pairs, 0..) |pair, i| {
                const p, const q, const g_i = .{ pair.p, pair.q, self.g.at(pair.p, pair.q) };

                s[i] = 2 * (dF.at(p, q) - dF.at(q, p)) - 0.5 * comm.at(p, q) + g_i * c[nrot];

                s[nrot] += g_i * c[i];
            }
        }

        /// Builds the generalized Fock matrix at fixed densities from the integrals one-index transformed by kappa.
        fn fockDerivative(self: @This(), dF: *Matrix(T), kappa: Matrix(T), gpa: Allocator) !void {
            const nmo, const nocc = .{ self.space.nmo, self.space.nocc() };

            var dh = try Matrix(T).init(nmo, nmo, gpa);
            defer dh.deinit(gpa);

            gemm(T, &dh, kappa, self.h, 1, 0, true, false);

            addTransposed(T, dh.data, nmo, 1);

            switch (self.two_e) {
                .ri => |B| {
                    const naux = B.shape[2];

                    var dB = try Tensor(T, 3).initZero(.{ nmo, nocc, naux }, gpa);
                    defer dB.deinit(gpa);

                    addProduct(T, dB.data, kappa.data, B.data, .{ nmo, nocc * naux, nmo }, .{ nocc * naux, nmo, nmo * naux }, 1, true);

                    for (0..nmo) |p| {
                        addProduct(T, dB.slice(p).data, kappa.data, B.slice(p).data, .{ nocc, naux, nmo }, .{ naux, nmo, naux }, 1, true);
                    }

                    var ws = try GeneralizedFockRiWorkspace(T).init(B, self.rdm[0], self.rdm[1], self.space, gpa);
                    defer ws.deinit(gpa);

                    try buildGeneralizedFockDerivRi(T, dF, dh, .{ .B = B, .dB = dB }, self.rdm, self.space, ws, gpa);
                },
                .full => |g| {
                    const dg = KappaRotatedIntegrals(T){ .g = g, .kappa = kappa, .shape = g.shape };

                    try buildGeneralizedFock(T, dF, dh, dg, self.rdm[0], self.rdm[1], self.space, gpa);
                },
            }
        }
    };
}

/// Applies a unitary Cayley transform to update molecular orbital coefficients from rotation generator kappa.
pub fn applyCayleyTransform(comptime T: type, C: *Matrix(T), kappa: Matrix(T), gpa: Allocator) !void {
    const nmo = C.ncol();
    const nbf = C.nrow();

    var A = try Matrix(T).initZero(nmo, nmo, gpa);
    defer A.deinit(gpa);

    var U = try Matrix(T).initZero(nmo, nmo, gpa);
    defer U.deinit(gpa);

    for (0..nmo) |p| for (0..nmo) |q| {
        const delta: T = if (p == q) 1 else 0;

        A.ptr(p, q).* = delta - 0.5 * kappa.at(p, q);
        U.ptr(p, q).* = delta + 0.5 * kappa.at(p, q);
    };

    const ipiv = try gpa.alloc(i32, nmo);
    defer gpa.free(ipiv);

    try getrf(T, &A, ipiv);

    try getrs(T, &U, A, ipiv, U);

    var C_new = try Matrix(T).initZero(nbf, nmo, gpa);
    defer C_new.deinit(gpa);

    gemm(T, &C_new, C.*, U, 1, 0, false, false);

    C.copyFrom(C_new);
}

/// Constructs core Fock matrix in molecular orbital basis from 4-center or 3-center integrals.
pub fn buildCoreFock(comptime T: type, F_core: *Matrix(T), h_mo: Matrix(T), two_e: anytype, space: CasSpace, gpa: Allocator) !void {
    const nmo = space.nmo;

    if (two_e.shape.len == 4) {
        for (0..nmo) |p| for (0..nmo) |q| {
            var sum = h_mo.at(p, q);

            for (0..space.ncore) |i| {
                sum += 2 * two_e.at(.{ p, i, q, i }) - two_e.at(.{ p, i, i, q });
            }

            F_core.ptr(p, q).* = sum;
        };

        return;
    }

    const naux = two_e.shape[2];

    var v_core = try Vector(T).initZero(naux, gpa);
    defer v_core.deinit(gpa);

    accumulateCoreAux(T, &v_core, two_e, space.ncore);

    F_core.copyFrom(h_mo);

    addCoulomb(T, F_core, two_e, v_core);

    contractExchange(T, F_core, .{ 0, -1 }, two_e, 0, two_e, space.ncore);
}

/// Constructs generalized Fock matrix from active RDMs and 4-center or 3-center integrals.
pub fn buildGeneralizedFock(comptime T: type, F_gen: *Matrix(T), h_mo: Matrix(T), two_e: anytype, D_act: Matrix(T), d_act: Tensor(T, 4), space: CasSpace, gpa: Allocator) !void {
    const nmo = space.nmo;

    var F_core = try Matrix(T).init(nmo, nmo, gpa);
    defer F_core.deinit(gpa);

    try buildCoreFock(T, &F_core, h_mo, two_e, space, gpa);

    F_gen.zero();

    if (two_e.shape.len == 4) {
        buildCoreColumns(T, F_gen, F_core, two_e, D_act, space);

        buildActColumns(T, F_gen, F_core, two_e, D_act, d_act, space);
    }

    if (two_e.shape.len == 3) {
        try buildCoreColumnsRi(T, F_gen, F_core, two_e, D_act, space, gpa);

        try buildActColumnsRi(T, F_gen, F_core, two_e, D_act, d_act, space, gpa);
    }
}

/// Evaluates the generalized Fock matrix derivative from fitting derivatives dB_pqP, of which only the occupied columns q are read.
pub fn buildGeneralizedFockDerivRi(comptime T: type, dF: *Matrix(T), dh: Matrix(T), b: FittingDeriv(T), rdm: anytype, sp: CasSpace, ws: anytype, gpa: Allocator) !void {
    var dF_core = try Matrix(T).init(sp.nmo, sp.nocc(), gpa);
    defer dF_core.deinit(gpa);

    try buildCoreFockDerivRi(T, &dF_core, dh, b, ws.v_core, sp, gpa);

    dF.zero();

    try buildCoreColumnsDerivRi(T, dF, dF_core, b, rdm[0], ws, sp, gpa);

    try buildActColumnsDerivRi(T, dF, dF_core, b, rdm, ws.Q, sp, gpa);
}

/// Enumerates non-redundant orbital pairs across core-virtual, active-virtual, and core-active subspaces.
pub fn buildNonRedundantPairs(space: CasSpace, gpa: Allocator) ![]OrbitalPair {
    var pairs, var idx: usize = .{ try gpa.alloc(OrbitalPair, space.nrot()), 0 };

    for (0..space.ncore) |j| for (space.nocc()..space.nmo) |b| {
        pairs[idx] = .{ .p = b, .q = j };

        idx += 1;
    };

    for (space.ncore..space.nocc()) |u| for (space.nocc()..space.nmo) |b| {
        pairs[idx] = .{ .p = b, .q = u };

        idx += 1;
    };

    for (0..space.ncore) |j| for (space.ncore..space.nocc()) |u| {
        pairs[idx] = .{ .p = u, .q = j };

        idx += 1;
    };

    return pairs;
}

/// Differentiates the orbital gradient at fixed active densities with respect to the rotation that mixes phi_q into phi_p.
pub fn buildOrbitalHessian(comptime T: type, A: *Matrix(T), h_mo: Matrix(T), two_e: anytype, rdm: anytype, pairs: []const OrbitalPair, space: CasSpace, gpa: Allocator) !void {
    const nmo = space.nmo;

    const D_act, const d_act = rdm;

    var dh = try Matrix(T).initZero(nmo, nmo, gpa);
    defer dh.deinit(gpa);

    var dF_gen = try Matrix(T).initZero(nmo, nmo, gpa);
    defer dF_gen.deinit(gpa);

    if (two_e.shape.len == 4) {
        for (pairs, 0..) |pair_j, j| {
            const p, const q = .{ pair_j.p, pair_j.q };

            rotateOrbitalPair(T, dh.data, h_mo.data, nmo, 1, p, q);

            const dg = RotatedIntegrals(T){ .g = two_e, .p = p, .q = q, .shape = two_e.shape };

            try buildGeneralizedFock(T, &dF_gen, dh, dg, D_act, d_act, space, gpa);

            for (pairs, 0..) |pair_i, i| {
                A.ptr(i, j).* = 2 * (dF_gen.at(pair_i.p, pair_i.q) - dF_gen.at(pair_i.q, pair_i.p));
            }
        }
    }

    if (two_e.shape.len == 3) {
        const naux = two_e.shape[2];

        var ws = try GeneralizedFockRiWorkspace(T).init(two_e, D_act, d_act, space, gpa);
        defer ws.deinit(gpa);

        var dB = try Tensor(T, 3).initZero(.{ nmo, nmo, naux }, gpa);
        defer dB.deinit(gpa);

        for (pairs, 0..) |pair_j, j| {
            const p, const q = .{ pair_j.p, pair_j.q };

            rotateOrbitalPair(T, dh.data, h_mo.data, nmo, 1, p, q);

            rotateOrbitalPair(T, dB.data, two_e.data, nmo, naux, p, q);

            try buildGeneralizedFockDerivRi(T, &dF_gen, dh, .{ .B = two_e, .dB = dB }, .{ D_act, d_act }, space, ws, gpa);

            for (pairs, 0..) |pair_i, i| {
                A.ptr(i, j).* = 2 * (dF_gen.at(pair_i.p, pair_i.q) - dF_gen.at(pair_i.q, pair_i.p));
            }
        }
    }

    A.symmetrize();
}

/// Writes the augmented Hessian step to kappa and returns its energy model, or writes the diagonal Hessian step and returns null.
pub fn buildOrbitalStep(comptime T: type, kappa: *Matrix(T), mo: anytype, space: CasSpace, augmented: bool, gpa: Allocator) !?AugmentedStep(T) {
    const nmo, const D_act = .{ space.nmo, mo.rdm[0] };

    var F_core = try Matrix(T).init(nmo, nmo, gpa);
    defer F_core.deinit(gpa);

    var F_diag = try Vector(T).init(nmo, gpa);
    defer F_diag.deinit(gpa);

    switch (mo.two_e) {
        inline else => |t| {
            try buildCoreFock(T, &F_core, mo.h, t, space, gpa);

            try buildDiagonalFock(T, &F_diag, F_core, t, D_act, space, gpa);
        },
    }

    const model = if (augmented) try buildAugmentedRotation(T, kappa, mo, F_diag, space, gpa) else null;

    if (model == null) buildOrbitalRotationGenerator(T, kappa, mo.gradient, F_diag, D_act, space);

    return model;
}

/// Canonicalizes core and virtual orbital blocks by diagonalizing their respective Fock matrices.
pub fn canonicalizeOrbitals(comptime T: type, C: *Matrix(T), ints: anytype, space: CasSpace, gpa: Allocator) !void {
    const nmo = space.nmo;

    var h_mo = try Matrix(T).init(nmo, nmo, gpa);
    defer h_mo.deinit(gpa);

    try ao2mo1e(T, &h_mo, ints.H.?, C.*, gpa);

    var F_core = try Matrix(T).init(nmo, nmo, gpa);
    defer F_core.deinit(gpa);

    var two_e = try TwoElectron(T).transform(ints, C.*, gpa);
    defer two_e.deinit(gpa);

    switch (two_e) {
        inline else => |t| try buildCoreFock(T, &F_core, h_mo, t, space, gpa),
    }

    try canonicalizeBlock(T, C, F_core, 0, space.ncore, gpa);

    try canonicalizeBlock(T, C, F_core, space.nocc(), space.nvir(), gpa);
}

/// Evaluates the orbital gradient matrix and returns the maximum gradient norm among non-redundant pairs.
pub fn computeOrbitalGradient(comptime T: type, g_orb: *Matrix(T), F_gen: Matrix(T), space: CasSpace) T {
    const nmo, var max_norm: T = .{ space.nmo, 0 };

    for (0..nmo) |p| for (0..nmo) |q| {
        g_orb.ptr(p, q).* = 2 * (F_gen.at(p, q) - F_gen.at(q, p));
    };

    for (0..space.ncore) |j| for (space.nocc()..space.nmo) |b| {
        max_norm = @max(max_norm, @abs(g_orb.at(b, j)));
    };

    for (space.ncore..space.nocc()) |u| for (space.nocc()..space.nmo) |b| {
        max_norm = @max(max_norm, @abs(g_orb.at(b, u)));
    };

    for (0..space.ncore) |j| for (space.ncore..space.nocc()) |u| {
        max_norm = @max(max_norm, @abs(g_orb.at(u, j)));
    };

    return max_norm;
}

/// Finds the lowest augmented Hessian eigenvector by Davidson and writes the level-shifted Newton step to kappa, or null if it is unusable.
fn buildAugmentedRotation(comptime T: type, kappa: *Matrix(T), mo: anytype, F_diag: Vector(T), space: CasSpace, gpa: Allocator) !?AugmentedStep(T) {
    const pairs = try buildNonRedundantPairs(space, gpa);
    defer gpa.free(pairs);

    const nrot = pairs.len;

    const op: AugmentedHessian(T) = .{ .h = mo.h, .g = mo.gradient, .two_e = mo.two_e, .rdm = mo.rdm, .pairs = pairs, .space = space };

    const diag = try gpa.alloc(T, nrot + 1);
    defer gpa.free(diag);

    const g_norm = op.diagonal(diag, F_diag);

    const threshold = @max(AUGMENTED_RESIDUAL * g_norm, AUGMENTED_RESIDUAL_MIN);

    const dav_opt: DavidsonOptions = .{ .iterations = AUGMENTED_ITERATIONS, .subspace = AUGMENTED_SUBSPACE, .threshold = threshold };

    const start = try gpa.alloc(T, nrot + 1);
    defer gpa.free(start);

    @memset(start, 0);

    start[nrot] = 1;

    const guess: DavidsonGuess(T) = .{ .rank = diag, .start = start };

    var values, var vectors = try davidsonSolveBest(T, op, diag, guess, 1, dav_opt, gpa);

    defer {
        values.deinit(gpa);

        vectors.deinit(gpa);
    }

    return try op.step(kappa, vectors.data, diag, gpa);
}

/// Constructs diagonal Fock matrix elements for orbital rotation preconditioner from 4-center or 3-center integrals.
fn buildDiagonalFock(comptime T: type, F_diag: *Vector(T), F_core: Matrix(T), two_e: anytype, D_act: Matrix(T), space: CasSpace, gpa: Allocator) !void {
    const nmo, const nact = .{ space.nmo, space.nact };

    if (two_e.shape.len == 4) {
        for (0..nmo) |p| {
            var sum_diag = F_core.at(p, p);

            for (0..nact) |u| for (0..nact) |v| {
                const U, const V = .{ space.ncore + u, space.ncore + v };

                sum_diag += D_act.at(u, v) * (two_e.at(.{ p, U, p, V }) - 0.5 * two_e.at(.{ p, U, V, p }));
            };

            F_diag.ptr(p).* = sum_diag;
        }

        return;
    }

    const naux = two_e.shape[2];

    var v_act = try Vector(T).initZero(naux, gpa);
    defer v_act.deinit(gpa);

    accumulateActiveAux(T, &v_act, two_e, D_act, space);

    for (0..nmo) |p| {
        var sum_diag = F_core.at(p, p);

        for (0..naux) |P| {
            sum_diag += two_e.at(.{ p, p, P }) * v_act.at(P);
        }

        for (0..nact) |u| for (0..nact) |v| {
            const val_D = D_act.at(u, v);

            if (val_D == 0) continue;

            const U, const V = .{ space.ncore + u, space.ncore + v };

            for (0..naux) |P| {
                sum_diag -= 0.5 * val_D * two_e.at(.{ p, U, P }) * two_e.at(.{ p, V, P });
            }
        };

        F_diag.ptr(p).* = sum_diag;
    }
}

/// Evaluates the anti-symmetric orbital rotation generator matrix kappa using a diagonal Hessian approximation.
fn buildOrbitalRotationGenerator(comptime T: type, kappa: *Matrix(T), g_orb: Matrix(T), F_diag: Vector(T), D_act: Matrix(T), space: CasSpace) void {
    for (0..space.ncore) |j| for (space.nocc()..space.nmo) |b| {
        const denom = @max(HESSIAN_DIAGONAL_FLOOR, @abs(4 * (F_diag.at(b) - F_diag.at(j))));

        const step = std.math.clamp(-g_orb.at(b, j) / denom, -MAX_DIAGONAL_STEP, MAX_DIAGONAL_STEP);

        kappa.ptr(b, j).* = 0 + step;
        kappa.ptr(j, b).* = 0 - step;
    };

    for (0..space.nact) |u_idx| {
        const u = space.ncore + u_idx;

        const Duu = D_act.at(u_idx, u_idx);

        for (space.nocc()..space.nmo) |b| {
            const denom = @max(HESSIAN_DIAGONAL_FLOOR, @abs(2 * Duu * (F_diag.at(b) - F_diag.at(u))));

            const step = std.math.clamp(-g_orb.at(b, u) / denom, -MAX_DIAGONAL_STEP, MAX_DIAGONAL_STEP);

            kappa.ptr(b, u).* = 0 + step;
            kappa.ptr(u, b).* = 0 - step;
        }

        for (0..space.ncore) |j| {
            const denom = @max(HESSIAN_DIAGONAL_FLOOR, @abs(2 * (2 - Duu) * (F_diag.at(u) - F_diag.at(j))));

            const step = std.math.clamp(-g_orb.at(u, j) / denom, -MAX_DIAGONAL_STEP, MAX_DIAGONAL_STEP);

            kappa.ptr(u, j).* = 0 + step;
            kappa.ptr(j, u).* = 0 - step;
        }
    }
}

/// Constructs active subspace columns of the generalized Fock matrix from active 1- and 2-RDM contractions.
fn buildActColumns(comptime T: type, F_gen: *Matrix(T), F_core: Matrix(T), g_mo: anytype, D_act: Matrix(T), d_act: Tensor(T, 4), space: CasSpace) void {
    const nmo, const nact = .{ space.nmo, space.nact };

    for (0..nmo) |p| for (0..nact) |u| {
        const U, var sum: T = .{ space.ncore + u, 0 };

        for (0..nact) |v| {
            sum += F_core.at(p, space.ncore + v) * D_act.at(v, u);
        }

        for (0..nact) |v| for (0..nact) |w| for (0..nact) |x| {
            const V, const W, const X = .{ space.ncore + v, space.ncore + w, space.ncore + x };

            sum += g_mo.at(.{ p, W, V, X }) * d_act.at(.{ u, v, w, x });
        };

        F_gen.ptr(p, U).* = sum;
    };
}

/// Constructs active subspace columns of generalized Fock matrix from active RDMs and fitting integrals.
fn buildActColumnsRi(comptime T: type, F_gen: *Matrix(T), F_core: Matrix(T), B_mo: Tensor(T, 3), D_act: Matrix(T), d_act: Tensor(T, 4), space: CasSpace, gpa: Allocator) !void {
    const nact, const naux = .{ space.nact, B_mo.shape[2] };

    var Q_aux = try Tensor(T, 3).initZero(.{ nact, nact, naux }, gpa);
    defer Q_aux.deinit(gpa);

    accumulateRdmAux(T, &Q_aux, B_mo, d_act, space);

    contractActiveColumns(T, F_gen, F_core, D_act, space);

    contractExchange(T, F_gen, .{ space.ncore, 1 }, B_mo, space.ncore, Q_aux, nact);
}

/// Constructs core subspace columns of the generalized Fock matrix from active 1-RDM contractions.
fn buildCoreColumns(comptime T: type, F_gen: *Matrix(T), F_core: Matrix(T), g_mo: anytype, D_act: Matrix(T), space: CasSpace) void {
    const nmo, const nact = .{ space.nmo, space.nact };

    for (0..nmo) |p| for (0..space.ncore) |j| {
        var sum = F_core.at(p, j);

        for (0..nact) |u| for (0..nact) |v| {
            const U, const V = .{ space.ncore + u, space.ncore + v };

            sum += D_act.at(u, v) * (g_mo.at(.{ p, U, j, V }) - 0.5 * g_mo.at(.{ p, U, V, j }));
        };

        F_gen.ptr(p, j).* = 2 * sum;
    };
}

/// Constructs core subspace columns of generalized Fock matrix from active 1-RDM and fitting integrals.
fn buildCoreColumnsRi(comptime T: type, F_gen: *Matrix(T), F_core: Matrix(T), B_mo: Tensor(T, 3), D_act: Matrix(T), space: CasSpace, gpa: Allocator) !void {
    const nact, const naux = .{ space.nact, B_mo.shape[2] };

    var v_act = try Vector(T).initZero(naux, gpa);
    defer v_act.deinit(gpa);

    accumulateActiveAux(T, &v_act, B_mo, D_act, space);

    var W = try Tensor(T, 3).initZero(.{ space.ncore, nact, naux }, gpa);
    defer W.deinit(gpa);

    accumulateExchangeAux(T, &W, B_mo, D_act, space);

    var F_inact = try F_core.clone(gpa);
    defer F_inact.deinit(gpa);

    addCoulomb(T, &F_inact, B_mo, v_act);

    for (0..space.nmo) |p| for (0..space.ncore) |j| F_gen.set(p, j, 2 * F_inact.at(p, j));

    contractExchange(T, F_gen, .{ 0, -1 }, B_mo, space.ncore, W, nact);
}

/// Canonicalizes a contiguous orbital block of C by diagonalizing the matching diagonal block of the core Fock matrix.
fn canonicalizeBlock(comptime T: type, C: *Matrix(T), F_core: Matrix(T), start: usize, count: usize, gpa: Allocator) !void {
    if (count <= 1) return;

    const nbf = C.nrow();

    var F_blk = try Matrix(T).init(count, count, gpa);
    defer F_blk.deinit(gpa);

    copyBlock(&F_blk, F_core, start, start);

    var E_blk = try Vector(T).init(count, gpa);
    defer E_blk.deinit(gpa);

    var V_blk = try Matrix(T).init(count, count, gpa);
    defer V_blk.deinit(gpa);

    try syevd(T, &E_blk, &V_blk, F_blk);

    var C_blk = try Matrix(T).init(nbf, count, gpa);
    defer C_blk.deinit(gpa);

    copyBlock(&C_blk, C.*, 0, start);

    var C_new = try Matrix(T).init(nbf, count, gpa);
    defer C_new.deinit(gpa);

    gemm(T, &C_new, C_blk, V_blk, 1, 0, false, false);

    for (0..nbf) |mu| @memcpy(C.rowSlice(mu)[start .. start + count], C_new.rowSlice(mu));
}

/// Evaluates derivative of core Fock matrix with respect to orbital rotation or nuclear displacement.
fn buildCoreFockDerivRi(comptime T: type, dF_core: *Matrix(T), dh: Matrix(T), b: FittingDeriv(T), v_core: Vector(T), space: CasSpace, gpa: Allocator) !void {
    const B_mo, const dB_mo = .{ b.B, b.dB };

    var dv_core = try Vector(T).initZero(B_mo.shape[2], gpa);
    defer dv_core.deinit(gpa);

    accumulateCoreAux(T, &dv_core, dB_mo, space.ncore);

    copyBlock(dF_core, dh, 0, 0);

    contractExchange(T, dF_core, .{ 0, -1 }, dB_mo, 0, B_mo, space.ncore);

    contractExchange(T, dF_core, .{ 0, -1 }, B_mo, 0, dB_mo, space.ncore);

    addCoulomb(T, dF_core, dB_mo, v_core);

    addCoulomb(T, dF_core, B_mo, dv_core);
}

/// Constructs derivative of core subspace columns of generalized Fock matrix from 3-center fitting derivatives.
fn buildCoreColumnsDerivRi(comptime T: type, dF: *Matrix(T), dF_core: Matrix(T), b: FittingDeriv(T), D_act: Matrix(T), ws: anytype, sp: CasSpace, gpa: Allocator) !void {
    const B_mo, const dB_mo = .{ b.B, b.dB };

    const nact, const naux = .{ sp.nact, B_mo.shape[2] };

    const v_act, const W = .{ ws.v_act, ws.W };

    var dv_act = try Vector(T).initZero(naux, gpa);
    defer dv_act.deinit(gpa);

    accumulateActiveAux(T, &dv_act, dB_mo, D_act, sp);

    var dW = try Tensor(T, 3).initZero(.{ sp.ncore, nact, naux }, gpa);
    defer dW.deinit(gpa);

    accumulateExchangeAux(T, &dW, dB_mo, D_act, sp);

    var dF_inact = try dF_core.clone(gpa);
    defer dF_inact.deinit(gpa);

    addCoulomb(T, &dF_inact, dB_mo, v_act);

    addCoulomb(T, &dF_inact, B_mo, dv_act);

    for (0..sp.nmo) |p| for (0..sp.ncore) |j| dF.set(p, j, 2 * dF_inact.at(p, j));

    contractExchange(T, dF, .{ 0, -1 }, dB_mo, sp.ncore, W, nact);

    contractExchange(T, dF, .{ 0, -1 }, B_mo, sp.ncore, dW, nact);
}

/// Constructs derivative of active subspace columns of generalized Fock matrix from 3-center fitting derivatives.
fn buildActColumnsDerivRi(comptime T: type, dF: *Matrix(T), dF_core: Matrix(T), b: FittingDeriv(T), rdm: anytype, Q_aux: Tensor(T, 3), space: CasSpace, gpa: Allocator) !void {
    const B_mo, const dB_mo = .{ b.B, b.dB };

    const D_act, const d_act = rdm;

    const nact, const naux = .{ space.nact, B_mo.shape[2] };

    var dQ_aux = try Tensor(T, 3).initZero(.{ nact, nact, naux }, gpa);
    defer dQ_aux.deinit(gpa);

    accumulateRdmAux(T, &dQ_aux, dB_mo, d_act, space);

    contractActiveColumns(T, dF, dF_core, D_act, space);

    contractExchange(T, dF, .{ space.ncore, 1 }, dB_mo, space.ncore, Q_aux, nact);

    contractExchange(T, dF, .{ space.ncore, 1 }, B_mo, space.ncore, dQ_aux, nact);
}

/// Writes the one-particle part of the active generalized Fock columns, F_pu = sum_v F^core_pv D_vu.
fn contractActiveColumns(comptime T: type, F: *Matrix(T), F_core: Matrix(T), D_act: Matrix(T), space: CasSpace) void {
    for (0..space.nmo) |p| for (0..space.nact) |u| {
        var sum: T = 0;

        for (0..space.nact) |v| sum += F_core.at(p, space.ncore + v) * D_act.at(v, u);

        F.set(p, space.ncore + u, sum);
    };
}

/// Adds the Coulomb potential of a fitted density to the leading columns q of an MO matrix, F_pq += sum_P B_pqP v_P.
fn addCoulomb(comptime T: type, F: *Matrix(T), B: Tensor(T, 3), v: Vector(T)) void {
    for (0..F.nrow()) |p| {
        var f = F.row(p);

        gemv(T, &f, B.slice(p).asMatrix().sliceRows(0, F.ncol()), v, 1, 1, false);
    }
}

/// Adds F_p,col+q += scale sum_kP A_p,start+k,P B_qkP over count orbitals k as one matrix product with out = (col, scale).
fn contractExchange(comptime T: type, F: *Matrix(T), out: struct { usize, T }, A: Tensor(T, 3), start: usize, B: Tensor(T, 3), count: usize) void {
    const col, const scale = out;

    const naux = B.shape[2];

    const dims = .{ F.nrow(), @min(B.shape[0], F.ncol() - col), count * naux };

    addProduct(T, F.data[col..], A.data[start * naux ..], B.data, dims, .{ F.ncol(), A.shape[1] * naux, B.shape[1] * naux }, scale, false);
}

/// Adds the (m, n) product over k elements C += scale A^T B if left and C += scale A B^T otherwise, with row strides ld of C, A, and B.
fn addProduct(comptime T: type, C: []T, A: []const T, B: []const T, dims: [3]usize, ld: [3]usize, scale: T, left: bool) void {
    if (dims[0] == 0 or dims[1] == 0 or dims[2] == 0) return;

    const m: i32, const n: i32, const k: i32 = .{ @intCast(dims[0]), @intCast(dims[1]), @intCast(dims[2]) };

    const ldc: i32, const lda: i32, const ldb: i32 = .{ @intCast(ld[0]), @intCast(ld[1]), @intCast(ld[2]) };

    const no: c_uint, const tr: c_uint = .{ @intCast(cblas.CblasNoTrans), @intCast(cblas.CblasTrans) };

    const ta, const tb = if (left) .{ tr, no } else .{ no, tr };

    cblas.cblas_dgemm(cblas.CblasRowMajor, ta, tb, m, n, k, scale, A.ptr, lda, B.ptr, ldb, 1, C.ptr, ldc);
}

/// Differentiates an (n, n, inner) MO tensor by the rotation of pair (p, q) in both orbital indices: phi_p gains phi_q, phi_q loses phi_p.
fn rotateOrbitalPair(comptime T: type, dst: []T, src: []const T, n: usize, inner: usize, p: usize, q: usize) void {
    @memset(dst, 0);

    for (0..n) |idx| for (0..inner) |P| {
        dst[(p * n + idx) * inner + P] += src[(q * n + idx) * inner + P];
        dst[(q * n + idx) * inner + P] -= src[(p * n + idx) * inner + P];
        dst[(idx * n + p) * inner + P] += src[(idx * n + q) * inner + P];
        dst[(idx * n + q) * inner + P] -= src[(idx * n + p) * inner + P];
    };
}

/// Accumulates the closed-shell core density fitted onto the auxiliary basis, v_P += 2 sum_i B_iiP.
fn accumulateCoreAux(comptime T: type, v: *Vector(T), B: Tensor(T, 3), ncore: usize) void {
    for (0..ncore) |i| for (0..v.shape[0]) |P| {
        v.ptr(P).* += 2 * B.at(.{ i, i, P });
    };
}

/// Accumulates the active 1-RDM fitted onto the auxiliary basis, v_P += sum_uv D_uv B_UVP.
fn accumulateActiveAux(comptime T: type, v: *Vector(T), B: Tensor(T, 3), D_act: Matrix(T), space: CasSpace) void {
    for (0..space.nact) |u| for (0..space.nact) |w| {
        const val_D = D_act.at(u, w);

        if (val_D == 0) continue;

        for (0..v.shape[0]) |P| {
            v.ptr(P).* += val_D * B.at(.{ space.ncore + u, space.ncore + w, P });
        }
    };
}

/// Accumulates the active-core exchange intermediate, W_jvP += sum_u D_uv B_UjP.
fn accumulateExchangeAux(comptime T: type, W: *Tensor(T, 3), B: Tensor(T, 3), D_act: Matrix(T), space: CasSpace) void {
    for (0..space.nact) |u| for (0..space.nact) |v| {
        const val_D = D_act.at(u, v);

        if (val_D == 0) continue;

        for (0..space.ncore) |j| for (0..W.shape[2]) |P| {
            W.ptr(.{ j, v, P }).* += val_D * B.at(.{ space.ncore + u, j, P });
        };
    };
}

/// Accumulates the active 2-RDM contracted with fitting integrals, Q_uvP += sum_wx d_uvwx B_WXP.
fn accumulateRdmAux(comptime T: type, Q: *Tensor(T, 3), B: Tensor(T, 3), d_act: Tensor(T, 4), space: CasSpace) void {
    const nact = space.nact;

    for (0..nact) |u| for (0..nact) |v| for (0..nact) |w| for (0..nact) |x| {
        const val_d = d_act.at(.{ u, v, w, x });

        if (val_d == 0) continue;

        for (0..Q.shape[2]) |P| {
            Q.ptr(.{ u, v, P }).* += val_d * B.at(.{ space.ncore + w, space.ncore + x, P });
        }
    };
}

/// Adds to an (n, n, inner) tensor its transpose in the two orbital indices, turning kappa^T X into kappa^T X + X kappa for symmetric X.
fn addTransposed(comptime T: type, data: []T, n: usize, inner: usize) void {
    for (0..n) |p| for (p..n) |q| for (0..inner) |P| {
        const sum = data[(p * n + q) * inner + P] + data[(q * n + p) * inner + P];

        data[(p * n + q) * inner + P], data[(q * n + p) * inner + P] = .{ sum, sum };
    };
}
