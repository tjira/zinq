//! Solves the Coupled-Perturbed Hartree-Fock equations for orbital responses and the Hartree-Fock Z-vector equations for gradients.

const std = @import("std");

const Allocator = std.mem.Allocator;

const ChainOfSpheres = @import("chain_of_spheres.zig").ChainOfSpheres;
const Diis = @import("diis.zig").Diis;
const HartreeFockResult = @import("hartree_fock.zig").Result;
const Matrix = @import("tensor.zig").Matrix;
const FittingDerivativeWorkspace = @import("density_fitting.zig").FittingDerivativeWorkspace;
const RiFlags = @import("density_fitting.zig").RiFlags;
const ResponseOptions = @import("hartree_fock.zig").ResponseOptions;
const RiWorkspace = @import("density_fitting.zig").RiWorkspace;
const Tensor = @import("tensor.zig").Tensor;
const Vector = @import("tensor.zig").Vector;

const ao2mo1eScratch = @import("integral_transform.zig").ao2mo1eScratch;
const contractFockDerivative = @import("two_electron_contraction.zig").contractFockDerivative;
const contractResponseHessian = @import("two_electron_contraction.zig").contractResponseHessian;
const formatElapsed = @import("read_write.zig").formatElapsed;
const hfExchangeFactor = @import("hartree_fock.zig").hfExchangeFactor;
const rotateCoefficients = @import("integral_transform.zig").rotateCoefficients;
const occupationNumber = @import("hartree_fock.zig").occupationNumber;
const occupiedCount = @import("hartree_fock.zig").occupiedCount;
const printf = @import("read_write.zig").printf;
const syevd = @import("linear_algebra.zig").syevd;

/// Orbital energy gap (Eh) below which orbitals in the same occupied or virtual sector are treated as degenerate.
const DEGENERACY_THRESHOLD = 1e-7;

/// Relative off-diagonal Fock perturbation threshold below which degenerate orbitals stay uncoupled, preserving spin blocks.
const COUPLING_THRESHOLD = 1e-12;

/// Iterative Hartree-Fock response solver for M U = b with M_ai,bj = (e_a - e_i) d_ab d_ij + (A + B)_ai,bj, shared by CPHF and Z-vector.
pub fn CphfSolver(comptime T: type) type {
    return struct {
        hfres: HartreeFockResult(T),

        opt: ResponseOptions,
        ws: CphfWorkspace(T),

        ri_ws: ?RiWorkspace(T),

        nocc: usize,

        exch_factor: T,
        dens_factor: T,

        deriv_ws: ?FittingDerivativeWorkspace(T),

        dK: ?Tensor(T, 3),

        cosx: ?*ChainOfSpheres(T),

        /// Prepares the response workspaces from four-center or fitted Coulomb integrals, taking the exchange from COSX when given.
        pub fn init(hfres: HartreeFockResult(T), cosx: ?*ChainOfSpheres(T), opt: ResponseOptions, gpa: Allocator) !@This() {
            const generalized, const C = .{ hfres.isGeneralized(), hfres.C_mo };

            _ = hfres.ints.dS orelse return error.MissingIntegrals;
            _ = hfres.ints.dH orelse return error.MissingIntegrals;

            const four_center = hfres.ints.g != null;

            if (four_center and hfres.ints.dg == null) return error.MissingIntegrals;

            if (!four_center and hfres.ints.B == null) return error.MissingIntegrals;

            const nocc, const nbf = .{ occupiedCount(generalized, hfres.ints.sys.nel), C.shape[0] };

            var ws = try CphfWorkspace(T).init(nbf, gpa);
            errdefer ws.deinit(gpa);

            var ri_ws: ?RiWorkspace(T) = null;
            errdefer if (ri_ws) |*w| w.deinit(gpa);

            var deriv_ws: ?FittingDerivativeWorkspace(T) = null;
            errdefer if (deriv_ws) |*w| w.deinit(gpa);

            var dK = try cosxDerivative(T, hfres, cosx, gpa);
            errdefer if (dK) |*t| t.deinit(gpa);

            if (!four_center) {
                const B, const J = .{ hfres.ints.B.?, hfres.ints.J orelse return error.MissingIntegrals };

                _ = hfres.ints.dI orelse return error.MissingIntegrals;
                _ = hfres.ints.dJ orelse return error.MissingIntegrals;

                _ = hfres.ints.I orelse return error.MissingIntegrals;

                deriv_ws = try FittingDerivativeWorkspace(T).init(J, B.shape, gpa);

                const flags: RiFlags = .{ .exchange = dK == null, .generalized = generalized, .response = true };

                ri_ws = try RiWorkspace(T).init(hfres.ints.sys.nbf, J.nrow(), nocc, flags, gpa);

                if (dK == null) ri_ws.?.updateExchange(B, C);
            }

            return .{
                .hfres = hfres,
                .opt = opt,
                .ws = ws,
                .ri_ws = ri_ws,
                .deriv_ws = deriv_ws,
                .dK = dK,
                .cosx = cosx,
                .nocc = nocc,
                .exch_factor = hfExchangeFactor(T, generalized),
                .dens_factor = occupationNumber(T, generalized),
            };
        }

        /// Frees the response workspaces.
        pub fn deinit(self: *@This(), gpa: Allocator) void {
            if (self.deriv_ws) |*w| w.deinit(gpa);

            if (self.dK) |*t| t.deinit(gpa);

            if (self.ri_ws) |*w| w.deinit(gpa);

            self.ws.deinit(gpa);
        }

        /// Builds the MO derivative Fock matrix F^x and overlap derivative S^x of coordinate c, reusing a precomputed dB if given.
        pub fn buildPerturbation(self: *@This(), c: usize, dB_ao: ?Tensor(T, 3), gpa: Allocator) !void {
            const ints, const C, const P, const ws = .{ self.hfres.ints, self.hfres.C_mo, self.hfres.P_ao, &self.ws };

            @memcpy(ws.F_x.data, ints.dH.?.slice(c).data);

            if (self.ri_ws) |*w| {
                const dB = dB_ao orelse blk: {
                    _ = try self.deriv_ws.?.evaluateCoord(ints, c, gpa);

                    break :blk self.deriv_ws.?.dB_ao;
                };

                w.contractFockDerivative(&ws.F_x, ints.B.?, dB, P, C);
            }

            if (self.ri_ws == null) contractFockDerivative(T, &ws.F_x, ints.dg.?, c, P, self.exchange4c());

            if (self.dK) |dK| for (ws.F_x.data, dK.slice(c).data) |*f, d| {
                f.* += d;
            };

            ws.F_x.symmetrize();

            ao2mo1eScratch(T, &ws.F_x_mo, ws.F_x, C, &ws.half);

            ao2mo1eScratch(T, &ws.S_x_mo, ints.dS.?.slice(c).asMatrix(), C, &ws.half);
        }

        /// Iterates U_ai = (e_i S_ai - F_ai - V_ai[U]) / (e_a - e_i) with DIIS until U and the response density converge.
        pub fn iterate(self: *@This(), io: std.Io, log: bool, gpa: Allocator) !void {
            const ws, const e, const nbf = .{ &self.ws, self.hfres.e_mo, self.ws.U_x.nrow() };

            var diis_acc: ?Diis(T) = if (self.opt.diis) |d| if (d > 0) Diis(T).init(d) else null else null;
            defer if (diis_acc) |*d| d.deinit(gpa);

            ws.P_x.zero();

            for (0..self.opt.iterations) |i| {
                var timer = std.Io.Timestamp.now(io, .real);

                if (diis_acc != null) @memcpy(ws.U_p.data, ws.U_x.data);

                const rms_dp = try self.applyResponse();

                const rms_du = updateOrbitalRotations(T, &ws.U_x, ws.F_x_mo, ws.V_x_mo, ws.S_x_mo, e, self.nocc);

                if (diis_acc) |*d| {
                    for (0..nbf) |p| for (0..nbf) |q| {
                        ws.E_diis.ptr(p, q).* = ws.U_x.at(p, q) - ws.U_p.at(p, q);
                    };

                    try d.update(&ws.U_x, ws.E_diis, false, gpa);

                    for (0..self.nocc) |k| for (self.nocc..nbf) |a| {
                        ws.U_x.ptr(k, a).* = -ws.S_x_mo.at(k, a) - ws.U_x.at(a, k);
                    };
                }

                if (log) {
                    var time_buf: [32]u8 = undefined;

                    const time_str = formatElapsed(&time_buf, timer.untilNow(io, .real));

                    const diis_tag = if (diis_acc) |d| (if (d.err_hist.items.len >= 2) "DIIS" else "") else "";

                    try printf(io, "{d:4} {e:9.3} {e:9.3} {s:9} {s}\n", .{ i + 1, rms_du, rms_dp, time_str, diis_tag });
                }

                if (rms_du < self.opt.threshold and rms_dp < self.opt.threshold) break;
            } else {
                std.log.err("CPHF RESPONSE DID NOT CONVERGE WITHIN {d} ITERATIONS", .{self.opt.iterations});

                return error.CphfDidNotConverge;
            }
        }

        /// Solves the Z-vector equation M Z = -L for the orbital Lagrangian L_ai, storing Z_ai in the virtual-occupied block.
        pub fn solveZVector(self: *@This(), Z: *Matrix(T), L: Matrix(T), io: std.Io, log: bool, gpa: Allocator) !void {
            const ws = &self.ws;

            @memcpy(ws.F_x_mo.data, L.data);

            ws.S_x_mo.zero();

            initOrbitalRotations(T, &ws.U_x, ws.F_x_mo, ws.S_x_mo, self.hfres.e_mo, self.nocc);

            try self.iterate(io, log, gpa);

            @memcpy(Z.data, ws.U_x.data);
        }

        /// Evaluates the CPHF residual R_ai = F_ai + V_ai[-S/2] - (e_a + e_i) S_ai / 2 of coordinate c at the unrelaxed orbital connection.
        pub fn unrelaxedResidual(self: *@This(), R: *Matrix(T), c: usize, dB_ao: ?Tensor(T, 3), gpa: Allocator) !void {
            const ws, const e, const nbf = .{ &self.ws, self.hfres.e_mo, self.ws.U_x.nrow() };

            try self.buildPerturbation(c, dB_ao, gpa);

            for (ws.U_x.data, ws.S_x_mo.data) |*u, s| u.* = -0.5 * s;

            _ = try self.applyResponse();

            R.zero();

            for (self.nocc..nbf) |a| for (0..self.nocc) |i| {
                R.ptr(a, i).* = ws.F_x_mo.at(a, i) + ws.V_x_mo.at(a, i) - 0.5 * (e.at(a) + e.at(i)) * ws.S_x_mo.at(a, i);
            };
        }

        /// Contracts the response density of the occupied columns of C U into the MO response potential V[U], returning the density change.
        fn applyResponse(self: *@This()) !T {
            const ints, const C, const ws = .{ self.hfres.ints, self.hfres.C_mo, &self.ws };

            try rotateCoefficients(T, &ws.dC_x, ws.U_x, C);

            const rms_dp = computeResponseDensity(T, &ws.P_x, ws.dC_x, C, self.nocc, self.dens_factor);

            ws.V_x.zero();

            if (self.ri_ws) |*w| w.contractResponseHessian(&ws.V_x, ints.B.?, ws.P_x, ws.dC_x);

            if (self.ri_ws == null) contractResponseHessian(T, &ws.V_x, ints.g.?, ws.P_x, self.exchange4c());

            if (self.cosx) |cosx| cosx.contractExchange(&ws.V_x, ws.P_x, ints.sys, self.exch_factor);

            ws.V_x.symmetrize();

            ao2mo1eScratch(T, &ws.V_x_mo, ws.V_x, C, &ws.half);

            return rms_dp;
        }

        /// Returns the exchange scaling of the four-center contractions, zero when COSX provides the exchange.
        fn exchange4c(self: @This()) T {
            return if (self.dK != null) 0 else self.exch_factor;
        }
    };
}

/// Scratch memory buffers for storing perturbed density, potential, and orbital rotation matrices during CPHF iterations.
fn CphfWorkspace(comptime T: type) type {
    return struct {
        F_x: Matrix(T),
        P_x: Matrix(T),
        U_x: Matrix(T),
        U_p: Matrix(T),
        V_x: Matrix(T),

        F_x_mo: Matrix(T),
        S_x_mo: Matrix(T),
        V_x_mo: Matrix(T),

        dC_x: Matrix(T),
        half: Matrix(T),

        E_diis: Matrix(T),

        /// Allocates every square scratch matrix required for CPHF orbital response calculations.
        pub fn init(nbf: usize, gpa: Allocator) !@This() {
            const names = @typeInfo(@This()).@"struct".field_names;

            var self: @This() = undefined;

            var done: usize = 0;

            errdefer inline for (names, 0..) |name, k| if (k < done) @field(self, name).deinit(gpa);

            inline for (names) |name| {
                @field(self, name) = try Matrix(T).init(nbf, nbf, gpa);

                done += 1;
            }

            return self;
        }

        /// Deallocates all intermediate scratch matrices allocated for CPHF iterations.
        pub fn deinit(self: *@This(), gpa: Allocator) void {
            inline for (@typeInfo(@This()).@"struct".field_names) |name| @field(self, name).deinit(gpa);
        }
    };
}

/// Computes first-order derivatives of MO coefficients and energies via CPHF, plus coordinate rotations for coupled degenerate blocks.
pub fn orbitalResponse(comptime T: type, io: std.Io, solver: *CphfSolver(T), log: bool, gpa: Allocator) !struct { Tensor(T, 3), Matrix(T), ?Tensor(T, 3) } {
    const ncoord, const nbf = .{ 3 * solver.hfres.ints.sys.atoms.len, solver.hfres.C_mo.shape[0] };

    var dC = try Tensor(T, 3).initZero(.{ ncoord, nbf, nbf }, gpa);
    errdefer dC.deinit(gpa);

    var de = try Matrix(T).initZero(ncoord, nbf, gpa);
    errdefer de.deinit(gpa);

    var Q: ?Tensor(T, 3) = null;
    errdefer if (Q) |*q| q.deinit(gpa);

    try solveCPHF(T, io, &dC, &de, &Q, solver, log, gpa);

    return .{ dC, de, Q };
}

/// Solves the Coupled-Perturbed Hartree-Fock equations of every nuclear coordinate for the first-order orbital response.
fn solveCPHF(comptime T: type, io: std.Io, dC: *Tensor(T, 3), de: *Matrix(T), Q: *?Tensor(T, 3), solver: *CphfSolver(T), log: bool, gpa: Allocator) !void {
    const ws, const e = .{ &solver.ws, solver.hfres.e_mo };

    const blk = try gpa.alloc(usize, ws.U_x.nrow());
    defer gpa.free(blk);

    assignDegenerateBlocks(T, blk, e, solver.nocc);

    for (0..3 * solver.hfres.ints.sys.atoms.len) |c| {
        if (log) {
            try printf(io, "\nSOLVING CPHF FOR COORDINATE {d}\n", .{c + 1});

            try printf(io, "{s:4} {s:9} {s:9} {s:9}\n", .{ "ITER", "RMS(DU)", "RMS(DP)", "TIME" });
        }

        try solver.buildPerturbation(c, null, gpa);

        initOrbitalRotations(T, &ws.U_x, ws.F_x_mo, ws.S_x_mo, e, solver.nocc);

        try solver.iterate(io, log, gpa);

        _ = try solver.applyResponse();

        try finalizeCoordinateResponse(T, dC, de, Q, solver, c, blk, gpa);
    }
}

/// Assigns orbitals in the same occupied or virtual sector connected within DEGENERACY_THRESHOLD to a shared block id.
fn assignDegenerateBlocks(comptime T: type, blk: []usize, e: Vector(T), nocc: usize) void {
    const nbf = blk.len;

    @memset(blk, nbf);

    var next_id: usize = 0;

    for ([2][2]usize{ .{ 0, nocc }, .{ nocc, nbf } }) |range| {
        for (range[0]..range[1]) |seed| if (blk[seed] == nbf) {
            blk[seed] = next_id;

            var changed = true;

            while (changed) {
                changed = false;

                for (range[0]..range[1]) |p| if (blk[p] == next_id) {
                    for (range[0]..range[1]) |q| if (blk[q] == nbf and @abs(e.at(p) - e.at(q)) <= DEGENERACY_THRESHOLD) {
                        blk[q], changed = .{ next_id, true };
                    };
                };
            }

            next_id += 1;
        };
    }
}

/// Initializes the orbital rotation matrix from MO overlap and bare Fock derivatives.
fn initOrbitalRotations(comptime T: type, U_x: *Matrix(T), F_x_mo: Matrix(T), S_x_mo: Matrix(T), e: Vector(T), nocc: usize) void {
    const nbf = U_x.nrow();

    for (0..nbf) |p| for (0..nbf) |q| {
        U_x.ptr(p, q).* = -0.5 * S_x_mo.at(p, q);
    };

    for (nocc..nbf) |a| for (0..nocc) |i| {
        const diff = e.at(a) - e.at(i);

        if (@abs(diff) > DEGENERACY_THRESHOLD) {
            const u_ai = (e.at(i) * S_x_mo.at(a, i) - F_x_mo.at(a, i)) / diff;

            U_x.ptr(a, i).*, U_x.ptr(i, a).* = .{ u_ai, -S_x_mo.at(i, a) - u_ai };
        }
    };
}

/// Forms the first-order response density matrix from perturbed orbital coefficients.
fn computeResponseDensity(comptime T: type, P_x: *Matrix(T), dC_x: Matrix(T), C: Matrix(T), nocc: usize, dens_factor: T) T {
    const nbf = P_x.nrow();

    var sum_sq_dp: T = 0;

    for (0..nbf) |mu| for (0..nbf) |nu| {
        var sum: T = 0;

        for (0..nocc) |k| {
            sum += dens_factor * (dC_x.at(mu, k) * C.at(nu, k) + C.at(mu, k) * dC_x.at(nu, k));
        }

        const diff = sum - P_x.at(mu, nu);

        sum_sq_dp += diff * diff;

        P_x.ptr(mu, nu).* = sum;
    };

    return @sqrt(sum_sq_dp / @as(T, @floatFromInt(nbf * nbf)));
}

/// Updates occupied-virtual orbital rotations using the response potential and overlap derivative.
fn updateOrbitalRotations(comptime T: type, U_x: *Matrix(T), F_x_mo: Matrix(T), V_x_mo: Matrix(T), S_x_mo: Matrix(T), e: Vector(T), nocc: usize) T {
    const nbf = U_x.nrow();

    var sum_sq_du: T = 0;

    for (nocc..nbf) |a| for (0..nocc) |k| {
        const prev, const delta_e = .{ U_x.at(a, k), e.at(a) - e.at(k) };

        const f = F_x_mo.at(a, k);
        const v = V_x_mo.at(a, k);
        const s = S_x_mo.at(a, k);

        U_x.ptr(a, k).* = if (@abs(delta_e) > DEGENERACY_THRESHOLD) (e.at(k) * s - f - v) / delta_e else -0.5 * s;

        const diff = U_x.at(a, k) - prev;

        sum_sq_du += diff * diff;
    };

    const nrot = (nbf - nocc) * nocc;

    const rms_du = if (nrot == 0) 0 else @sqrt(sum_sq_du / @as(T, @floatFromInt(nrot)));

    for (0..nocc) |k| for (nocc..nbf) |a| {
        U_x.ptr(k, a).* = -S_x_mo.at(k, a) - U_x.at(a, k);
    };

    return rms_du;
}

/// Computes complete orbital rotations, back-transforms to AO basis, and canonicalizes coupled degenerate blocks.
fn finalizeCoordinateResponse(comptime T: type, dC: *Tensor(T, 3), de: *Matrix(T), Q: *?Tensor(T, 3), s: *CphfSolver(T), c: usize, blk: []const usize, gpa: Allocator) !void {
    const ws, const C, const e = .{ &s.ws, s.hfres.C_mo, s.hfres.e_mo };

    const nbf = ws.U_x.nrow();

    for (0..nbf) |p| for (0..nbf) |q| {
        const delta_e = e.at(q) - e.at(p);

        const f = ws.F_x_mo.at(p, q);
        const v = ws.V_x_mo.at(p, q);

        const sx = ws.S_x_mo.at(p, q);

        const canonical = blk[p] != blk[q] and @abs(delta_e) > DEGENERACY_THRESHOLD;

        ws.U_x.ptr(p, q).* = if (canonical) (f + v - e.at(q) * sx) / delta_e else -0.5 * sx;
    };

    try rotateCoefficients(T, &ws.dC_x, ws.U_x, C);

    for (0..nbf) |mu| for (0..nbf) |p| {
        dC.ptr(.{ c, mu, p }).* = ws.dC_x.at(mu, p);
    };

    for (0..nbf) |p| {
        de.ptr(c, p).* = fockPerturbation(T, ws.*, e, p, p);
    }

    try canonicalizeDegenerateBlocks(T, de, Q, ws.*, e, c, blk, gpa);
}

/// Evaluates the symmetric first-order MO Fock perturbation F^x_pq + V^x_pq - (e_p + e_q) S^x_pq / 2.
fn fockPerturbation(comptime T: type, ws: CphfWorkspace(T), e: Vector(T), p: usize, q: usize) T {
    return ws.F_x_mo.at(p, q) + ws.V_x_mo.at(p, q) - 0.5 * (e.at(p) + e.at(q)) * ws.S_x_mo.at(p, q);
}

/// Diagonalizes coupled components of the first-order Fock perturbation inside each degenerate orbital block.
fn canonicalizeDegenerateBlocks(comptime T: type, de: *Matrix(T), Q: *?Tensor(T, 3), ws: CphfWorkspace(T), e: Vector(T), c: usize, blk: []const usize, gpa: Allocator) !void {
    const nbf = blk.len;

    const idx = try gpa.alloc(usize, 2 * nbf);
    defer gpa.free(idx);

    const seen = try gpa.alloc(bool, 2 * nbf);
    defer gpa.free(seen);

    @memset(seen, false);

    const grp, const comp = .{ idx[0..nbf], idx[nbf..] };

    const visited, const in_comp = .{ seen[0..nbf], seen[nbf..] };

    for (0..nbf) |seed| if (!visited[seed]) {
        var ng: usize = 0;

        for (0..nbf) |p| if (blk[p] == blk[seed]) {
            visited[p], grp[ng], ng = .{ true, p, ng + 1 };
        };

        if (ng < 2) continue;

        var scale: T = 1;

        for (grp[0..ng]) |p| for (grp[0..ng]) |q| {
            scale = @max(scale, @abs(fockPerturbation(T, ws, e, p, q)));
        };

        const tol = COUPLING_THRESHOLD * scale;

        for (0..ng) |start| if (!in_comp[grp[start]]) {
            var nc: usize = 1;

            comp[0], in_comp[grp[start]] = .{ grp[start], true };

            var head: usize = 0;

            while (head < nc) : (head += 1) {
                for (grp[0..ng]) |q| if (!in_comp[q] and @abs(fockPerturbation(T, ws, e, comp[head], q)) > tol) {
                    comp[nc], in_comp[q], nc = .{ q, true, nc + 1 };
                };
            }

            if (nc >= 2) try diagonalizeDegenerateComponent(T, de, Q, ws, e, c, comp[0..nc], gpa);
        };
    };
}

/// Diagonalizes one coupled degenerate component of the Fock perturbation, updating orbital energy derivatives and block rotation Q_c.
fn diagonalizeDegenerateComponent(comptime T: type, de: *Matrix(T), Q: *?Tensor(T, 3), ws: CphfWorkspace(T), e: Vector(T), c: usize, comp: []const usize, gpa: Allocator) !void {
    const m = comp.len;

    var M_sub = try Matrix(T).init(m, m, gpa);
    defer M_sub.deinit(gpa);

    for (comp, 0..) |p, a| for (comp, 0..) |q, b| {
        M_sub.set(a, b, fockPerturbation(T, ws, e, p, q));
    };

    M_sub.symmetrize();

    var vals = try Vector(T).init(m, gpa);
    defer vals.deinit(gpa);

    var vecs = try Matrix(T).init(m, m, gpa);
    defer vecs.deinit(gpa);

    try syevd(T, &vals, &vecs, M_sub);

    if (Q.* == null) Q.* = try initIdentityStack(T, de.nrow(), ws.U_x.nrow(), gpa);

    for (comp, 0..) |p, a| for (comp, 0..) |q, b| {
        Q.*.?.ptr(.{ c, p, q }).* = vecs.at(a, b);
    };

    for (comp, 0..) |p, b| {
        de.ptr(c, p).* = vals.at(b);
    }
}

/// Allocates a stack of ncoord identity matrices of size nbf x nbf for coordinate-dependent degenerate subspace rotations.
fn initIdentityStack(comptime T: type, ncoord: usize, nbf: usize, gpa: Allocator) !Tensor(T, 3) {
    var Q = try Tensor(T, 3).initZero(.{ ncoord, nbf, nbf }, gpa);

    for (0..ncoord) |c| for (0..nbf) |p| {
        Q.ptr(.{ c, p, p }).* = 1;
    };

    return Q;
}

/// Returns the fixed-density COSX exchange derivatives dK/dX of all nuclear coordinates, or null without COSX exchange.
fn cosxDerivative(comptime T: type, hfres: HartreeFockResult(T), cosx_ws: ?*ChainOfSpheres(T), gpa: Allocator) !?Tensor(T, 3) {
    const cosx = cosx_ws orelse return null;

    const n, const sys = .{ hfres.P_ao.nrow(), hfres.ints.sys };

    var dK = try Tensor(T, 3).initZero(.{ 3 * sys.atoms.len, n, n }, gpa);
    errdefer dK.deinit(gpa);

    try cosx.exchangeDerivative(&dK, hfres.P_ao, sys, hfExchangeFactor(T, hfres.isGeneralized()), gpa);

    return dK;
}
