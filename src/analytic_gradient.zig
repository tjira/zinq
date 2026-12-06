//! Shared analytic nuclear gradient engine evaluating dual-number energy derivatives with unrelaxed, CPHF, or Z-vector orbital relaxation.

const std = @import("std");

const Allocator = std.mem.Allocator;

const CphfSolver = @import("orbital_response.zig").CphfSolver;
const DualMatrix = @import("dual.zig").DualMatrix;
const DualTensor = @import("dual.zig").DualTensor;
const FittingDerivativeWorkspace = @import("density_fitting.zig").FittingDerivativeWorkspace;
const Integrals = @import("molecular_integrals.zig").Result;
const Matrix = @import("tensor.zig").Matrix;
const Tensor = @import("tensor.zig").Tensor;

const freeMatrices = @import("tensor.zig").freeMatrices;
const gemm = @import("linear_algebra.zig").gemm;
const initMatrices = @import("tensor.zig").initMatrices;

/// Orbital relaxation of the gradient: none for stationary energies, CPHF-relaxed dC/dx, or HF Z-vectors contracted with CPHF residuals.
pub fn Relaxation(comptime T: type) type {
    return union(enum) {
        none,
        cphf: Tensor(T, 3),
        z_vector: struct { solver: *CphfSolver(T), Z: []const Matrix(T) },
    };
}

/// Dual AO two-electron quantity of one nuclear coordinate, either four-center integrals g + eps dg or the fitting tensor B + eps dB.
pub fn DualCoulomb(comptime T: type) type {
    return union(enum) {
        four: DualTensor(T, 4),
        ri: DualTensor(T, 3),
    };
}

/// Per-coordinate dual AO core Hamiltonian and two-electron integrals, using the fitting tensor whenever it is present.
pub fn DerivativeIntegrals(comptime T: type) type {
    return struct {
        ints: Integrals(T),

        deriv_ws: ?FittingDerivativeWorkspace(T),

        /// Prepares the fitting tensor derivative workspace when the integrals are density fitted.
        pub fn init(ints: Integrals(T), gpa: Allocator) !@This() {
            var deriv_ws: ?FittingDerivativeWorkspace(T) = null;

            if (ints.B) |B| deriv_ws = try FittingDerivativeWorkspace(T).init(ints.J.?, B.shape, gpa);

            return .{ .ints = ints, .deriv_ws = deriv_ws };
        }

        /// Frees the fitting tensor derivative workspace.
        pub fn deinit(self: *@This(), gpa: Allocator) void {
            if (self.deriv_ws) |*w| w.deinit(gpa);
        }

        /// Returns the dual two-electron quantity of coordinate coord, valid until the next call.
        pub fn coulomb(self: *@This(), coord: usize, gpa: Allocator) !DualCoulomb(T) {
            if (self.deriv_ws) |*w| return .{ .ri = try w.evaluateCoord(self.ints, coord, gpa) };

            return .{ .four = DualTensor(T, 4).fromTensors(self.ints.g.?, self.ints.dg.?.slice(coord)) };
        }

        /// Returns the dual core Hamiltonian H + eps dH/dx of coordinate coord.
        pub fn hamiltonian(self: @This(), coord: usize) DualMatrix(T) {
            return DualMatrix(T).fromMatrices(self.ints.H.?, self.ints.dH.?.slice(coord).asMatrix());
        }
    };
}

/// Unrelaxed orbital connection dC = -C (C^T dS C) / 2 that keeps the orbitals orthonormal to first order without orbital response.
pub fn UnrelaxedConnection(comptime T: type) type {
    return struct {
        dC: Matrix(T),

        temp: Matrix(T),
        S_mo: Matrix(T),

        /// Allocates the orbital derivative and the intermediate overlap matrices.
        pub fn init(nbf: usize, nmo: usize, gpa: Allocator) !@This() {
            var dC = try Matrix(T).init(nbf, nmo, gpa);
            errdefer dC.deinit(gpa);

            var temp = try Matrix(T).init(nbf, nmo, gpa);
            errdefer temp.deinit(gpa);

            var S_mo = try Matrix(T).init(nmo, nmo, gpa);
            errdefer S_mo.deinit(gpa);

            return .{ .dC = dC, .temp = temp, .S_mo = S_mo };
        }

        /// Deallocates the orbital derivative and the intermediate overlap matrices.
        pub fn deinit(self: *@This(), gpa: Allocator) void {
            self.S_mo.deinit(gpa);
            self.temp.deinit(gpa);

            self.dC.deinit(gpa);
        }

        /// Returns the dual coefficients C + eps dC with dC = -C (C^T dS C) / 2, valid until the next call.
        pub fn evaluate(self: *@This(), C: Matrix(T), dS_ao: Matrix(T)) DualMatrix(T) {
            gemm(T, &self.temp, dS_ao, C, 1, 0, false, false);

            gemm(T, &self.S_mo, C, self.temp, 1, 0, true, false);

            gemm(T, &self.dC, C, self.S_mo, -0.5, 0, false, false);

            return DualMatrix(T).fromMatrices(C, self.dC);
        }
    };
}

/// Evaluates dE/dx = dV_nuc/dx + [E(C_d, H_d, g_d)]_eps + relaxation for every state, with the dual energy contracted by method.accumulate.
pub fn calculateAnalyticGradient(comptime T: type, ints: Integrals(T), C: Matrix(T), relax: Relaxation(T), method: anytype, nstates: usize, gpa: Allocator) ![]Matrix(T) {
    const natoms, const nbf = .{ ints.sys.atoms.len, C.nrow() };

    const grads = try initMatrices(T, nstates, natoms, 3, gpa);
    errdefer freeMatrices(T, grads, gpa);

    var grad_nuc = try ints.sys.nuclearRepulsionGradient(gpa);
    defer grad_nuc.deinit(gpa);

    for (grads) |g| @memcpy(g.data, grad_nuc.data);

    var dints = try DerivativeIntegrals(T).init(ints, gpa);
    defer dints.deinit(gpa);

    var unrel = try UnrelaxedConnection(T).init(nbf, C.ncol(), gpa);
    defer unrel.deinit(gpa);

    var R: ?Matrix(T) = if (relax == .z_vector) try Matrix(T).init(nbf, nbf, gpa) else null;
    defer if (R) |*r| r.deinit(gpa);

    for (0..3 * natoms) |coord| {
        const C_d = switch (relax) {
            .cphf => |dC| DualMatrix(T).fromMatrices(C, dC.slice(coord).asMatrix()),
            else => unrel.evaluate(C, ints.dS.?.slice(coord).asMatrix()),
        };

        const two_d = try dints.coulomb(coord, gpa);

        try method.accumulate(grads, coord, C_d, dints.hamiltonian(coord), two_d, gpa);

        if (relax == .z_vector) {
            const zv = relax.z_vector;

            const ref_B = zv.solver.hfres.ints.B;

            const shared_fit = two_d == .ri and ref_B != null and ref_B.?.data.ptr == ints.B.?.data.ptr;

            try zv.solver.unrelaxedResidual(&R.?, coord, if (shared_fit) two_d.ri.der else null, gpa);

            for (zv.Z, grads) |z, *g| g.ptr(coord / 3, coord % 3).* += contractVirtualOccupied(T, z, R.?, zv.solver.nocc);
        }
    }

    return grads;
}

/// Builds L_ai = Y_ai - Y_ia with Y = h gamma^T + <tq|rs> Gamma_pqrs from symmetrized spin-orbital RDMs, summing both spins if restricted.
pub fn buildOrbitalLagrangian(comptime T: type, L: *Matrix(T), h_ms: Matrix(T), g_ms: Tensor(T, 4), rdm: anytype, nocc: usize, gpa: Allocator) !void {
    const gamma, const Gamma = rdm;

    const nsp, const nmo = .{ h_ms.nrow(), L.nrow() };

    const nspin, const n3 = .{ nsp / nmo, nsp * nsp * nsp };

    const no, const nv = .{ nspin * nocc, nsp - nspin * nocc };

    L.zero();

    if (no == 0 or nv == 0) return;

    const G, const Gs = .{ g_ms.matrixView(nsp, n3), Gamma.matrixView(nsp, n3) };

    var Y_vo = try Matrix(T).init(nv, no, gpa);
    defer Y_vo.deinit(gpa);

    var Y_ov = try Matrix(T).init(no, nv, gpa);
    defer Y_ov.deinit(gpa);

    gemm(T, &Y_vo, G.sliceRows(no, nv), Gs.sliceRows(0, no), 1, 0, false, true);

    gemm(T, &Y_vo, h_ms.sliceRows(no, nv), gamma.sliceRows(0, no), 1, 1, false, true);

    gemm(T, &Y_ov, G.sliceRows(0, no), Gs.sliceRows(no, nv), 1, 0, false, true);

    gemm(T, &Y_ov, h_ms.sliceRows(0, no), gamma.sliceRows(no, nv), 1, 1, false, true);

    for (nocc..nmo) |a| for (0..nocc) |i| for (0..nspin) |sigma| {
        const as, const is = .{ nspin * a + sigma - no, nspin * i + sigma };

        L.ptr(a, i).* += Y_vo.at(as, is) - Y_ov.at(is, as);
    };
}

/// Contracts the virtual-occupied blocks of the Z-vector and the CPHF residual as sum_ai Z_ai R_ai.
fn contractVirtualOccupied(comptime T: type, Z: Matrix(T), R: Matrix(T), nocc: usize) T {
    var sum: T = 0;

    for (nocc..Z.nrow()) |a| for (0..nocc) |i| {
        sum += Z.at(a, i) * R.at(a, i);
    };

    return sum;
}
