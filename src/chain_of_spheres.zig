//! Implements the Chain-of-Spheres (COSX) semi-numerical exchange approximation for Hartree–Fock and DFT.

const std = @import("std");

const Allocator = std.mem.Allocator;

const BasisGrid = @import("molecular_grid.zig").BasisGrid;
const Becke = @import("molecular_grid.zig").Becke;
const Matrix = @import("tensor.zig").Matrix;
const MolecularSystem = @import("molecular_system.zig").MolecularSystem;
const Tensor = @import("tensor.zig").Tensor;
const Vector = @import("tensor.zig").Vector;

const axpy = @import("linear_algebra.zig").axpy;
const dot = @import("linear_algebra.zig").dot;
const gemv = @import("linear_algebra.zig").gemv;
const geru = @import("linear_algebra.zig").geru;

/// Options for the Chain-of-Spheres (COSX) semi-numerical exchange approximation.
pub const Options = struct {
    grid: GridOptions = .{},
};

/// Angular and radial COSX grid sizes; 50 radial shells keep exchange energies within ~0.1 mEh of the analytic exchange.
pub const GridOptions = struct {
    angular: usize = 110,
    radial: usize = 50,
};

/// Memory budget in bytes of one batch of point-potential matrices or of their density-contracted nuclear derivatives.
const BATCH_BYTES = 8 * 1024 * 1024;

/// Holds the outer quadrature and reusable buffers for analytic Gaussian-pair Coulomb potentials.
pub fn ChainOfSpheres(comptime T: type) type {
    return struct {
        points: Matrix(T),

        applied: Vector(T),
        weights: Vector(T),

        basis: BasisGrid(T),

        pots: Matrix(T),
        proj: Vector(T),

        nthreads: usize,

        /// Builds the Becke grid and allocates bounded point-potential and spin-density scratch storage.
        pub fn init(sys: MolecularSystem(T), opt: Options, generalized: bool, nthreads: usize, gpa: Allocator) !@This() {
            var grid = try (Becke(T){ .n_rad = opt.grid.radial, .n_leb = opt.grid.angular }).buildGrid(sys, gpa);
            errdefer grid[0].deinit(gpa);
            errdefer grid[1].deinit(gpa);

            const n_grid, const nbf = .{ grid[0].nrow(), sys.nbf };

            var basis = try BasisGrid(T).init(n_grid, nbf, false, false, gpa);
            errdefer basis.deinit(gpa);

            basis.evaluate(sys, grid[0]);

            const matrix_size = try std.math.mul(usize, nbf, nbf);

            const batch_size = @min(n_grid, @min(128, @max(1, BATCH_BYTES / @sizeOf(T) / matrix_size)));

            var pots = try Matrix(T).init(batch_size, matrix_size, gpa);
            errdefer pots.deinit(gpa);

            const density_size = if (generalized) 2 * nbf else nbf;

            var proj = try Vector(T).init(density_size, gpa);
            errdefer proj.deinit(gpa);

            return .{
                .points = grid[0],
                .weights = grid[1],
                .basis = basis,
                .pots = pots,
                .proj = proj,
                .applied = try Vector(T).init(density_size, gpa),
                .nthreads = nthreads,
            };
        }

        /// Releases the quadrature and point-potential contraction buffers.
        pub fn deinit(self: *@This(), gpa: Allocator) void {
            self.points.deinit(gpa);

            self.weights.deinit(gpa);
            self.applied.deinit(gpa);

            self.basis.deinit(gpa);

            self.pots.deinit(gpa);
            self.proj.deinit(gpa);
        }

        /// Adds density-contracted exchange to the Fock matrix before the SCF caller symmetrizes it.
        pub fn contractExchange(self: *@This(), F: *Matrix(T), P: Matrix(T), sys: MolecularSystem(T), exch_factor: T) void {
            if (exch_factor == 0) return;

            const n_grid, const nbf, const batch_size = .{ self.points.nrow(), sys.nbf, self.pots.nrow() };

            var start: usize = 0;

            while (start < n_grid) : (start += batch_size) {
                const count = @min(batch_size, n_grid - start);

                sys.pointPotentials(self.pots.sliceRows(0, count), self.points.sliceRows(start, count), self.nthreads);

                for (0..count) |g| {
                    const scale = -exch_factor * self.weights.at(start + g);
                    if (scale == 0) continue;

                    const phi = Vector(T).fromSlice(self.basis.phi.rowSlice(start + g));

                    const A = Matrix(T).fromSlice(nbf, nbf, self.pots.rowSlice(g));

                    for (0..P.nrow() / nbf) |sigma| {
                        gemv(T, &self.proj, P.sliceRows(sigma * nbf, nbf), phi, 1, 0, true);

                        applyPotential(T, &self.applied, A, self.proj);

                        var F_rows = F.sliceRows(sigma * nbf, nbf);

                        geru(T, &F_rows, phi, self.applied, scale);
                    }
                }
            }
        }

        /// Adds the exchange energy gradient 1/2 Tr(P dK/dX) at fixed density to the nuclear gradient G of shape (natom, 3).
        pub fn addGradient(self: *@This(), G: *Matrix(T), P: Matrix(T), sys: MolecularSystem(T), exch_factor: T, gpa: Allocator) !void {
            var dK = try Tensor(T, 3).initZero(.{ G.data.len, P.nrow(), P.ncol() }, gpa);
            defer dK.deinit(gpa);

            try self.exchangeDerivative(&dK, P, sys, exch_factor, gpa);

            for (G.data, 0..) |*g, X| g.* += 0.5 * dot(T, P.asVector(), dK.slice(X).asVector());
        }

        /// Adds the nuclear derivatives dK/dX of the unsymmetrized exchange at fixed density, the grid points moving with their atoms.
        pub fn exchangeDerivative(self: *@This(), dK: *Tensor(T, 3), P: Matrix(T), sys: MolecularSystem(T), exch_factor: T, gpa: Allocator) !void {
            if (exch_factor == 0) return;

            var ws = try DerivativeWorkspace(T).init(sys, P.nrow() / sys.nbf, self.pots.nrow(), gpa);
            defer ws.deinit(gpa);

            const n_grid, const batch_size = .{ self.points.nrow(), ws.Q.nrow() };

            var start: usize = 0;

            while (start < n_grid) : (start += batch_size) {
                const count = @min(batch_size, n_grid - start);

                const points = self.points.sliceRows(start, count);

                sys.pointPotentials(self.pots.sliceRows(0, count), points, self.nthreads);

                ws.project(sys, P, points);

                sys.pointPotentialsD1(ws.V.sliceRows(0, count), ws.Q.sliceRows(0, count), ws.ns * ws.ns, points, self.nthreads);

                for (0..count) |g| {
                    const scale, const o = .{ -exch_factor * self.weights.at(start + g), (start + g) * sys.atoms.len / n_grid };

                    if (scale == 0) continue;

                    Becke(T).logWeightGradient(sys, points.rowSlice(g)[0..3].*, o, ws.W.data, ws.dlnw.data);

                    self.addPointDerivative(dK, &ws, P, sys, g, o, scale);
                }
            }
        }

        /// Adds w_g[dphi (A q) + phi (A dq + dA q + dln(w_g) A q)] of one batch point g owned by atom o to every coordinate block of dK.
        fn addPointDerivative(self: *@This(), dK: *Tensor(T, 3), ws: *DerivativeWorkspace(T), P: Matrix(T), sys: MolecularSystem(T), g: usize, o: usize, scale: T) void {
            const nbf = sys.nbf;

            const phi, const A = .{ Vector(T).fromSlice(ws.basis.phi.rowSlice(g)), Matrix(T).fromSlice(nbf, nbf, self.pots.rowSlice(g)) };

            for (0..ws.ns) |sigma| {
                applyPotential(T, &self.applied, A, ws.Q.row(g).slice(sigma * ws.ns * nbf, ws.ns * nbf));

                for (0..dK.shape[0]) |X| {
                    ws.perturb(sys, P, A, g, sigma, X, o);

                    axpy(T, &ws.w, self.applied, ws.dlnw.at(X));

                    var dK_rows = dK.slice(X).asMatrix().sliceRows(sigma * nbf, nbf);

                    geru(T, &dK_rows, ws.dphi, self.applied, scale);

                    geru(T, &dK_rows, phi, ws.w, scale);
                }
            }
        }
    };
}

/// Basis values, gradients, projected densities, and contracted potential derivatives of one batch of COSX grid points.
fn DerivativeWorkspace(comptime T: type) type {
    return struct {
        basis: BasisGrid(T),

        Q: Matrix(T),
        V: Matrix(T),
        W: Vector(T),
        w: Vector(T),

        dq: Vector(T),

        dphi: Vector(T),
        dlnw: Vector(T),

        ns: usize,

        /// Allocates a batch whose contracted derivatives V of all 3(natom + 1) coordinates fit the memory budget.
        fn init(sys: MolecularSystem(T), ns: usize, max_batch: usize, gpa: Allocator) !@This() {
            const nbf, const nx = .{ sys.nbf, 3 * (sys.atoms.len + 1) };

            const batch = @min(max_batch, @max(1, BATCH_BYTES / @sizeOf(T) / (ns * ns * nx * nbf)));

            var basis = try BasisGrid(T).init(batch, nbf, true, false, gpa);
            errdefer basis.deinit(gpa);

            var Q = try Matrix(T).init(batch, ns * ns * nbf, gpa);
            errdefer Q.deinit(gpa);

            var V = try Matrix(T).init(batch, ns * ns * nx * nbf, gpa);
            errdefer V.deinit(gpa);

            var dphi = try Vector(T).init(nbf, gpa);
            errdefer dphi.deinit(gpa);

            var dq = try Vector(T).init(ns * nbf, gpa);
            errdefer dq.deinit(gpa);

            var w = try Vector(T).init(ns * nbf, gpa);
            errdefer w.deinit(gpa);

            var W = try Vector(T).init(sys.atoms.len, gpa);
            errdefer W.deinit(gpa);

            const dlnw = try Vector(T).init(nx - 3, gpa);

            return .{ .basis = basis, .Q = Q, .V = V, .dphi = dphi, .dq = dq, .w = w, .W = W, .dlnw = dlnw, .ns = ns };
        }

        /// Frees the batch buffers.
        fn deinit(self: *@This(), gpa: Allocator) void {
            self.basis.deinit(gpa);

            self.Q.deinit(gpa);
            self.V.deinit(gpa);
            self.W.deinit(gpa);
            self.w.deinit(gpa);

            self.dq.deinit(gpa);

            self.dphi.deinit(gpa);
            self.dlnw.deinit(gpa);
        }

        /// Evaluates the basis with gradients on the batch points and the projections q_g = P^T phi(r_g) of every spin row block.
        fn project(self: *@This(), sys: MolecularSystem(T), P: Matrix(T), points: Matrix(T)) void {
            const nbf = sys.nbf;

            self.basis.evaluate(sys, points);

            for (0..points.nrow()) |g| for (0..self.ns) |sigma| {
                var q = self.Q.row(g).slice(sigma * self.ns * nbf, self.ns * nbf);

                gemv(T, &q, P.sliceRows(sigma * nbf, nbf), Vector(T).fromSlice(self.basis.phi.rowSlice(g)), 1, 0, true);
            };
        }

        /// Forms dphi/dX of batch point g owned by atom o and w = A P^T dphi + dA/dX q for spin row block sigma and coordinate X.
        fn perturb(self: *@This(), sys: MolecularSystem(T), P: Matrix(T), A: Matrix(T), g: usize, sigma: usize, X: usize, o: usize) void {
            const nbf, const nx, const atom, const grad = .{ sys.nbf, 3 * (sys.atoms.len + 1), X / 3, self.basis.gradients()[X % 3] };

            const own: T, const id: i32 = .{ @floatFromInt(@intFromBool(atom == o)), @intCast(atom) };

            for (self.dphi.data, grad.rowSlice(g), sys.bf2at) |*d, dg, at| d.* = dg * (own - @as(T, @floatFromInt(@intFromBool(at == id))));

            gemv(T, &self.dq, P.sliceRows(sigma * nbf, nbf), self.dphi, 1, 0, true);

            applyPotential(T, &self.w, A, self.dq);

            for (0..self.ns) |tau| {
                const V_row, const w = .{ self.V.rowSlice(g)[(sigma * self.ns + tau) * nx * nbf ..], self.w.data[tau * nbf ..][0..nbf] };

                for (w, V_row[X * nbf ..][0..nbf], V_row[(nx - 3 + X % 3) * nbf ..][0..nbf]) |*wv, v, vc| {
                    wv.* += v + if (atom == o) vc else 0;
                }
            }
        }
    };
}

/// Applies the point potential A to every spatial block of a spin-blocked vector, y_tau = A x_tau.
fn applyPotential(comptime T: type, y: *Vector(T), A: Matrix(T), x: Vector(T)) void {
    const nbf = A.nrow();

    for (0..x.length() / nbf) |tau| {
        var y_tau = y.slice(tau * nbf, nbf);

        gemv(T, &y_tau, A, x.slice(tau * nbf, nbf), 1, 0, false);
    }
}
