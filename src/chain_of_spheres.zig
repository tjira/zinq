//! Implements the Chain-of-Spheres (COSX) semi-numerical exchange approximation for Hartree–Fock and DFT.

const std = @import("std");

const Allocator = std.mem.Allocator;

const BasisGrid = @import("molecular_grid.zig").BasisGrid;
const Becke = @import("molecular_grid.zig").Becke;
const Matrix = @import("tensor.zig").Matrix;
const MolecularSystem = @import("molecular_system.zig").MolecularSystem;
const Vector = @import("tensor.zig").Vector;

const gemv = @import("linear_algebra.zig").gemv;
const geru = @import("linear_algebra.zig").geru;

/// Options for the Chain-of-Spheres (COSX) semi-numerical exchange approximation.
pub const Options = struct {
    grid: GridOptions = .{},
};

/// Angular and radial grid specifications for Chain-of-Spheres (COSX) numerical integration.
pub const GridOptions = struct {
    angular: usize = 50,
    radial: usize = 25,
};

/// Holds the outer quadrature and reusable buffers for analytic Gaussian-pair Coulomb potentials.
pub fn ChainOfSpheres(comptime T: type) type {
    return struct {
        points: Matrix(T),

        applied: Vector(T),
        weights: Vector(T),

        basis: BasisGrid(T),

        pots: Matrix(T),
        proj: Vector(T),

        /// Builds the Becke grid and allocates bounded point-potential and spin-density scratch storage.
        pub fn init(sys: MolecularSystem(T), opt: Options, generalized: bool, gpa: Allocator) !@This() {
            var grid = try (Becke(T){ .n_rad = opt.grid.radial, .n_leb = opt.grid.angular }).buildGrid(sys, gpa);
            errdefer grid[0].deinit(gpa);
            errdefer grid[1].deinit(gpa);

            const n_grid, const nbf = .{ grid[0].nrow(), sys.nbf };

            var basis = try BasisGrid(T).init(n_grid, nbf, false, false, gpa);
            errdefer basis.deinit(gpa);

            basis.evaluate(sys, grid[0]);

            const matrix_size = try std.math.mul(usize, nbf, nbf);

            const batch_capacity = @max(1, (8 * 1024 * 1024 / @sizeOf(T)) / matrix_size);

            const batch_size = @min(n_grid, @min(128, batch_capacity));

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
        pub fn contractExchange(self: *@This(), F: *Matrix(T), P: Matrix(T), sys: MolecularSystem(T), exch_factor: T, nthreads: usize) void {
            if (exch_factor == 0) return;

            const n_grid, const nbf, const batch_size = .{ self.points.nrow(), sys.nbf, self.pots.nrow() };

            const ns, var start: usize = .{ P.nrow() / nbf, 0 };

            while (start < n_grid) : (start += batch_size) {
                const count = @min(batch_size, n_grid - start);

                const pots = self.pots.sliceRows(0, count);

                sys.pointPotentials(pots, self.points.sliceRows(start, count), nthreads);

                for (0..count) |g| {
                    const scale = -exch_factor * self.weights.at(start + g);
                    if (scale == 0) continue;

                    const phi = Vector(T).fromSlice(self.basis.phi.rowSlice(start + g));

                    const A = Matrix(T).fromSlice(nbf, nbf, pots.rowSlice(g));

                    for (0..ns) |sigma| {
                        gemv(T, &self.proj, P.sliceRows(sigma * nbf, nbf), phi, 1, 0, true);

                        for (0..ns) |tau| {
                            const offset = tau * nbf;

                            const q = Vector(T).fromSlice(self.proj.data[offset..][0..nbf]);

                            var applied = Vector(T).fromSlice(self.applied.data[offset..][0..nbf]);

                            gemv(T, &applied, A, q, 1, 0, false);
                        }

                        var F_rows = F.sliceRows(sigma * nbf, nbf);

                        geru(T, &F_rows, phi, self.applied, scale);
                    }
                }
            }
        }
    };
}
