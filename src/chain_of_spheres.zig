//! Implements the Chain-of-Spheres (COSX) semi-numerical exchange approximation for Hartree–Fock and DFT.

const std = @import("std");

const Allocator = std.mem.Allocator;

const BasisGrid = @import("molecular_grid.zig").BasisGrid;
const Becke = @import("molecular_grid.zig").Becke;
const Matrix = @import("tensor.zig").Matrix;
const MolecularSystem = @import("molecular_system.zig").MolecularSystem;
const Vector = @import("tensor.zig").Vector;

const gemm = @import("linear_algebra.zig").gemm;

/// Angular and radial grid specifications for Chain-of-Spheres (COSX) numerical integration.
pub const GridOptions = struct {
    angular: usize = 50,
    radial: usize = 25,
};

/// Options for the Chain-of-Spheres (COSX) semi-numerical exchange approximation.
pub const Options = struct {
    grid: GridOptions = .{},
};

/// Numerical integration grid and potential kernel for evaluating the COSX exchange matrix.
pub fn ChainOfSpheres(comptime T: type) type {
    return struct {
        kernel: Matrix(T),

        phi: Matrix(T),
        wgh: Vector(T),

        /// Initializes the COSX integration grid, evaluates atomic basis functions, and constructs the Coulomb kernel.
        pub fn init(sys: MolecularSystem(T), opt: Options, gpa: Allocator) !@This() {
            var grid = try (Becke(T){ .n_rad = opt.grid.radial, .n_leb = opt.grid.angular }).buildGrid(sys, gpa);
            defer grid[0].deinit(gpa);

            errdefer grid[1].deinit(gpa);

            const n_grid = grid[0].shape[0];

            var basis_grid = try BasisGrid(T).init(n_grid, sys.nbf, false, false, gpa);
            defer basis_grid.deinit(gpa);

            basis_grid.evaluate(sys, grid[0]);

            var phi = try basis_grid.phi.clone(gpa);
            errdefer phi.deinit(gpa);

            var kernel = try Matrix(T).init(n_grid, n_grid, gpa);
            errdefer kernel.deinit(gpa);

            @setFloatMode(.optimized);

            for (0..n_grid) |a| {
                const xa = grid[0].at(a, 0);
                const ya = grid[0].at(a, 1);
                const za = grid[0].at(a, 2);

                const wa = grid[1].at(a);

                const r_self = 2.0 * std.math.pi * std.math.pow(T, 0.75 * wa / std.math.pi, 2.0 / 3.0);

                for (0..a) |b| {
                    const xb = grid[0].at(b, 0);
                    const yb = grid[0].at(b, 1);
                    const zb = grid[0].at(b, 2);

                    const dx = xa - xb;
                    const dy = ya - yb;
                    const dz = za - zb;

                    const r = @sqrt(dx * dx + dy * dy + dz * dz);

                    kernel.ptr(a, b).*, kernel.ptr(b, a).* = .{ grid[1].at(b) / r, wa / r };
                }

                kernel.ptr(a, a).* = r_self;
            }

            return .{ .kernel = kernel, .phi = phi, .wgh = grid[1] };
        }

        /// Deallocates grid weights, basis grid values, and the Coulomb kernel matrix.
        pub fn deinit(self: *@This(), gpa: Allocator) void {
            self.kernel.deinit(gpa);

            self.phi.deinit(gpa);
            self.wgh.deinit(gpa);
        }

        /// Evaluates the semi-numerical exchange matrix from occupied MO coefficients, resolving GHF spin blocks, and adds it to F.
        pub fn contractExchange(self: *@This(), F: *Matrix(T), C: Matrix(T), nocc: usize, exch_factor: T, gpa: Allocator) !void {
            const n_grid, const nbf = .{ self.phi.shape[0], self.phi.shape[1] };

            const ns = C.shape[0] / nbf;

            var K_tot = try Matrix(T).initZero(ns * nbf, ns * nbf, gpa);
            defer K_tot.deinit(gpa);

            var Psi = try Matrix(T).init(n_grid, ns * nocc, gpa);
            defer Psi.deinit(gpa);

            var C_occ = try Matrix(T).init(nbf, ns * nocc, gpa);
            defer C_occ.deinit(gpa);

            for (0..ns) |sigma| for (0..nbf) |mu| for (0..nocc) |i| {
                C_occ.ptr(mu, sigma * nocc + i).* = C.at(sigma * nbf + mu, i);
            };

            gemm(T, &Psi, self.phi, C_occ, 1, 0, false, false);

            var rho = try Matrix(T).init(n_grid, nbf, gpa);
            defer rho.deinit(gpa);

            var A = try Matrix(T).init(n_grid, nbf, gpa);
            defer A.deinit(gpa);

            var Q = try Matrix(T).init(ns * nbf, n_grid, gpa);
            defer Q.deinit(gpa);

            var K_i = try Matrix(T).init(nbf, nbf, gpa);
            defer K_i.deinit(gpa);

            for (0..nocc) |i| {
                for (0..ns) |sigma| for (0..n_grid) |g| for (0..nbf) |nu| {
                    Q.ptr(sigma * nbf + nu, g).* = self.wgh.at(g) * self.phi.at(g, nu) * Psi.at(g, sigma * nocc + i);
                };

                for (0..ns) |tau| {
                    for (0..n_grid) |g| for (0..nbf) |nu| {
                        rho.ptr(g, nu).* = self.phi.at(g, nu) * Psi.at(g, tau * nocc + i);
                    };

                    gemm(T, &A, self.kernel, rho, 1, 0, false, false);

                    for (0..ns) |sigma| {
                        gemm(T, &K_i, Q.sliceRows(sigma * nbf, nbf), A, 1, 0, false, false);

                        for (0..nbf) |mu| for (0..nbf) |nu| {
                            K_tot.ptr(sigma * nbf + mu, tau * nbf + nu).* += K_i.at(mu, nu);
                        };
                    }
                }
            }

            const scale: T = if (ns == 2) -exch_factor else -2.0 * exch_factor;

            for (0..ns * nbf) |p| for (0..ns * nbf) |q| {
                F.ptr(p, q).* += scale * 0.5 * (K_tot.at(p, q) + K_tot.at(q, p));
            };
        }
    };
}
