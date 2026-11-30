//! Represents a molecular grid, managing radial and angular quadrature integration grids for density functional theory.

const std = @import("std");

const libint = @import("cimport.zig").libint;

const Allocator = std.mem.Allocator;

const Matrix = @import("tensor.zig").Matrix;
const MolecularSystem = @import("molecular_system.zig").MolecularSystem;
const Vector = @import("tensor.zig").Vector;

const getLebedevGrid = @import("lebedev_quadrature.zig").getLebedevGrid;

const A2BOHR = @import("constants.zig").A2BOHR;

/// Returns a generic type representing a molecular grid for basis function evaluation at grid points.
pub fn BasisGrid(comptime T: type) type {
    return struct {
        phi: Matrix(T),

        dphi_dx: ?Matrix(T) = null,
        dphi_dy: ?Matrix(T) = null,
        dphi_dz: ?Matrix(T) = null,

        lapl: ?Matrix(T) = null,

        /// Allocates a BasisGrid structure for basis functions and optional derivatives at grid points.
        pub fn init(n_grid: usize, nbf: usize, needs_deriv: bool, has_mgga: bool, gpa: Allocator) !@This() {
            var self: @This() = .{ .phi = try Matrix(T).init(n_grid, nbf, gpa) };
            errdefer self.deinit(gpa);

            if (needs_deriv) inline for (.{ "dphi_dx", "dphi_dy", "dphi_dz" }) |name| {
                @field(self, name) = try Matrix(T).init(n_grid, nbf, gpa);
            };

            if (has_mgga) self.lapl = try Matrix(T).init(n_grid, nbf, gpa);

            return self;
        }

        /// Frees allocated memory for basis functions and derivative values at grid points.
        pub fn deinit(self: *@This(), gpa: Allocator) void {
            self.phi.deinit(gpa);

            if (self.dphi_dx) |*d| d.deinit(gpa);
            if (self.dphi_dy) |*d| d.deinit(gpa);
            if (self.dphi_dz) |*d| d.deinit(gpa);

            if (self.lapl) |*d| d.deinit(gpa);
        }

        /// Returns the x, y, and z basis function gradient matrices on the grid.
        pub fn gradients(self: @This()) [3]Matrix(T) {
            return .{ self.dphi_dx.?, self.dphi_dy.?, self.dphi_dz.? };
        }

        /// Evaluates atomic orbital basis functions and their spatial derivatives at given grid points.
        pub fn evaluate(self: *@This(), sys: MolecularSystem(T), pts: Matrix(T)) void {
            const needs_d1, const needs_d2 = .{ self.dphi_dx != null, self.lapl != null };

            for (0..pts.shape[0]) |g| {
                const x = pts.at(g, 0);
                const y = pts.at(g, 1);
                const z = pts.at(g, 2);

                if (needs_d2) {
                    const phi_row = self.phi.rowSlice(g).ptr;

                    const dx_row = self.dphi_dx.?.rowSlice(g).ptr;
                    const dy_row = self.dphi_dy.?.rowSlice(g).ptr;
                    const dz_row = self.dphi_dz.?.rowSlice(g).ptr;

                    const lapl_row = self.lapl.?.rowSlice(g).ptr;

                    libint.libint_evaluate_basis_vgl(phi_row, dx_row, dy_row, dz_row, lapl_row, x, y, z, sys.ptr);
                }

                if (needs_d1 and !needs_d2) {
                    const phi_row = self.phi.rowSlice(g).ptr;

                    const dx_row = self.dphi_dx.?.rowSlice(g).ptr;
                    const dy_row = self.dphi_dy.?.rowSlice(g).ptr;
                    const dz_row = self.dphi_dz.?.rowSlice(g).ptr;

                    libint.libint_evaluate_basis_vg(phi_row, dx_row, dy_row, dz_row, x, y, z, sys.ptr);
                }

                if (!needs_d1 and !needs_d2) {
                    libint.libint_evaluate_basis_v(self.phi.rowSlice(g).ptr, x, y, z, sys.ptr);
                }
            }
        }
    };
}

/// Returns a generic type implementing Becke multicenter integration partition schemes for molecular grids.
pub fn Becke(comptime T: type) type {
    return struct {
        n_rad: usize,
        n_leb: usize,

        /// Generates Becke partitioned grid points and weights for multicenter molecular integration.
        pub fn get(self: @This(), sys: MolecularSystem(T), gpa: Allocator) !struct { Matrix(T), Vector(T) } {
            const lebedev_points = try getLebedevGrid(self.n_leb);

            const nat, const xyz, const Z = .{ sys.atoms.len, sys.coors, sys.atoms };

            const total_pts = nat * self.n_rad * self.n_leb;

            var pts = try Matrix(T).init(total_pts, 3, gpa);
            errdefer pts.deinit(gpa);

            var wgh = try Vector(T).init(total_pts, gpa);
            errdefer wgh.deinit(gpa);

            const W_vals = try gpa.alloc(T, nat);
            defer gpa.free(W_vals);

            const r_pt = try gpa.alloc(T, nat);
            defer gpa.free(r_pt);

            const R_AB = try gpa.alloc(T, nat * nat);
            defer gpa.free(R_AB);

            const a_AB = try gpa.alloc(T, nat * nat);
            defer gpa.free(a_AB);

            for (0..nat) |A| for (0..nat) |B| {
                R_AB[A * nat + B] = distance(T, xyz[3 * A ..][0..3].*, xyz[3 * B ..][0..3].*);

                const radius_A, const radius_B = .{ getBraggSlaterRadius(T, @intCast(Z[A])), getBraggSlaterRadius(T, @intCast(Z[B])) };

                const u = (radius_A - radius_B) / (radius_A + radius_B);

                a_AB[A * nat + B] = if (A == B) 0 else std.math.clamp(u / (u * u - 1), -0.5, 0.5);
            };

            var idx: usize = 0;

            for (0..nat) |A| for (0..self.n_rad) |ir| {
                const r, const w_r = self.getRadialNode(ir, radialScale(T, @intCast(Z[A])));

                for (lebedev_points.nodes, lebedev_points.nweights) |lebedev_node, lebedev_weight| {
                    for (0..3) |c| pts.ptr(idx, c).* = xyz[3 * A + c] + r * @as(T, @floatCast(lebedev_node[c]));

                    for (0..nat) |I| r_pt[I] = distance(T, pts.rowSlice(idx)[0..3].*, xyz[3 * I ..][0..3].*);

                    var P_sum: T = 0;

                    for (0..nat) |I| {
                        var W_I: T = 1;

                        for (0..nat) |J| if (I != J) {
                            const mu = (r_pt[I] - r_pt[J]) / R_AB[I * nat + J];

                            W_I *= beckeStep(mu + a_AB[I * nat + J] * (1 - mu * mu));
                        };

                        W_vals[I], P_sum = .{ W_I, P_sum + W_I };
                    }

                    wgh.ptr(idx).*, idx = .{ 4 * std.math.pi * w_r * lebedev_weight * W_vals[A] / P_sum, idx + 1 };
                }
            };

            return .{ pts, wgh };
        }

        /// Computes the Becke partition coordinate transform step function for atomic cell smoothing.
        fn beckeStep(mu: T) T {
            var p = 1.5 * mu - 0.5 * mu * mu * mu;

            p = 1.5 * p - 0.5 * p * p * p;
            p = 1.5 * p - 0.5 * p * p * p;

            return 0.5 * (1.0 - p);
        }

        /// Computes Chebyshev radial quadrature nodes and weights mapped to a physical atomic radius.
        fn getRadialNode(self: @This(), ir: usize, br: T) struct { T, T } {
            const nr = self.n_rad;

            const f_ir = @as(T, @floatFromInt(ir));
            const f_nr = @as(T, @floatFromInt(nr));

            const x_cheb = std.math.cos(std.math.pi / f_nr * (f_ir + 0.5));
            const w_cheb = std.math.pi / f_nr * @sqrt(1 - x_cheb * x_cheb);

            const r = br * (1 + x_cheb) / (1 - x_cheb);

            return .{ r, 2 * w_cheb * br * r * r / ((1 - x_cheb) * (1 - x_cheb)) };
        }
    };
}

/// Retrieves the Bragg-Slater radius (Slater 1964) in Bohr for atomic number Z; noble gases take their neighbour's radius.
pub fn getBraggSlaterRadius(comptime T: type, Z: usize) T {
    const r: T = switch (Z) {
        1 => 0.35,
        2 => 0.32,
        3 => 1.45,
        4 => 1.05,
        5 => 0.85,
        6 => 0.65,
        7 => 0.60,
        8 => 0.60,
        9 => 0.50,

        10 => 0.50,
        11 => 1.80,
        12 => 1.50,
        13 => 1.25,
        14 => 1.15,
        15 => 1.00,
        16 => 1.00,
        17 => 1.00,
        18 => 1.00,
        19 => 2.20,
        20 => 1.80,
        21 => 1.60,
        22 => 1.40,
        23 => 1.35,
        24 => 1.40,
        25 => 1.40,
        26 => 1.40,
        27 => 1.35,
        28 => 1.35,
        29 => 1.35,
        30 => 1.35,
        31 => 1.30,
        32 => 1.25,
        33 => 1.15,
        34 => 1.15,
        35 => 1.15,
        36 => 1.15,
        37 => 2.35,
        38 => 2.00,
        39 => 1.80,
        40 => 1.55,
        41 => 1.45,
        42 => 1.45,
        43 => 1.35,
        44 => 1.30,
        45 => 1.35,
        46 => 1.40,
        47 => 1.60,
        48 => 1.55,
        49 => 1.55,
        50 => 1.45,
        51 => 1.45,
        52 => 1.40,
        53 => 1.40,
        54 => 1.40,
        55 => 2.60,
        56 => 2.15,
        57 => 1.95,
        58 => 1.85,
        59 => 1.85,
        60 => 1.85,
        61 => 1.85,
        62 => 1.85,
        63 => 1.85,
        64 => 1.80,
        65 => 1.75,
        66 => 1.75,
        67 => 1.75,
        68 => 1.75,
        69 => 1.75,
        70 => 1.75,
        71 => 1.75,
        72 => 1.55,
        73 => 1.45,
        74 => 1.35,
        75 => 1.35,
        76 => 1.30,
        77 => 1.35,
        78 => 1.35,
        79 => 1.35,
        80 => 1.50,
        81 => 1.90,
        82 => 1.80,
        83 => 1.60,
        84 => 1.90,
        85 => 1.90,
        86 => 1.90,
        87 => 2.60,
        88 => 2.15,
        89 => 1.95,
        90 => 1.80,
        91 => 1.80,
        92 => 1.75,

        else => 1.50,
    };

    return r * A2BOHR;
}

/// Returns the Euclidean distance between two Cartesian points.
fn distance(comptime T: type, a: [3]T, b: [3]T) T {
    const d = [3]T{ a[0] - b[0], a[1] - b[1], a[2] - b[2] };

    return @sqrt(d[0] * d[0] + d[1] * d[1] + d[2] * d[2]);
}

/// Returns the Becke radial mapping midpoint: half the Bragg-Slater radius, or the full radius for hydrogen.
fn radialScale(comptime T: type, Z: usize) T {
    return (if (Z == 1) @as(T, 1) else 0.5) * getBraggSlaterRadius(T, Z);
}
