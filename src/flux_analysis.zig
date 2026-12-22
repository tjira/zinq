//! Computes quantum dynamics scattering probabilities and cross sections using time-to-energy Fourier transform flux analysis.

const std = @import("std");

const Allocator = std.mem.Allocator;
const Complex = std.math.Complex;

const Grid = @import("spatial_grid.zig").Grid;
const Matrix = @import("tensor.zig").Matrix;
const Potential = @import("potential.zig").Potential;
const Vector = @import("tensor.zig").Vector;

const axisIndex = @import("spatial_grid.zig").axisIndex;
const fftScratch = @import("fourier_transform.zig").fftScratch;
const fftn = @import("fourier_transform.zig").fftn;
const scaleRotationalCoupling = @import("wavepacket.zig").scaleRotationalCoupling;
const syevd = @import("linear_algebra.zig").syevd;

/// Incident amplitude a_k relative to its maximum below which an energy is skipped, here about 4.3 momentum widths from the centre.
const AMPLITUDE_CUTOFF = 1e-4;

/// Holds all parameter configuration, input matrices, and grid references required for computing transition probabilities.
pub fn FluxAnalysis(comptime T: type) type {
    return struct {
        logarithmic: bool,

        mass: []const T,
        gmma: []const T,

        asymptotic_offset: T,

        v_cent_0: T,

        e_min: T,
        e_max: T,
        initk: T,

        weight: T,

        flux_bounds: []const [2]T,

        npoint: usize,

        dt: T,

        /// Initializes flux analysis parameters and allocates momentum and boundary vectors.
        pub fn init(opt: anytype, gpa: Allocator) !@This() {
            const flux_opt = opt.flux_analysis.?;

            const mass = try gpa.dupe(T, opt.mass);
            errdefer gpa.free(mass);

            const gammas = try gpa.dupe(T, opt.initial_conditions.gamma);
            errdefer gpa.free(gammas);

            const f_bounds = try gpa.dupe([2]T, flux_opt.flux_bounds);
            errdefer gpa.free(f_bounds);

            var r_perp: T = 1;

            for (1..gammas.len) |i| if (!(opt.grid.cylindrical and i == gammas.len - 1)) {
                r_perp *= std.math.sqrt(gammas[i] / std.math.pi);
            };

            const weight = if (opt.grid.cylindrical) (std.math.pi / gammas[gammas.len - 1]) / r_perp else 1 / r_perp;

            const r_0: T, const j_f: T = .{ @floatCast(opt.initial_conditions.position[0]), @floatFromInt(opt.j_quantum_number) };

            const v_cent_0: T = if (opt.j_quantum_number > 0 and r_0 != 0) j_f * (j_f + 1) / (2 * mass[0] * r_0 * r_0) else 0;

            return .{
                .e_min = @floatCast(flux_opt.e_min),
                .e_max = @floatCast(flux_opt.e_max),
                .asymptotic_offset = @floatCast(flux_opt.asymptotic_offset),
                .v_cent_0 = v_cent_0,
                .npoint = flux_opt.npoint,
                .logarithmic = flux_opt.logarithmic,
                .dt = @floatCast(opt.time_step),
                .gmma = gammas,
                .weight = weight,
                .mass = mass,
                .flux_bounds = f_bounds,
                .initk = @abs(opt.initial_conditions.momentum[0]),
            };
        }

        /// Deallocates the dynamically allocated slices in the context.
        pub fn deinit(self: *@This(), gpa: Allocator) void {
            gpa.free(self.mass);
            gpa.free(self.gmma);

            gpa.free(self.flux_bounds);
        }

        /// Computes the collision energy for the given index.
        pub fn getCollisionEnergy(opt: anytype, i: usize) T {
            if (opt.npoint <= 1) return @floatCast(opt.e_min);

            const fi = @as(T, @floatFromInt(i));

            const fn_minus_1 = @as(T, @floatFromInt(opt.npoint - 1));

            if (opt.logarithmic) {
                const log_min = std.math.log10(@as(T, @floatCast(opt.e_min)));
                const log_max = std.math.log10(@as(T, @floatCast(opt.e_max)));

                return std.math.pow(T, 10, log_min + fi * (log_max - log_min) / fn_minus_1);
            }

            const e_min: T, const e_max: T = .{ @floatCast(opt.e_min), @floatCast(opt.e_max) };

            return e_min + fi * (e_max - e_min) / fn_minus_1;
        }

        /// Computes the reactant asymptotic threshold energy (potential energy plus transverse kinetic energy of the packet).
        pub fn getThreshold(opt: anytype, pot: Potential(T), gpa: Allocator) !T {
            var V = try Matrix(T).init(pot.nstate(), pot.nstate(), gpa);
            defer V.deinit(gpa);

            try pot.evaluate(T, V.data, opt.initial_conditions.position, 0);

            if (opt.rotational_coupling) scaleRotationalCoupling(T, V.data, pot.nstate(), opt.j_quantum_number);

            var Vreact: T = 0;

            if (opt.initial_conditions.adiabatic) {
                var U = try Matrix(T).init(pot.nstate(), pot.nstate(), gpa);
                defer U.deinit(gpa);

                var W = try Vector(T).init(pot.nstate(), gpa);
                defer W.deinit(gpa);

                try syevd(T, &W, &U, V);

                Vreact = W.at(opt.initial_conditions.state);
            }

            if (!opt.initial_conditions.adiabatic) {
                Vreact = V.at(opt.initial_conditions.state, opt.initial_conditions.state);
            }

            var e_perp: T = 0;

            for (1..opt.mass.len) |i| {
                const f_kin = if (opt.grid.cylindrical and i == opt.mass.len - 1) @as(T, 0.5) else @as(T, 0.25);

                e_perp += f_kin * opt.initial_conditions.gamma[i] / opt.mass[i];
            }

            return Vreact + e_perp;
        }

        /// Integrates the energy-resolved flux at the dividing surface per state, rotating to adiabatic states with U when given.
        pub fn run(self: @This(), grid: Grid(T), flux_acc: Matrix(Complex(T)), nstate: usize, rotation: ?Matrix(T), gpa: Allocator) !Matrix(T) {
            var sigma = try Matrix(T).initZero(self.npoint, nstate, gpa);
            errdefer sigma.deinit(gpa);

            const bounds = try gpa.alloc([2]usize, grid.ncol());
            defer gpa.free(bounds);

            const dx = try gpa.alloc(T, grid.ncol());
            defer gpa.free(dx);

            try self.computeGridBounds(grid, bounds, dx);

            var ws = try FluxWorkspace(T).init(grid, nstate, gpa);
            defer ws.deinit(gpa);

            for (0..self.npoint) |ei| {
                const E_local = self.getCollisionEnergy(ei) - self.asymptotic_offset - self.v_cent_0;

                if (E_local <= 0) continue;

                const k_inc = std.math.sqrt(2 * self.mass[0] * E_local);

                const exp_arg = -std.math.pow(T, k_inc - self.initk, @as(T, 2)) / (self.gmma[0]);
                const ak = std.math.sqrt(4 * std.math.pi / self.gmma[0]) * std.math.exp(exp_arg);

                if (exp_arg < @log(@as(T, AMPLITUDE_CUTOFF))) continue;

                ws.loadEnergy(flux_acc, ei, self.npoint, rotation);

                for (0..grid.ncol()) |d| {
                    ws.differentiate(grid, d, rotation);

                    const factor = grid.dr * k_inc * self.dt * self.dt * self.weight / (self.mass[0] * self.mass[d] * dx[d] * ak);

                    for (0..nstate) |f| {
                        sigma.ptr(ei, f).* += factor * surfaceFlux(grid, ws.phi.rowSlice(f), ws.dphi.rowSlice(f), bounds, d);
                    }
                }
            }

            return sigma;
        }

        /// Converts the flux dividing-surface coordinates into grid plane indices and spacings per dimension, rejecting out-of-grid bounds.
        fn computeGridBounds(self: @This(), grid: Grid(T), bounds: [][2]usize, dx: []T) !void {
            for (0..grid.ncol()) |d| {
                dx[d] = grid.getR(std.math.pow(usize, grid.npoint, grid.ncol() - 1 - d), d) - grid.getR(0, d);

                const n_min_f = (self.flux_bounds[d][0] - grid.getR(0, d)) / dx[d];
                const n_max_f = (self.flux_bounds[d][1] - grid.getR(0, d)) / dx[d];

                if (n_min_f < -0.5 or n_max_f >= @as(T, @floatFromInt(grid.npoint)) - 0.5) {
                    std.log.err("FLUX BOUNDS MUST LIE WITHIN THE GRID BOUNDS", .{});

                    return error.InvalidInput;
                }

                bounds[d] = .{ @intFromFloat(@round(n_min_f)), @intFromFloat(@round(n_max_f)) };

                if (bounds[d][0] >= bounds[d][1]) {
                    std.log.err("FLUX BOUNDS MUST SPAN AT LEAST ONE GRID SPACING", .{});

                    return error.InvalidInput;
                }
            }
        }

        /// Sums Im(psi* dpsi) over the outgoing minus incoming dividing planes along d, restricted to the flux box in the other dimensions.
        fn surfaceFlux(grid: Grid(T), psi: []const Complex(T), dpsi: []const Complex(T), bounds: []const [2]usize, d: usize) T {
            var sum: T = 0;

            for (0..grid.nrow()) |i| {
                var in_bounds = true;

                for (0..grid.ncol()) |k| if (k != d) {
                    const n_k = axisIndex(i, k, grid.ncol(), grid.npoint);

                    if (n_k < bounds[k][0] or n_k > bounds[k][1]) {
                        in_bounds = false;

                        break;
                    }
                };

                if (!in_bounds) continue;

                const n_d = axisIndex(i, d, grid.ncol(), grid.npoint);

                const val = psi[i].conjugate().mul(dpsi[i]).im;

                if (n_d == bounds[d][1]) sum += val;
                if (n_d == bounds[d][0]) sum -= val;
            }

            return sum;
        }
    };
}

/// Energy-resolved state amplitudes, their momentum-space transforms, and spatial derivatives used by the flux integral.
fn FluxWorkspace(comptime T: type) type {
    return struct {
        phi: Matrix(Complex(T)),

        dphi: Matrix(Complex(T)),

        phi_k: Matrix(Complex(T)),

        states: []Complex(T),

        shape: []usize,

        scratch: []Complex(T),

        /// Allocates state-by-point amplitude buffers and multidimensional FFT scratch memory for a grid.
        fn init(grid: Grid(T), nstate: usize, gpa: Allocator) !@This() {
            var self: @This() = undefined;

            self.phi = try Matrix(Complex(T)).init(nstate, grid.nrow(), gpa);
            errdefer self.phi.deinit(gpa);

            self.phi_k = try Matrix(Complex(T)).init(nstate, grid.nrow(), gpa);
            errdefer self.phi_k.deinit(gpa);

            self.dphi = try Matrix(Complex(T)).init(nstate, grid.nrow(), gpa);
            errdefer self.dphi.deinit(gpa);

            self.shape = try gpa.alloc(usize, grid.ncol());
            errdefer gpa.free(self.shape);

            @memset(self.shape, grid.npoint);

            self.scratch = try fftScratch(T, grid.npoint, gpa);
            errdefer gpa.free(self.scratch);

            self.states = try gpa.alloc(Complex(T), nstate);

            return self;
        }

        /// Frees the amplitude buffers and FFT scratch memory.
        fn deinit(self: *@This(), gpa: Allocator) void {
            self.phi.deinit(gpa);
            gpa.free(self.shape);

            self.dphi.deinit(gpa);
            gpa.free(self.states);

            self.phi_k.deinit(gpa);
            gpa.free(self.scratch);
        }

        /// Loads the diabatic amplitudes at energy index ei, Fourier transforms them, and rotates the position-space copy if adiabatic.
        fn loadEnergy(self: *@This(), flux_acc: Matrix(Complex(T)), ei: usize, npoint: usize, rotation: ?Matrix(T)) void {
            for (0..self.phi.nrow()) |f| {
                @memcpy(self.phi.rowSlice(f), flux_acc.rowSlice(f * npoint + ei));

                @memcpy(self.phi_k.rowSlice(f), self.phi.rowSlice(f));

                fftn(T, self.phi_k.rowSlice(f), self.phi_k.rowSlice(f), self.shape, -1, self.scratch);
            }

            if (rotation) |U| self.toAdiabatic(&self.phi, U);
        }

        /// Differentiates the smooth diabatic amplitudes spectrally along axis d, zeroing the Nyquist mode, and rotates if adiabatic.
        fn differentiate(self: *@This(), grid: Grid(T), d: usize, rotation: ?Matrix(T)) void {
            const nyq = grid.npoint / 2;

            for (0..self.dphi.nrow()) |f| {
                for (0..grid.nrow()) |m| {
                    const kd = if (axisIndex(m, d, grid.ncol(), grid.npoint) == nyq) 0 else grid.getK(m, d);

                    self.dphi.ptr(f, m).* = self.phi_k.at(f, m).mul(Complex(T).init(0, kd));
                }

                fftn(T, self.dphi.rowSlice(f), self.dphi.rowSlice(f), self.shape, 1, self.scratch);
            }

            if (rotation) |U| self.toAdiabatic(&self.dphi, U);
        }

        /// Applies the local eigenvector transpose psi_i = sum_k U_ki phi_k at every grid point, where row j of U holds point j.
        fn toAdiabatic(self: *@This(), W: *Matrix(Complex(T)), U: Matrix(T)) void {
            const nstate = W.nrow();

            for (0..W.ncol()) |j| {
                for (0..nstate) |k| self.states[k] = W.at(k, j);

                for (0..nstate) |i| {
                    var sum = Complex(T).init(0, 0);

                    for (0..nstate) |k| sum = sum.add(self.states[k].mul(Complex(T).init(U.at(j, k * nstate + i), 0)));

                    W.ptr(i, j).* = sum;
                }
            }
        }
    };
}
