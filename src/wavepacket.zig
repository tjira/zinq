//! Wavefunction and Hamiltonian representations for grid-based quantum wavepacket dynamics.

const std = @import("std");

const Allocator = std.mem.Allocator;
const Complex = std.math.Complex;

const Grid = @import("spatial_grid.zig").Grid;
const Matrix = @import("tensor.zig").Matrix;
const Potential = @import("potential.zig").Potential;
const Vector = @import("tensor.zig").Vector;

const alignColumnSign = @import("linear_algebra.zig").alignColumnSign;
const fft = @import("fourier_transform.zig").fft;
const fftScratch = @import("fourier_transform.zig").fftScratch;
const fftn = @import("fourier_transform.zig").fftn;
const syevd = @import("linear_algebra.zig").syevd;
const syevdBatch = @import("linear_algebra.zig").syevdBatch;

const J0_ZERO = @import("constants.zig").J0_ZERO;

/// Representation of kinetic energy and potential energy operators on the grid.
pub fn Hamiltonian(comptime T: type) type {
    return struct {
        V: ?Matrix(T),
        W: ?Matrix(T),
        U: ?Matrix(T),
        K: ?Vector(T),

        V_axial: ?Vector(T),

        mass: []const T,
        cylindric: bool,
        j_quantn: usize,
        rotational: bool,

        w_buf: ?Vector(T),
        u_buf: ?Matrix(T),
        v_buf: ?Matrix(T),

        r_buf: ?[]T,

        /// Allocates and computes kinetic and potential operator matrix elements.
        pub fn init(grid: Grid(T), pot: Potential(T), m: []const T, j_quantn: u32, rotational: bool, optimize_memory: bool, gpa: Allocator) !@This() {
            const mass = try gpa.alloc(T, m.len);
            errdefer gpa.free(mass);

            @memcpy(mass, m);

            var V_axial = if (grid.cylindrical) try axialPotential(T, grid, mass[grid.ncol() - 1], gpa) else null;
            errdefer if (V_axial) |*V| V.deinit(gpa);

            if (optimize_memory) {
                const nstate = pot.nstate();

                var w_buf = try Vector(T).init(nstate, gpa);
                errdefer w_buf.deinit(gpa);

                var u_buf = try Matrix(T).init(nstate, nstate, gpa);
                errdefer u_buf.deinit(gpa);

                var v_buf = try Matrix(T).init(nstate, nstate, gpa);
                errdefer v_buf.deinit(gpa);

                const r_buf = try gpa.alloc(T, grid.ncol());
                errdefer gpa.free(r_buf);

                return .{
                    .V = null,
                    .W = null,
                    .U = null,
                    .K = null,
                    .V_axial = V_axial,
                    .mass = mass,
                    .cylindric = grid.cylindrical,
                    .j_quantn = j_quantn,
                    .rotational = rotational,
                    .w_buf = w_buf,
                    .u_buf = u_buf,
                    .v_buf = v_buf,
                    .r_buf = r_buf,
                };
            }

            var V = try Matrix(T).init(grid.nrow(), pot.nstate() * pot.nstate(), gpa);
            errdefer V.deinit(gpa);

            var U = try Matrix(T).init(grid.nrow(), pot.nstate() * pot.nstate(), gpa);
            errdefer U.deinit(gpa);

            var W = try Matrix(T).init(grid.nrow(), pot.nstate(), gpa);
            errdefer W.deinit(gpa);

            var K = try Vector(T).initZero(grid.nrow(), gpa);
            errdefer K.deinit(gpa);

            for (0..grid.nrow()) |i| K.ptr(i).* = kineticAt(grid, mass, i);

            var ham: @This() = .{
                .V = V,
                .W = W,
                .U = U,
                .K = K,
                .V_axial = V_axial,
                .mass = mass,
                .cylindric = grid.cylindrical,
                .j_quantn = j_quantn,
                .rotational = rotational,
                .w_buf = null,
                .u_buf = null,
                .v_buf = null,
                .r_buf = null,
            };

            try ham.update(grid, pot, 0, gpa);

            return ham;
        }

        /// Deallocates Hamiltonian operator matrices.
        pub fn deinit(self: *@This(), gpa: Allocator) void {
            gpa.free(self.mass);

            if (self.w_buf) |*w| w.deinit(gpa);
            if (self.u_buf) |*u| u.deinit(gpa);
            if (self.v_buf) |*v| v.deinit(gpa);
            if (self.r_buf) |buf| gpa.free(buf);

            if (self.V) |*V| V.deinit(gpa);
            if (self.W) |*W| W.deinit(gpa);
            if (self.U) |*U| U.deinit(gpa);
            if (self.K) |*K| K.deinit(gpa);

            if (self.V_axial) |*V| V.deinit(gpa);
        }

        /// Returns the effective potential of the cylindrical radius at grid point i, which is a part of the kinetic energy.
        pub fn axialPotentialAt(self: @This(), i: usize) T {
            return if (self.V_axial) |V| V.at(i % V.length()) else 0;
        }

        /// Returns the free-particle kinetic energy sum_j k_j^2 / 2 m_j at momentum grid point i, cached or evaluated on the fly.
        pub fn kineticEnergyAt(self: @This(), grid: Grid(T), i: usize) T {
            if (self.K) |K| return K.at(i);

            return kineticAt(grid, self.mass, i);
        }

        /// Computes or retrieves eigenvalues and eigenvectors at grid index i.
        pub fn getTriple(self: @This(), grid: Grid(T), pot: Potential(T), t: T, i: usize) !struct { []const T, []const T, []const T } {
            if (self.U) |U| {
                return .{ self.W.?.rowSlice(i), U.rowSlice(i), self.V.?.rowSlice(i) };
            }

            _ = try self.getV(grid, pot, t, i);

            var w, var u, const v = .{ self.w_buf.?, self.u_buf.?, self.v_buf.? };

            try syevd(T, &w, &u, v);

            return .{ w.data, u.data, v.data };
        }

        /// Computes or retrieves potential energy matrix elements at grid coordinate index i.
        pub fn getV(self: @This(), grid: Grid(T), pot: Potential(T), t: T, i: usize) ![]const T {
            if (self.V) |V| return V.rowSlice(i);

            const buffer, const r_coords = .{ self.v_buf.?.data, self.r_buf.? };

            self.gridCoordinates(r_coords, grid, i);

            try pot.evaluate(T, buffer, r_coords, t);

            self.addEffectivePotential(buffer, grid, pot.nstate(), i);

            return buffer;
        }

        /// Updates potential energy values and diagonalizes to get adiabatic states.
        pub fn update(self: *@This(), grid: Grid(T), pot: Potential(T), t: T, gpa: Allocator) !void {
            if (self.V == null) return;

            var U_prev = if (pot.isTd() and t > 0) try self.U.?.clone(gpa) else null;
            defer if (U_prev) |*u| u.deinit(gpa);

            if (grid.r != null and !self.cylindric) try pot.evaluateBatch(T, &self.V.?, grid.r.?, t);

            if (grid.r == null or self.cylindric) {
                const r_coords = try gpa.alloc(T, grid.ncol());
                defer gpa.free(r_coords);

                for (0..grid.nrow()) |i| {
                    self.gridCoordinates(r_coords, grid, i);

                    try pot.evaluate(T, self.V.?.rowSlice(i), r_coords, t);
                }
            }

            for (0..grid.nrow()) |i| self.addEffectivePotential(self.V.?.rowSlice(i), grid, pot.nstate(), i);

            try syevdBatch(T, &self.W.?, &self.U.?, self.V.?);

            const nstate = pot.nstate();

            if (grid.ncol() == 1) for (1..grid.nrow()) |i| {
                var U_i = self.U.?.rowMatrix(i, nstate, nstate);

                for (0..nstate) |j| _ = alignColumnSign(T, &U_i, self.U.?.rowMatrix(i - 1, nstate, nstate), j);
            };

            if (U_prev) |prev| for (0..pot.nstate()) |j| {
                var total_overlap: T = 0;

                for (0..grid.nrow()) |i| for (0..pot.nstate()) |k| {
                    total_overlap += self.U.?.at(i, k * pot.nstate() + j) * prev.at(i, k * pot.nstate() + j);
                };

                if (total_overlap < 0) for (0..grid.nrow()) |i| for (0..pot.nstate()) |k| {
                    self.U.?.ptr(i, k * pot.nstate() + j).* = -self.U.?.at(i, k * pot.nstate() + j);
                };
            };
        }

        /// Adds the cylindrical effective potential and the centrifugal J(J+1)/(2 m r^2) terms and scales the Coriolis couplings at grid point i.
        fn addEffectivePotential(self: @This(), V: []T, grid: Grid(T), nstate: usize, i: usize) void {
            var shift = self.axialPotentialAt(i);

            if (self.rotational) scaleRotationalCoupling(T, V, nstate, @intCast(self.j_quantn));

            if (self.j_quantn > 0) {
                const j, const r, const m = .{ @as(T, @floatFromInt(self.j_quantn)), grid.getR(i, 0), self.mass[0] };

                if (r != 0) shift += j * (j + 1) / (2 * m * r * r);
            }

            for (0..nstate) |s| V[s * nstate + s] += shift;
        }

        /// Evaluates the free-particle kinetic energy sum_j k_j^2 / 2 m_j at momentum grid point i.
        fn kineticAt(grid: Grid(T), mass: []const T, i: usize) T {
            var sum: T = 0;

            for (0..grid.ncol()) |j| {
                const kij = grid.getK(i, j);

                sum += 0.5 * kij * kij / mass[j];
            }

            return sum;
        }

        /// Writes the coordinates of grid point i, folding the cylindrical radius onto its non-negative absolute value.
        fn gridCoordinates(self: @This(), out: []T, grid: Grid(T), i: usize) void {
            for (0..grid.ncol()) |j| {
                const val = grid.getR(i, j);

                out[j] = if (self.cylindric and j == grid.ncol() - 1) @abs(val) else val;
            }
        }
    };
}

/// Initial parameters of the wavepacket including position, momentum, and Gaussian width.
pub const InitialConditions = struct {
    adiabatic: bool = false,
    gamma: []const f64,
    momentum: []const f64,
    position: []const f64,
    state: u32 = 0,
};

/// Scales the off-diagonal Coriolis couplings of a row-major nstate x nstate potential by sqrt(J(J+1)), removing them for J = 0.
pub fn scaleRotationalCoupling(comptime T: type, V: []T, nstate: usize, j_quantn: u32) void {
    const j: T = @floatFromInt(j_quantn);

    const factor = @sqrt(j * (j + 1));

    for (0..nstate) |s| for (0..nstate) |t| {
        if (s != t) V[s * nstate + t] *= factor;
    };
}

/// Representation of a multi-state wavepacket and its grid-based quantum state vectors.
pub fn Wavefunction(comptime T: type) type {
    return struct {
        W: Matrix(Complex(T)),
        scratch: []Complex(T),

        shape: []usize,

        /// Allocates wavefunction components and preallocates multidimensional Fourier transform buffers.
        pub fn init(ndim: usize, nstate: usize, npoint: usize, gpa: Allocator) !@This() {
            var W = try Matrix(Complex(T)).init(nstate, try std.math.powi(usize, npoint, ndim), gpa);
            errdefer W.deinit(gpa);

            const shape = try gpa.alloc(usize, ndim);
            errdefer gpa.free(shape);

            @memset(shape, npoint);

            const scratch = try fftScratch(T, npoint, gpa);
            errdefer gpa.free(scratch);

            return .{ .W = W, .scratch = scratch, .shape = shape };
        }

        /// Deallocates wavefunction array and Fourier transform buffers.
        pub fn deinit(self: *@This(), gpa: Allocator) void {
            self.W.deinit(gpa);

            gpa.free(self.scratch);
            gpa.free(self.shape);
        }

        /// Clones the wavefunction and its transform parameters into a new structure.
        pub fn clone(self: @This(), gpa: Allocator) !@This() {
            const shape = try gpa.alloc(usize, self.shape.len);
            errdefer gpa.free(shape);

            @memcpy(shape, self.shape);

            const scratch = try gpa.dupe(Complex(T), self.scratch);
            errdefer gpa.free(scratch);

            const W = try self.W.clone(gpa);

            return .{ .W = W, .scratch = scratch, .shape = shape };
        }

        /// Computes kinetic energy expectation value in momentum space.
        pub fn ekin(self: @This(), ham: Hamiltonian(T), grid: Grid(T), langer: T) T {
            var value: T = 0;

            for (0..self.W.nrow()) |i| for (0..self.W.rowSlice(i).len) |j| {
                value += self.W.rowSlice(i)[j].squaredMagnitude() * ham.kineticEnergyAt(grid, j);
            };

            return value * grid.dk - langer;
        }

        /// Computes potential energy expectation value in coordinate space.
        pub fn epot(self: @This(), ham: Hamiltonian(T), grid: Grid(T), pot: Potential(T), t: T, langer: T) !T {
            var value: T = 0;

            for (0..self.W.ncol()) |j| {
                const V_j = try ham.getV(grid, pot, t, j);

                for (0..self.W.nrow()) |i| {
                    for (0..self.W.nrow()) |k| {
                        const psi_i = self.W.at(i, j);
                        const psi_k = self.W.at(k, j);

                        value += (psi_i.re * psi_k.re + psi_i.im * psi_k.im) * V_j[i * self.W.nrow() + k];
                    }
                }
            }

            return value * grid.dr + langer;
        }

        /// Transforms the wavefunction between position and momentum space.
        pub fn fft(self: *@This(), comptime sign: i32) void {
            for (0..self.W.nrow()) |i| {
                fftn(T, self.W.rowSlice(i), self.W.rowSlice(i), self.shape, sign, self.scratch);
            }
        }

        /// Computes momentum expectation value of the wavepacket.
        pub fn mom(self: @This(), grid: Grid(T), gpa: Allocator) !Vector(T) {
            var value, const radial_idx = .{ try Vector(T).initZero(grid.ncol(), gpa), grid.ncol() - 1 };

            for (0..self.W.nrow()) |i| for (0..self.W.rowSlice(i).len) |j| for (0..grid.ncol()) |k| {
                const val = if (grid.cylindrical and k == radial_idx) @abs(grid.getK(j, k)) else grid.getK(j, k);

                value.ptr(k).* += self.W.rowSlice(i)[j].squaredMagnitude() * val;
            };

            value.muls(grid.dk);

            return value;
        }

        /// Computes spatial norm of the wavefunction.
        pub fn norm(self: @This(), grid: Grid(T)) T {
            var value: T = 0;

            for (0..self.W.nrow()) |i| for (0..self.W.rowSlice(i).len) |j| {
                value += self.W.rowSlice(i)[j].squaredMagnitude();
            };

            return value * grid.dr;
        }

        /// Normalizes the wavefunction to unit norm, failing if its norm on the grid is zero or not finite.
        pub fn normalize(self: *@This(), grid: Grid(T)) !void {
            const nrm = self.norm(grid);

            if (!std.math.isFinite(nrm) or !(nrm > 0)) return error.InvalidWavefunctionNorm;

            self.W.divs(Complex(T).init(std.math.sqrt(nrm), 0));
        }

        /// Computes quantum mechanical overlap integral between two wavefunctions.
        pub fn overlap(self: @This(), other: @This(), grid: Grid(T)) Complex(T) {
            var value = Complex(T).init(0, 0);

            for (0..self.W.nrow()) |i| for (0..self.W.rowSlice(i).len) |j| {
                value = value.add(self.W.rowSlice(i)[j].conjugate().mul(other.W.rowSlice(i)[j]));
            };

            return value.mul(Complex(T).init(grid.dr, 0));
        }

        /// Computes diabatic populations of electronic states.
        pub fn pop(self: @This(), grid: Grid(T), gpa: Allocator) !Vector(T) {
            var value = try Vector(T).initZero(self.W.nrow(), gpa);

            for (0..self.W.nrow()) |i| {
                var sum: T = 0;

                for (0..self.W.rowSlice(i).len) |j| {
                    sum += self.W.rowSlice(i)[j].squaredMagnitude();
                }

                value.ptr(i).* = sum;
            }

            value.muls(grid.dr);

            return value;
        }

        /// Computes adiabatic populations of electronic states.
        pub fn popAdiabatic(self: @This(), ham: Hamiltonian(T), grid: Grid(T), pot: Potential(T), t: T, gpa: Allocator) !Vector(T) {
            var value = try Vector(T).initZero(self.W.nrow(), gpa);
            errdefer value.deinit(gpa);

            for (0..self.W.ncol()) |j| {
                _, const u, _ = try ham.getTriple(grid, pot, t, j);

                self.accumulateAdiabaticDensity(u, j, 1, value.data);
            }

            value.muls(grid.dr);

            return value;
        }

        /// Adds weight * |sum_k U_ki psi_k(r_j)|^2, the adiabatic state densities at grid point j, to the accumulator out.
        pub fn accumulateAdiabaticDensity(self: @This(), u: []const T, j: usize, weight: T, out: []T) void {
            const nstate = self.W.nrow();

            for (0..nstate) |i| {
                var adia_re: T, var adia_im: T = .{ 0, 0 };

                for (0..nstate) |k| {
                    adia_re += self.W.at(k, j).re * u[k * nstate + i];
                    adia_im += self.W.at(k, j).im * u[k * nstate + i];
                }

                out[i] += weight * (adia_re * adia_re + adia_im * adia_im);
            }
        }

        /// Computes position expectation value of the wavepacket.
        pub fn pos(self: @This(), grid: Grid(T), gpa: Allocator) !Vector(T) {
            var value, const radial_idx = .{ try Vector(T).initZero(grid.ncol(), gpa), grid.ncol() - 1 };

            for (0..self.W.nrow()) |i| for (0..self.W.rowSlice(i).len) |j| for (0..grid.ncol()) |k| {
                const val = if (grid.cylindrical and k == radial_idx) @abs(grid.getR(j, k)) else grid.getR(j, k);

                value.ptr(k).* += self.W.rowSlice(i)[j].squaredMagnitude() * val;
            };

            value.muls(grid.dr);

            return value;
        }

        /// Sets the wavefunction to a normalized Gaussian wavepacket, failing if its sampled grid norm is zero or not finite.
        pub fn setGaussian(self: *@This(), ic: InitialConditions, grid: Grid(T)) !void {
            self.W.fill(Complex(T).init(0, 0));

            for (0..grid.nrow()) |i| {
                var exponent = Complex(T).init(0, 0);

                for (0..grid.ncol()) |j| {
                    const dx = grid.getR(i, j) - ic.position[j];

                    exponent = exponent.add(Complex(T).init(-0.5 * ic.gamma[j] * dx * dx, ic.momentum[j] * dx));
                }

                var val = std.math.complex.exp(exponent);

                if (grid.cylindrical) {
                    const r = grid.getR(i, grid.ncol() - 1);

                    val = val.mul(Complex(T).init(std.math.sign(r) * std.math.sqrt(@abs(r)), 0));
                }

                self.W.ptr(ic.state, i).* = val;
            }

            self.normalize(grid) catch {
                std.log.err("INITIAL WAVEPACKET WITH GRID NORM {e} CANNOT BE NORMALIZED", .{self.norm(grid)});

                return error.InvalidInput;
            };
        }

        /// Transforms the wavepacket from diabatic to adiabatic representation.
        pub fn toAdiabatic(self: *@This(), ham: Hamiltonian(T), grid: Grid(T), pot: Potential(T), t: T, gpa: Allocator) !void {
            try self.rotateStates(ham, grid, pot, t, true, null, gpa);
        }

        /// Transforms the wavepacket from adiabatic to diabatic representation.
        pub fn toDiabatic(self: *@This(), ham: Hamiltonian(T), grid: Grid(T), pot: Potential(T), t: T, gpa: Allocator) !void {
            try self.rotateStates(ham, grid, pot, t, false, null, gpa);
        }

        /// Transforms an adiabatic wavepacket to diabatic states with eigenvector signs matched to grid point ref, a smooth local gauge.
        pub fn toDiabaticAligned(self: *@This(), ham: Hamiltonian(T), grid: Grid(T), pot: Potential(T), t: T, ref: usize, gpa: Allocator) !void {
            try self.rotateStates(ham, grid, pot, t, false, ref, gpa);
        }

        /// Applies U^T (to adiabatic) or U (to diabatic) at every grid point, flipping eigenvector signs to match grid point ref if given.
        fn rotateStates(self: *@This(), ham: Hamiltonian(T), grid: Grid(T), pot: Potential(T), t: T, comptime to_adia: bool, ref: ?usize, gpa: Allocator) !void {
            const nstate = self.W.nrow();

            const temp = try gpa.alloc(Complex(T), nstate);
            defer gpa.free(temp);

            const signs = try gpa.alloc(T, nstate);
            defer gpa.free(signs);

            const u_ref = try gpa.alloc(T, nstate * nstate);
            defer gpa.free(u_ref);

            if (ref) |r| @memcpy(u_ref, (try ham.getTriple(grid, pot, t, r))[1]);

            for (0..self.W.ncol()) |j| {
                for (0..nstate) |i| temp[i] = self.W.at(i, j);

                _, const u, _ = try ham.getTriple(grid, pot, t, j);

                columnSigns(T, signs, u, if (ref != null) u_ref else null);

                for (0..nstate) |i| {
                    var sum = Complex(T).init(0, 0);

                    for (0..nstate) |k| {
                        const u_ik = if (to_adia) signs[i] * u[k * nstate + i] else signs[k] * u[i * nstate + k];

                        sum.re += temp[k].re * u_ik;
                        sum.im += temp[k].im * u_ik;
                    }

                    self.W.ptr(i, j).* = sum;
                }
            }
        }
    };
}

/// Tabulates the potential -1/(8 m r^2) of the cylindrical radius, matched to the grid so that the lowest free state in the cylinder is exact.
fn axialPotential(comptime T: type, grid: Grid(T), mass: T, gpa: Allocator) !Vector(T) {
    const n, const axis = .{ grid.npoint, grid.ncol() - 1 };

    const wavenumber = J0_ZERO / grid.lim[axis][1];

    var V = try Vector(T).initZero(n, gpa);
    errdefer V.deinit(gpa);

    const scratch = try fftScratch(T, n, gpa);
    defer gpa.free(scratch);

    const roots, const kinetic = .{ scratch[0..n], scratch[n..] };

    for (kinetic, 0..) |*z, i| z.* = Complex(T).init(axialState(T, grid.getR(i, axis), wavenumber), 0);

    fft(T, kinetic, kinetic, roots, -1);

    for (kinetic, 0..) |*z, i| {
        const k = grid.getK(i, axis);

        z.* = z.mul(Complex(T).init(0.5 * k * k / mass, 0));
    }

    fft(T, kinetic, kinetic, roots, 1);

    // odd functions vanish on the axis and at the boundary, where the potential has no effect and stays zero
    for (V.data, kinetic, 0..) |*v, z, i| if (i != 0 and i != n / 2) {
        v.* = 0.5 * wavenumber * wavenumber / mass - z.re / axialState(T, grid.getR(i, axis), wavenumber);
    };

    return V;
}

/// Evaluates the odd extension sgn(r) sqrt(|r|) J0(k r) of a free state that is regular on the axis by the power series of J0.
fn axialState(comptime T: type, r: T, k: T) T {
    var sum: T, var term: T, var i: T = .{ 1, 1, 1 };

    while (@abs(term) > std.math.floatEps(T)) : (i += 1) {
        term *= -0.25 * k * k * r * r / (i * i);

        sum += term;
    }

    return std.math.sign(r) * @sqrt(@abs(r)) * sum;
}

/// Sets each eigenvector column sign to +1, or to the sign of its overlap with the matching reference column when one is given.
fn columnSigns(comptime T: type, signs: []T, u: []const T, u_ref: ?[]const T) void {
    const nstate = signs.len;

    for (0..nstate) |c| {
        var overlap: T = 1;

        if (u_ref) |r| {
            overlap = 0;

            for (0..nstate) |k| overlap += u[k * nstate + c] * r[k * nstate + c];
        }

        signs[c] = if (overlap < 0) -1 else 1;
    }
}
