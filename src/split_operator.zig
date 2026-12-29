//! Propagates multi-state quantum wavepackets using split-operator Fourier methods with absorbing boundaries.

const std = @import("std");

const Allocator = std.mem.Allocator;
const Complex = std.math.Complex;

const Grid = @import("spatial_grid.zig").Grid;
const Hamiltonian = @import("wavepacket.zig").Hamiltonian;
const Matrix = @import("tensor.zig").Matrix;
const Potential = @import("potential.zig").Potential;
const Vector = @import("tensor.zig").Vector;

/// Wavepacket propagator using the split-operator Fourier method with absorbing boundary potentials.
pub fn SplitOperator(comptime T: type) type {
    return struct {
        R: ?Matrix(Complex(T)),
        K: ?Vector(Complex(T)),
        cap_weight: ?Vector(T),

        r_buf: ?[]Complex(T),
        phases: []Complex(T),

        dt: Complex(T),

        /// Initializes the kinetic and potential propagation operators and absorbing boundary weights.
        pub fn init(grid: Grid(T), ham: Hamiltonian(T), pot: Potential(T), capopt: anytype, dt: Complex(T), optimize_memory: bool, gpa: Allocator) !@This() {
            const nstate = pot.nstate();

            const phases = try gpa.alloc(Complex(T), nstate);
            errdefer gpa.free(phases);

            if (optimize_memory) {
                const r_buf = try gpa.alloc(Complex(T), nstate * nstate);

                return .{ .R = null, .K = null, .cap_weight = null, .r_buf = r_buf, .phases = phases, .dt = dt };
            }

            var R = try Matrix(Complex(T)).init(grid.nrow(), nstate * nstate, gpa);
            errdefer R.deinit(gpa);

            var K = try Vector(Complex(T)).initZero(grid.nrow(), gpa);
            errdefer K.deinit(gpa);

            var cap_weight = try Vector(T).initZero(grid.nrow(), gpa);
            errdefer cap_weight.deinit(gpa);

            for (0..grid.nrow()) |i| {
                K.data[i] = std.math.complex.exp(Complex(T).init(0, -ham.kineticEnergyAt(grid, i)).mul(dt));
            }

            var prop: @This() = .{ .R = R, .K = K, .cap_weight = cap_weight, .r_buf = null, .phases = phases, .dt = dt };

            try prop.update(grid, ham, pot, 0, capopt);

            return prop;
        }

        /// Deallocates split-operator propagation matrices.
        pub fn deinit(self: *@This(), gpa: Allocator) void {
            if (self.r_buf) |buf| gpa.free(buf);

            gpa.free(self.phases);

            if (self.R) |*R| R.deinit(gpa);
            if (self.K) |*K| K.deinit(gpa);

            if (self.cap_weight) |*cw| cw.deinit(gpa);
        }

        /// Retrieves the fraction of population absorbed per half step by the boundary potential at a grid point.
        pub fn absorbedFractionAt(self: @This(), grid: Grid(T), capopt: anytype, i: usize) T {
            if (self.cap_weight) |cw| return cw.data[i];

            const decay = self.capDecay(grid, capopt, i);

            return 1 - decay * decay;
        }

        /// Retrieves the kinetic propagator phase factor representing momentum-dependent grid transitions.
        pub fn kineticPropagatorAt(self: @This(), grid: Grid(T), ham: Hamiltonian(T), i: usize) Complex(T) {
            if (self.K) |K| return K.at(i);

            return std.math.complex.exp(Complex(T).init(0, -ham.kineticEnergyAt(grid, i)).mul(self.dt));
        }

        /// Retrieves the diabatic half-step propagator row U exp(-i W dt/2) U^T, damped by the absorbing boundary, at a grid point.
        pub fn potentialPropagatorRow(self: @This(), grid: Grid(T), ham: Hamiltonian(T), pot: Potential(T), t: T, capopt: anytype, i: usize) ![]Complex(T) {
            if (self.R) |R| return R.rowSlice(i);

            try self.buildR(self.r_buf.?, grid, ham, pot, t, self.capDecay(grid, capopt, i), i);

            return self.r_buf.?;
        }

        /// Propagates the wavepacket by one time step using potential and kinetic operator splits.
        pub fn step(self: @This(), sim: anytype, capopt: anytype, adia: bool, track_pop: bool, t: T, gpa: Allocator) !void {
            if (track_pop) try self.accumulateAbsorbed(sim, capopt, adia, t, gpa);

            try self.applyR(sim, capopt, t, gpa);

            try self.applyK(sim);

            if (track_pop) try self.accumulateAbsorbed(sim, capopt, adia, t, gpa);

            try self.applyR(sim, capopt, t, gpa);
        }

        /// Updates the stored potential propagator matrix and absorbing boundary weights at time t.
        pub fn update(self: *@This(), grid: Grid(T), ham: Hamiltonian(T), pot: Potential(T), t: T, capopt: anytype) !void {
            const R = self.R orelse return;

            for (0..R.nrow()) |i| {
                const decay = self.capDecay(grid, capopt, i);

                self.cap_weight.?.ptr(i).* = 1 - decay * decay;

                try self.buildR(R.rowSlice(i), grid, ham, pot, t, decay, i);
            }
        }

        /// Writes U exp(-i W dt/2) U^T scaled by the amplitude decay factor into a row buffer for grid point i.
        fn buildR(self: @This(), out: []Complex(T), grid: Grid(T), ham: Hamiltonian(T), pot: Potential(T), t: T, decay: T, i: usize) !void {
            const nstate = pot.nstate();

            const w, const u = try ham.getEigensystem(grid, pot, t, i);

            for (self.phases, w) |*phase, energy| {
                phase.* = std.math.complex.exp(Complex(T).init(0, -0.5 * energy).mul(self.dt));
            }

            for (0..nstate) |k| for (0..nstate) |j| {
                var sum = Complex(T).init(0, 0);

                for (self.phases, 0..) |phase, m| {
                    sum = sum.add(phase.mul(Complex(T).init(u[k * nstate + m] * u[j * nstate + m], 0)));
                }

                out[k * nstate + j] = sum.mul(Complex(T).init(decay, 0));
            };
        }

        /// Computes the real-time half-step amplitude decay exp(-dt W/2) at grid point i.
        fn capDecay(self: @This(), grid: Grid(T), capopt: anytype, i: usize) T {
            const cap = capopt orelse return 1;

            var cap_sum: T = 0;

            for (0..grid.ncol()) |j| {
                const r_val = grid.getR(i, j);

                const dist = @max(0, @max(cap.bounds[j][0] - r_val, r_val - cap.bounds[j][1]));

                if (dist > 0) cap_sum += std.math.exp(cap.exponent * dist) - 1;
            }

            return std.math.exp(-0.5 * cap_sum * self.dt.re);
        }

        /// Computes and accumulates the population absorbed by the boundary potential.
        fn accumulateAbsorbed(self: @This(), sim: anytype, capopt: anytype, adia: bool, t: T, gpa: Allocator) !void {
            const nstate = sim.wfn.W.nrow();

            const sums = try gpa.alloc(T, nstate);
            defer gpa.free(sums);

            @memset(sums, 0);

            for (0..sim.wfn.W.ncol()) |j| {
                const w = self.absorbedFractionAt(sim.wfn_kpgrids, capopt, j);

                if (w == 0) continue;

                if (adia) {
                    try accumulateAbsorbedAdiabatic(T, sim, sums, w, t, j);
                }

                if (!adia) {
                    accumulateAbsorbedDiabatic(T, sim, sums, w, j);
                }
            }

            for (0..nstate) |i| {
                sim.pop_apabs.ptr(i).* += sums[i] * sim.wfn_kpgrids.dr;
            }
        }

        /// Computes adiabatic absorbed boundary population contributions for a grid point.
        fn accumulateAbsorbedAdiabatic(comptime U: type, sim: anytype, sums: []U, w: U, t: U, j: usize) !void {
            _, const u = try sim.hams.getEigensystem(sim.wfn_kpgrids, sim.epoten, t, j);

            sim.wfn.accumulateAdiabaticDensity(u, j, w, sums);
        }

        /// Computes diabatic absorbed boundary population contributions for a grid point.
        fn accumulateAbsorbedDiabatic(comptime U: type, sim: anytype, sums: []U, w: U, j: usize) void {
            const nstate = sim.wfn.W.nrow();

            for (0..nstate) |i| {
                sums[i] += w * sim.wfn.W.at(i, j).squaredMagnitude();
            }
        }

        /// Applies the kinetic energy propagator in momentum space using FFT.
        fn applyK(self: @This(), sim: anytype) !void {
            sim.wfn.fft(-1);

            defer {
                sim.wfn.fft(1);
            }

            for (0..sim.wfn.W.nrow()) |i| for (0..sim.wfn.W.ncol()) |j| {
                sim.wfn.W.ptr(i, j).* = self.kineticPropagatorAt(sim.wfn_kpgrids, sim.hams, j).mul(sim.wfn.W.at(i, j));
            };
        }

        /// Applies the potential energy propagator in position space.
        fn applyR(self: @This(), sim: anytype, capopt: anytype, t: T, gpa: Allocator) !void {
            const nstate = sim.wfn.W.nrow();

            if (nstate < 16) {
                inline for (1..16) |N| {
                    if (nstate == N) return try self.applyRFast(N, sim, capopt, t);
                }
            }

            try self.applyRSlow(sim, capopt, t, gpa);
        }

        /// Fast potential propagation for small state spaces using stack-allocated rows and the cached or on-the-fly propagator.
        fn applyRFast(self: @This(), comptime N: usize, sim: anytype, capopt: anytype, t: T) !void {
            var rows: [N][]Complex(T) = undefined;

            var w_col: [N]Complex(T) = undefined;

            inline for (0..N) |k| {
                rows[k] = sim.wfn.W.rowSlice(k);
            }

            const ncol = sim.wfn.W.ncol();

            for (0..ncol) |j| {
                const R_j = try self.potentialPropagatorRow(sim.wfn_kpgrids, sim.hams, sim.epoten, t, capopt, j);

                inline for (0..N) |k| {
                    w_col[k] = rows[k][j];
                }

                inline for (0..N) |i| {
                    var sum_re: T = 0;
                    var sum_im: T = 0;

                    inline for (0..N) |k| {
                        const r, const w = .{ R_j[i * N + k], w_col[k] };

                        sum_re += r.re * w.re - r.im * w.im;
                        sum_im += r.re * w.im + r.im * w.re;
                    }

                    rows[i][j] = Complex(T).init(sum_re, sum_im);
                }
            }
        }

        /// General potential propagation in coordinate space for arbitrary numbers of electronic states.
        fn applyRSlow(self: @This(), sim: anytype, capopt: anytype, t: T, gpa: Allocator) !void {
            const nstate = sim.wfn.W.nrow();

            var w_col = try gpa.alloc(Complex(T), nstate);
            defer gpa.free(w_col);

            for (0..sim.wfn.W.ncol()) |j| {
                const R_j = try self.potentialPropagatorRow(sim.wfn_kpgrids, sim.hams, sim.epoten, t, capopt, j);

                for (0..nstate) |k| {
                    w_col[k] = sim.wfn.W.at(k, j);
                }

                for (0..nstate) |i| {
                    var sum = Complex(T).init(0, 0);

                    for (0..nstate) |k| {
                        sum = sum.add(R_j[i * nstate + k].mul(w_col[k]));
                    }

                    sim.wfn.W.ptr(i, j).* = sum;
                }
            }
        }
    };
}
