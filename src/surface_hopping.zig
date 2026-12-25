//! Trajectory surface hopping algorithms for nonadiabatic molecular dynamics transitions.

const std = @import("std");

const Allocator = std.mem.Allocator;
const Complex = std.math.Complex;
const DefaultPrng = std.Random.DefaultPrng;

const ElectronicPropagator = @import("electronic_propagation.zig").ElectronicPropagator;
const Ensemble = @import("ensemble.zig").Ensemble;
const Integrator = @import("integrator.zig").Integrator;
const Matrix = @import("tensor.zig").Matrix;

const CouplingOptions = @import("electronic_propagation.zig").CouplingOptions;

const seededPrng = @import("random.zig").seededPrng;

/// Constant mixed into the seed so that the hops are independent of the initial conditions sampled with an equal seed.
const SEED_MASK = 0x484F5050494E4753;

/// Kinetic energy (Eh) below which Granucci-Persico damping is skipped, its decoherence time growing without bound as E_kin -> 0.
const DECOHERENCE_EKIN_MIN = 1e-4;

/// Active state population below which hopping probabilities, divided by it, are not evaluated.
const POPULATION_MIN = 1e-14;

/// Energy gap (Eh) below which two states are degenerate and their decoherence time is not defined.
const ENERGY_GAP_MIN = 1e-14;

/// Smallest rate of change of the gap or its derivative for which a Landau-Zener crossing is resolved.
const LZ_RATE_MIN = 1e-14;

/// Smallest kinetic energy or directional mass-weighted norm for which the momentum can be rescaled.
const RESCALING_MIN = 1e-14;

/// Options for selecting Fewest Switches Tully hopping or Landau-Zener hopping models.
pub const Options = union(enum) {
    fewest_switches: FewestSwitchesOptions,
    landau_zener: LandauZenerOptions,
};

/// Options configuration for Tully's fewest switches surface hopping.
const FewestSwitchesOptions = struct {
    alpha: ?f64 = null,
    coupling: ?CouplingOptions = null,
    integrator: std.meta.Tag(Integrator(f64).Method) = .rk4,
    norm_tolerance: ?f64 = 0.05,
    nstep: u32 = 10,
    reflect_frustrated: bool = false,
    seed: u64 = 1,
};

/// Options configuration for Landau-Zener surface hopping.
const LandauZenerOptions = struct {
    multi_state: MultiState = .normal,
    seed: u64 = 1,
};

/// Multi-state crossing resolution policies for Landau-Zener surface hopping.
pub const MultiState = enum {
    normal,
    nearest,
    maxdiff,
};

/// Implements nonadiabatic state transitions via surface hopping algorithms.
pub fn SurfaceHopping(comptime T: type) type {
    return struct {
        adia_alg: bool,
        method: Method,
        nosteps: usize,

        reflect_frustrated: bool,

        probs: Matrix(T),
        targets: []usize,
        rng: DefaultPrng,

        /// Union type representing the specific surface hopping method used.
        pub const Method = union(enum) {
            fewest_switches: FewestSwitches(T),
            landau_zener: LandauZener(T),
        };

        /// Initializes the surface hopping solver and the chosen transition probability method.
        pub fn init(options: Options, nstate: usize, ntraj: usize, istate: usize, adia: bool, gpa: Allocator) !@This() {
            const seed = switch (options) {
                inline else => |field| field.seed,
            };

            const targets = try gpa.alloc(usize, ntraj);
            errdefer gpa.free(targets);

            const nstep = switch (options) {
                .fewest_switches => |field| field.nstep,
                inline else => 1,
            };

            const reflect_frustrated = switch (options) {
                .fewest_switches => |field| field.reflect_frustrated,
                inline else => false,
            };

            const rng = seededPrng(seed ^ SEED_MASK);

            var method: Method = switch (options) {
                .fewest_switches => |opt| .{
                    .fewest_switches = try FewestSwitches(T).init(opt, nstate, ntraj, istate, adia, gpa),
                },
                .landau_zener => |opt| .{
                    .landau_zener = try LandauZener(T).init(opt, nstate, ntraj, istate, adia, gpa),
                },
            };

            errdefer switch (method) {
                inline else => |*field| field.deinit(gpa),
            };

            const probs = try Matrix(T).init(ntraj, nstate, gpa);

            return .{
                .rng = rng,

                .adia_alg = adia,
                .method = method,
                .nosteps = nstep,

                .reflect_frustrated = reflect_frustrated,

                .probs = probs,

                .targets = targets,
            };
        }

        /// Deallocates surface hopping state variables and method buffers.
        pub fn deinit(self: *@This(), gpa: Allocator) void {
            self.probs.deinit(gpa);
            gpa.free(self.targets);

            switch (self.method) {
                inline else => |*field| field.deinit(gpa),
            }
        }

        /// Returns electronic wavefunction coefficients for nonadiabatic dynamics if active.
        pub fn coefs(self: @This()) ?Matrix(Complex(T)) {
            switch (self.method) {
                .fewest_switches => |fs| return fs.prop.coefs(),
                inline else => return null,
            }
        }

        /// Executes a surface hopping step, calculating transition probabilities and updating states.
        pub fn hop(self: *@This(), ensemble: *Ensemble(T), V: Matrix(T), W: Matrix(T), U: Matrix(T), nacv: Matrix(T), is_td: bool, dt: T) !bool {
            self.update(if (self.adia_alg) W else V, U);

            if (self.adia_alg) {
                try self.computeCouplings(ensemble, nacv, dt);
            }

            const subdt = dt / @as(T, @floatFromInt(self.nosteps));

            for (0..self.targets.len) |i| {
                self.targets[i] = ensemble.s.at(i);
            }

            for (0..self.nosteps) |_| {
                try self.computeProbabilities(ensemble, is_td, subdt);

                self.sampleTargetStates(ensemble);
            }

            const any_hop = self.applyTargets(ensemble, V, W, nacv, is_td);

            if (self.adia_alg) {
                self.applyDecoherence(ensemble, dt);
            }

            return any_hop;
        }

        /// Updates Hamiltonian history and eigenvector history for transition probability evaluation.
        pub fn update(self: *@This(), H: Matrix(T), U: Matrix(T)) void {
            switch (self.method) {
                inline else => |*field| field.update(H, U),
            }
        }

        /// Evaluates nonadiabatic couplings before electronic substepping if supported by the method.
        fn computeCouplings(self: *@This(), ensemble: *Ensemble(T), nacv: Matrix(T), dt: T) !void {
            switch (self.method) {
                .fewest_switches => |*fs| try fs.prop.computeCouplings(ensemble, nacv, dt),
                inline else => {},
            }
        }

        /// Applies energy-based decoherence damping to non-active electronic state amplitudes.
        fn applyDecoherence(self: *@This(), ensemble: *Ensemble(T), dt: T) void {
            switch (self.method) {
                .fewest_switches => |*fs| fs.applyDecoherence(ensemble, dt),
                inline else => {},
            }
        }

        /// Applies energy-conserving hops along the coupling vector or isotropically, and accepts them unconditionally if time-dependent.
        fn applyTargets(self: *@This(), ensemble: *Ensemble(T), V: Matrix(T), W: Matrix(T), nacv: Matrix(T), is_td: bool) bool {
            var any_hop, const nstate = .{ false, W.ncol() };

            for (0..ensemble.s.length()) |i| {
                const c, const target = .{ ensemble.s.at(i), self.targets[i] };

                if (target == c) continue;

                var enough_energy: bool = false;

                if (is_td) {
                    enough_energy = true;
                }

                if (self.adia_alg and !is_td) {
                    const dE = W.at(i, target) - W.at(i, c);

                    enough_energy = rescaleMomentum(T, ensemble, i, c, target, dE, nacv, nstate, self.reflect_frustrated);
                }

                if (!self.adia_alg and !is_td) {
                    enough_energy = rescaleMomentumIsotropic(T, ensemble, i, V.at(i, target * nstate + target) - V.at(i, c * nstate + c));
                }

                if (enough_energy) {
                    ensemble.s.ptr(i).* = target;

                    any_hop = true;
                }

                self.targets[i] = c;
            }

            return any_hop;
        }

        /// Computes state transition probabilities at the current dynamics step.
        fn computeProbabilities(self: *@This(), ensemble: *Ensemble(T), is_td: bool, dt: T) !void {
            self.probs.zero();

            if (self.adia_alg) {
                try self.computeProbabilitiesAdiabatic(ensemble, is_td, dt);
            }

            if (!self.adia_alg) {
                try self.computeProbabilitiesDiabatic(ensemble, dt);
            }
        }

        /// Computes adiabatic representation state transition probabilities.
        fn computeProbabilitiesAdiabatic(self: *@This(), ensemble: *Ensemble(T), is_td: bool, dt: T) !void {
            switch (self.method) {
                inline else => |*field| try field.computeProbabilitiesAdiabatic(&self.probs, ensemble, is_td, dt),
            }
        }

        /// Computes diabatic representation state transition probabilities.
        fn computeProbabilitiesDiabatic(self: *@This(), ensemble: *Ensemble(T), dt: T) !void {
            switch (self.method) {
                inline else => |*field| try field.computeProbabilitiesDiabatic(&self.probs, ensemble, dt),
            }
        }

        /// Performs stochastic sampling to select potential target electronic states.
        fn sampleTargetStates(self: *@This(), ensemble: *Ensemble(T)) void {
            for (0..ensemble.s.length()) |i| {
                if (self.targets[i] != ensemble.s.at(i)) continue;

                self.targets[i] = sampleTargetState(T, self.probs.rowSlice(i), ensemble.s.at(i), self.rng.random().float(T));
            }
        }
    };
}

/// Implements Tully's fewest switches surface hopping algorithm for nonadiabatic dynamics.
fn FewestSwitches(comptime T: type) type {
    return struct {
        alpha: ?T,

        prop: ElectronicPropagator(T),

        /// Allocates and initializes wavefunction coefficients and Tully integrator.
        pub fn init(opt: anytype, nstate: usize, ntraj: usize, istate: usize, adia: bool, gpa: Allocator) !@This() {
            const itg, const nt = .{ opt.integrator, opt.norm_tolerance };

            var prop = try ElectronicPropagator(T).init(opt.coupling, itg, nt, opt.nstep, nstate, ntraj, istate, adia, gpa);
            errdefer prop.deinit(gpa);

            return .{ .alpha = if (opt.alpha) |a| @floatCast(a) else null, .prop = prop };
        }

        /// Deallocates Tully fewest switches coefficients and integrator resources.
        pub fn deinit(self: *@This(), gpa: Allocator) void {
            self.prop.deinit(gpa);
        }

        /// Damps nonadiabatic electronic state amplitudes according to the Granucci-Persico decoherence time.
        pub fn applyDecoherence(self: *@This(), ensemble: *Ensemble(T), dt: T) void {
            const alpha = self.alpha orelse return;

            for (0..ensemble.s.length()) |traj| {
                const ekin = ensemble.kineticEnergy(traj);

                if (ekin <= DECOHERENCE_EKIN_MIN) continue;

                const c_row, const h_row = .{ self.prop.coefics.rowSlice(traj), self.prop.ham.rowSlice(traj) };

                dampStateAmplitudes(T, c_row, h_row, ensemble.s.at(traj), ekin, alpha, dt);
            }
        }

        /// Computes adiabatic transition probabilities using time-derivative couplings.
        pub fn computeProbabilitiesAdiabatic(self: *@This(), probs: *Matrix(T), ensemble: *Ensemble(T), is_td: bool, dt: T) !void {
            if (!self.prop.hasHistory()) return;

            for (0..ensemble.s.length()) |i| {
                const c = ensemble.s.at(i);

                try self.prop.stepTrajectoryAdiabatic(i, is_td, dt);

                const coef_c = self.prop.coefics.at(i, c);

                const rho_cc = coef_c.squaredMagnitude();

                if (rho_cc < POPULATION_MIN) continue;

                for (0..probs.ncol()) |j| {
                    if (c == j) continue;

                    const flux = self.prop.sigmatdc.at(i, c * probs.ncol() + j) * coef_c.conjugate().mul(self.prop.coefics.at(i, j)).re;

                    probs.ptr(i, j).* += @max(0, 2 * dt * flux / rho_cc);
                }
            }
        }

        /// Computes diabatic transition probabilities using diabatic coupling elements.
        pub fn computeProbabilitiesDiabatic(self: *@This(), probs: *Matrix(T), ensemble: *Ensemble(T), dt: T) !void {
            for (0..ensemble.s.length()) |i| {
                const c = ensemble.s.at(i);

                try self.prop.stepTrajectoryDiabatic(i, dt);

                const coef_c = self.prop.coefics.at(i, c);

                const rho_cc = coef_c.squaredMagnitude();

                if (rho_cc < POPULATION_MIN) continue;

                for (0..probs.ncol()) |j| {
                    if (c == j) continue;

                    const flux = self.prop.ham.at(i, c * probs.ncol() + j) * coef_c.mul(self.prop.coefics.at(i, j).conjugate()).im;

                    probs.ptr(i, j).* += @max(0, 2 * dt * flux / rho_cc);
                }
            }
        }

        /// Updates Hamiltonian history and eigenvector history for transition probability evaluation.
        pub fn update(self: *@This(), H: Matrix(T), U: Matrix(T)) void {
            self.prop.update(H, U);
        }
    };
}

/// Implements the Landau-Zener model for nonadiabatic transition probabilities.
fn LandauZener(comptime T: type) type {
    return struct {
        history: [3]Matrix(T),

        multi_state: MultiState,

        /// Allocates history matrices for tracking energy levels.
        pub fn init(options: LandauZenerOptions, nstate: usize, ntraj: usize, _: usize, adia: bool, gpa: Allocator) !@This() {
            var history: [3]Matrix(T) = undefined;

            const cols = if (adia) nstate else nstate * nstate;

            history[0] = try Matrix(T).init(ntraj, cols, gpa);
            errdefer history[0].deinit(gpa);

            history[1] = try Matrix(T).init(ntraj, cols, gpa);
            errdefer history[1].deinit(gpa);

            history[2] = try Matrix(T).init(ntraj, cols, gpa);
            errdefer history[2].deinit(gpa);

            history[0].fill(std.math.nan(T));
            history[1].fill(std.math.nan(T));
            history[2].fill(std.math.nan(T));

            return .{ .history = history, .multi_state = options.multi_state };
        }

        /// Deallocates history matrices used in Landau-Zener calculations.
        pub fn deinit(self: *@This(), gpa: Allocator) void {
            self.history[0].deinit(gpa);
            self.history[1].deinit(gpa);
            self.history[2].deinit(gpa);
        }

        /// Computes transition probabilities from adiabatic energy level curvatures.
        pub fn computeProbabilitiesAdiabatic(self: *@This(), probs: *Matrix(T), ensemble: *Ensemble(T), _: bool, dt: T) !void {
            if (std.math.isNan(self.history[0].at(0, 0))) return;

            for (0..self.history[0].nrow()) |i| {
                const c = ensemble.s.at(i);

                var best_j: ?usize = null;

                var best_metric: T, var best_prob: T = .{ if (self.multi_state == .nearest) std.math.inf(T) else -std.math.inf(T), 0 };

                var crossing_count: usize = 0;

                for (0..self.history[0].ncol()) |j| {
                    if (c == j) continue;

                    const z0 = @abs(self.history[0].at(i, j) - self.history[0].at(i, c));
                    const z1 = @abs(self.history[1].at(i, j) - self.history[1].at(i, c));
                    const z2 = @abs(self.history[2].at(i, j) - self.history[2].at(i, c));

                    const dz1 = (z1 - z0) / dt;
                    const dz2 = (z2 - z1) / dt;

                    if (dz1 < 0 and dz2 >= 0) {
                        const d2z = (dz2 - dz1) / dt;

                        if (d2z > LZ_RATE_MIN) {
                            const b = (z2 - z0) / (2 * dt);

                            var z_min = z1 - (b * b) / (2 * d2z);

                            if (z_min < 0) z_min = 0;

                            const p = std.math.exp(-(std.math.pi / 2.0) * std.math.sqrt((z_min * z_min * z_min) / d2z));

                            crossing_count += 1;

                            switch (self.multi_state) {
                                .normal => probs.ptr(i, j).* = p,
                                .nearest => if (z_min < best_metric) {
                                    best_metric, best_j, best_prob = .{ z_min, j, p };
                                },
                                .maxdiff => if (d2z > best_metric) {
                                    best_metric, best_j, best_prob = .{ d2z, j, p };
                                },
                            }
                        }
                    }
                }

                switch (self.multi_state) {
                    .normal => if (crossing_count > 1) {
                        var sum: T = 0;

                        for (0..self.history[0].ncol()) |j| sum += probs.at(i, j);

                        if (sum > 1.0) {
                            for (0..self.history[0].ncol()) |j| probs.ptr(i, j).* /= sum;
                        }
                    },
                    .nearest, .maxdiff => if (best_j) |j| {
                        probs.ptr(i, j).* = best_prob;
                    },
                }
            }
        }

        /// Computes transition probabilities from diabatic energy level crossings.
        pub fn computeProbabilitiesDiabatic(self: *@This(), probs: *Matrix(T), ensemble: *Ensemble(T), dt: T) !void {
            if (std.math.isNan(self.history[1].at(0, 0))) return;

            for (0..self.history[0].nrow()) |i| {
                const c = ensemble.s.at(i);

                const v_cc_old = self.history[1].at(i, c * probs.ncol() + c);
                const v_cc_new = self.history[2].at(i, c * probs.ncol() + c);

                for (0..probs.ncol()) |j| {
                    if (c == j) continue;

                    const gap_old = v_cc_old - self.history[1].at(i, j * probs.ncol() + j);
                    const gap_new = v_cc_new - self.history[2].at(i, j * probs.ncol() + j);

                    if ((gap_old > 0 and gap_new <= 0) or (gap_old < 0 and gap_new >= 0)) {
                        const d_gap = @abs(gap_new - gap_old) / dt;

                        if (d_gap > LZ_RATE_MIN) {
                            const frac = @abs(gap_old) / (@abs(gap_old) + @abs(gap_new));

                            const v_old = self.history[1].at(i, c * probs.ncol() + j);
                            const v_new = self.history[2].at(i, c * probs.ncol() + j);

                            const v_cj = @abs((1 - frac) * v_old + frac * v_new);

                            probs.ptr(i, j).* = 1 - std.math.exp(-2 * std.math.pi * v_cj * v_cj / d_gap);
                        }
                    }
                }
            }
        }

        /// Updates Hamiltonian history matrices.
        pub fn update(self: *@This(), H: Matrix(T), _: Matrix(T)) void {
            for (0..H.nrow()) |i| for (0..H.ncol()) |j| {
                self.history[0].ptr(i, j).* = self.history[1].at(i, j);
                self.history[1].ptr(i, j).* = self.history[2].at(i, j);

                self.history[2].ptr(i, j).* = H.at(i, j);
            };
        }
    };
}

/// Evaluates Granucci-Persico decoherence time from active-target energy gap and kinetic energy.
fn computeDecoherenceTime(comptime T: type, delta_e: T, ekin: T, alpha: T) T {
    return (1 + alpha / ekin) / delta_e;
}

/// Damps inactive amplitudes by exp(-dt/2tau_j) and rescales the active one so that the total electronic population is exactly one.
fn dampStateAmplitudes(comptime T: type, coefs: []Complex(T), ham: []const T, c: usize, ekin: T, alpha: T, dt: T) void {
    if (ekin <= DECOHERENCE_EKIN_MIN) return;

    const rho_cc = coefs[c].squaredMagnitude();

    if (rho_cc < POPULATION_MIN) return;

    var total_norm: T = 0;

    for (coefs) |z| total_norm += z.squaredMagnitude();

    var rho_inactive: T = 0;

    for (0..coefs.len) |j| if (j != c) {
        const delta_e = @abs(ham[j] - ham[c]);

        if (delta_e >= ENERGY_GAP_MIN) {
            const d = std.math.exp(-0.5 * dt / computeDecoherenceTime(T, delta_e, ekin, alpha));

            coefs[j].re *= d;
            coefs[j].im *= d;
        }

        rho_inactive += coefs[j].squaredMagnitude();
    };

    const renorm = std.math.sqrt(@max(0, total_norm - rho_inactive) / rho_cc);

    coefs[c].re *= renorm;
    coefs[c].im *= renorm;
}

/// Rescales nuclear momentum along nonadiabatic coupling vectors or isotropically to conserve total energy.
fn rescaleMomentum(comptime T: type, ensemble: *Ensemble(T), traj: usize, c: usize, k: usize, dE: T, nacv: Matrix(T), nstate: usize, reflect: bool) bool {
    if (dE == 0) return true;

    var a: T = 0;
    var b: T = 0;

    var pivot: T = 0;

    for (0..ensemble.p.ncol()) |j| {
        const d_j, const m_j = .{ nacv.at(traj, j * nstate * nstate + c * nstate + k), ensemble.m[j] };

        a += 0.5 * d_j * d_j / m_j;

        b += (ensemble.p.at(traj, j) / m_j) * d_j;

        if (@abs(d_j) > @abs(pivot)) pivot = d_j;
    }

    if (!std.math.isFinite(a) or !std.math.isFinite(b) or !std.math.isFinite(dE)) return false;

    if (a < RESCALING_MIN) {
        return rescaleMomentumIsotropic(T, ensemble, traj, dE);
    }

    return rescaleMomentumDirectional(T, ensemble, traj, c, k, .{ a, b, pivot }, dE, nacv, nstate, reflect);
}

/// Applies directional momentum rescaling along nonadiabatic coupling vector or reflects on frustrated hops.
fn rescaleMomentumDirectional(comptime T: type, ens: *Ensemble(T), i: usize, c: usize, k: usize, projection: [3]T, dE: T, nacv: Matrix(T), n: usize, reflect: bool) bool {
    const a, const b, const pivot = projection;

    const projected = b / @sqrt(a);

    const discriminant = @mulAdd(T, projected, projected, -4 * dE);

    if (!std.math.isFinite(discriminant)) return false;

    const roundoff = 4 * std.math.floatEps(T) * @abs(4 * dE);

    const allowed = discriminant >= -roundoff;

    if (!allowed and !reflect) return false;

    const copysign = std.math.copysign(@sqrt(@max(0, discriminant)), if (b == 0) pivot else b);

    const shift = if (allowed) -2 * (dE / (projected + copysign)) else -projected;

    const gamma = shift / @sqrt(a);

    if (!std.math.isFinite(gamma)) return false;

    for (0..ens.p.ncol()) |j| {
        const d = nacv.at(i, j * n * n + c * n + k);

        const p = ens.p.ptr(i, j);

        p.* = @mulAdd(T, gamma, d, p.*);
    }

    return allowed;
}

/// Rescales nuclear momentum isotropically to conserve total energy after hopping.
fn rescaleMomentumIsotropic(comptime T: type, ensemble: *Ensemble(T), i: usize, dE: T) bool {
    if (dE == 0) return true;

    const ekin_old = ensemble.kineticEnergy(i);

    if (!std.math.isFinite(ekin_old) or ekin_old < RESCALING_MIN or !std.math.isFinite(dE)) {
        return false;
    }

    const ekin_new = ekin_old - dE;

    if (!std.math.isFinite(ekin_new) or ekin_new < 0) {
        return false;
    }

    const factor = @sqrt(ekin_new) / @sqrt(ekin_old);

    for (0..ensemble.p.ncol()) |j| {
        ensemble.p.ptr(i, j).* *= factor;
    }

    return true;
}

/// Stochastically samples the target electronic state from accumulated transition probabilities.
fn sampleTargetState(comptime T: type, probs_row: []T, current: usize, rv: T) usize {
    var sum: T = 0;

    for (probs_row) |p| sum += p;

    if (sum > 1.0) {
        for (probs_row) |*p| p.* /= sum;
    }

    var accum: T = 0;

    for (probs_row, 0..) |p, j| {
        accum += p;

        if (rv < accum) return j;
    }

    return current;
}
