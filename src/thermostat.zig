//! Implements thermostat algorithms for canonical ensemble molecular dynamics.

const std = @import("std");

const Matrix = @import("tensor.zig").Matrix;

const classicalKineticEnergy = @import("ensemble.zig").classicalKineticEnergy;
const seededPrng = @import("random.zig").seededPrng;

const AU2K = @import("constants.zig").AU2K;

/// Constant mixed into the seed so that the random forces are independent of the momenta sampled with an equal seed.
const SEED_MASK = 0x4C414E474556494E;

/// Tagged union for thermostat configuration options.
pub const Options = union(enum) {
    berendsen: BerendsenOptions,
    langevin: LangevinOptions,
};

/// Configuration options for the Berendsen velocity rescaling thermostat.
pub const BerendsenOptions = struct {
    tau: f64 = 100,
    temperature: f64,
};

/// Configuration options for the Langevin thermostat.
pub const LangevinOptions = struct {
    gamma: f64 = 1,
    seed: u64 = 1,
    temperature: f64,
};

/// Implements Berendsen velocity rescaling thermostat for canonical temperature coupling.
pub fn Berendsen(comptime T: type) type {
    return struct {
        dt_over_tau: T,
        target_temp: T,

        /// Initializes Berendsen thermostat parameters from configuration options.
        pub fn init(opt: BerendsenOptions, dt: T) @This() {
            return .{ .dt_over_tau = dt / opt.tau, .target_temp = opt.temperature / AU2K };
        }

        /// Applies velocity rescaling to trajectory momenta to couple with thermal bath.
        pub fn apply(self: *@This(), p: *Matrix(T), m: []const T, ndof: usize, frac: T) void {
            if (ndof == 0) return;

            const eff_dt_over_tau = frac * self.dt_over_tau;

            for (0..p.nrow()) |i| {
                const ekin = classicalKineticEnergy(T, p.rowSlice(i), m);

                const t_inst = 2 * ekin / @as(T, @floatFromInt(ndof));

                if (t_inst > 1e-12) {
                    const factor = 1 + eff_dt_over_tau * (self.target_temp / t_inst - 1);

                    for (0..p.ncol()) |j| {
                        p.ptr(i, j).* *= @sqrt(@max(0, factor));
                    }
                }
            }
        }
    };
}

/// Implements Langevin dynamics thermalization via Ornstein-Uhlenbeck stochastic integration.
pub fn Langevin(comptime T: type) type {
    return struct {
        gamma_dt: T,
        target_t: T,

        rng: std.Random.DefaultPrng,

        /// Initializes Langevin thermal parameters and pseudo-random number generator.
        pub fn init(opt: LangevinOptions, dt: T) @This() {
            const rng = seededPrng(opt.seed ^ SEED_MASK);

            return .{ .gamma_dt = opt.gamma * dt, .target_t = opt.temperature / AU2K, .rng = rng };
        }

        /// Applies the stochastic Langevin friction and random thermal kick to trajectory momenta.
        pub fn apply(self: *@This(), p: *Matrix(T), m: []const T, _: usize, frac: T) void {
            const temp = self.target_t;

            const c1 = std.math.exp(-frac * self.gamma_dt);
            const c2 = std.math.sqrt(temp * (1 - c1 * c1));

            const random = self.rng.random();

            for (0..p.nrow()) |i| for (0..p.ncol()) |j| {
                p.ptr(i, j).* = c1 * p.at(i, j) + c2 * @sqrt(m[j]) * random.floatNorm(T);
            };
        }
    };
}

/// Generic thermostat wrapper providing unified interface for canonical ensemble sampling.
pub fn Thermostat(comptime T: type) type {
    return union(enum) {
        berendsen: Berendsen(T),
        langevin: Langevin(T),

        /// Initializes the configured thermostat method.
        pub fn init(opt: Options, dt: T) @This() {
            return switch (opt) {
                .berendsen => |bopt| .{ .berendsen = Berendsen(T).init(bopt, dt) },
                .langevin => |lopt| .{ .langevin = Langevin(T).init(lopt, dt) },
            };
        }

        /// Applies the thermalization update to the trajectory ensemble momenta.
        pub fn apply(self: *@This(), p: *Matrix(T), m: []const T, ndof: usize, frac: T) void {
            switch (self.*) {
                inline else => |*t| t.apply(p, m, ndof, frac),
            }
        }
    };
}
