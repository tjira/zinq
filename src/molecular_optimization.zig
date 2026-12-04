//! Algorithms for molecular geometry optimization, including BFGS and steepest descent.

const std = @import("std");

const Allocator = std.mem.Allocator;

const Matrix = @import("tensor.zig").Matrix;
const Vector = @import("tensor.zig").Vector;
const MolecularSystem = @import("molecular_system.zig").MolecularSystem;

const dotSlice = @import("linear_algebra.zig").dotSlice;
const formatElapsed = @import("read_write.zig").formatElapsed;
const gemv = @import("linear_algebra.zig").gemv;
const getDensity = @import("electronic_structure.zig").getDensity;
const getOrbitals = @import("electronic_structure.zig").getOrbitals;
const printf = @import("read_write.zig").printf;
const stripSecondaryOptions = @import("electronic_structure.zig").stripSecondaryOptions;

/// Configuration options for BFGS quasi-Newton molecular geometry optimization.
pub fn BfgsOptions(comptime GradOpt: type) type {
    return struct {
        gradient: GradOpt = .{ .analytic = .{} },
        iterations: u32 = 100,
        threshold: f64 = 1e-4,
        trust_radius: f64 = 0.3,
    };
}

/// Tagged union specifying molecular geometry optimization algorithms.
pub fn OptimizeOptions(comptime GradOpt: type) type {
    return union(enum) {
        bfgs: BfgsOptions(GradOpt),
        steepest_descent: SteepestDescentOptions(GradOpt),
    };
}

/// Configuration options for steepest descent molecular geometry optimization.
pub fn SteepestDescentOptions(comptime GradOpt: type) type {
    return struct {
        gradient: GradOpt = .{ .analytic = .{} },
        iterations: u32 = 100,
        step: f64 = 1e-1,
        threshold: f64 = 1e-4,
    };
}

/// Optimizes the molecular geometry in place with the configured algorithm and returns the density of the final accepted geometry.
pub fn optimizeGeometry(comptime T: type, io: std.Io, runFn: anytype, opt: anytype, sys: *MolecularSystem(T), Pg: ?Matrix(T), log: bool, gpa: Allocator) anyerror!Matrix(T) {
    return switch (opt.optimize.?) {
        .bfgs => |o| {
            var stepper = try Bfgs(T).init(3 * sys.atoms.len, o.trust_radius, gpa);
            defer stepper.deinit(gpa);

            return optimizeLoop(T, io, runFn, opt, o, &stepper, sys, Pg, log, gpa);
        },
        .steepest_descent => |o| {
            var stepper: SteepestDescent(T) = .{ .step_size = @floatCast(o.step) };

            return optimizeLoop(T, io, runFn, opt, o, &stepper, sys, Pg, log, gpa);
        },
    };
}

/// Quasi-Newton BFGS stepper with a self-scaled inverse Hessian, trust-radius step clamping, and backtracking after an energy rise.
fn Bfgs(comptime T: type) type {
    return struct {
        pub const title = "BFGS";

        has_history: bool = false,

        H: Matrix(T),
        s: Vector(T),
        y: Vector(T),
        u: Vector(T),

        scaled: bool = false,

        x_old: Vector(T),
        g_old: Vector(T),

        energy_old: T = std.math.inf(T),

        alpha: T,

        trust_radius: T,

        /// Allocates the inverse Hessian, set to identity, and the coordinate and gradient history vectors.
        fn init(n: usize, trust_radius: f64, gpa: Allocator) !@This() {
            var self: @This() = undefined;

            self.energy_old, self.alpha, self.trust_radius = .{ std.math.inf(T), 1, @floatCast(trust_radius) };

            self.has_history, self.scaled = .{ false, false };

            self.H = try Matrix(T).init(n, n, gpa);
            errdefer self.H.deinit(gpa);

            const names = .{ "x_old", "g_old", "s", "y", "u" };

            var done: usize = 0;

            errdefer inline for (names, 0..) |name, k| if (k < done) @field(self, name).deinit(gpa);

            inline for (names) |name| {
                @field(self, name) = try Vector(T).init(n, gpa);

                done += 1;
            }

            resetIdentity(T, &self.H);

            return self;
        }

        /// Frees the inverse Hessian and the history vectors.
        fn deinit(self: *@This(), gpa: Allocator) void {
            self.H.deinit(gpa);

            inline for (.{ "x_old", "g_old", "s", "y", "u" }) |name| @field(self, name).deinit(gpa);
        }

        /// Rejects a geometry whose energy rose: keeps H and backtracks along the previous quasi-Newton direction with half the step.
        fn reject(self: *@This(), coors: []T, energy: T) bool {
            if (!(energy > self.energy_old)) {
                self.energy_old = energy;

                return false;
            }

            self.alpha *= 0.5;

            for (coors, self.x_old.data, self.u.data) |*x, x0, p| x.* = x0 + self.alpha * p;

            return true;
        }

        /// Updates H with the curvature pair of the last step and moves along -H g, clamped to the trust radius.
        fn step(self: *@This(), coors: []T, grad: []const T) void {
            if (self.has_history) {
                for (self.s.data, self.y.data, coors, self.x_old.data, grad, self.g_old.data) |*sj, *yj, x, x0, g, g0| {
                    sj.*, yj.* = .{ x - x0, g - g0 };
                }

                self.updateInverseHessian();
            }

            @memcpy(self.x_old.data, coors);

            @memcpy(self.g_old.data, grad);

            self.has_history = true;

            gemv(T, &self.u, self.H, self.g_old, -1, 0, false);

            const norm = @sqrt(dotSlice(T, self.u.data, self.u.data));

            self.alpha = if (norm > self.trust_radius) self.trust_radius / norm else 1;

            for (coors, self.u.data) |*x, p| x.* += self.alpha * p;
        }

        /// Applies the BFGS update when y.s is positive and the s-y angle is below about 87 degrees, scaling H0 by y.s/y.y on first use.
        fn updateInverseHessian(self: *@This()) void {
            const s, const y = .{ self.s.data, self.y.data };

            const y_dot_s, const s_sq, const y_sq = .{ dotSlice(T, y, s), dotSlice(T, s, s), dotSlice(T, y, y) };

            const cos_theta = if (s_sq * y_sq > 1e-24) y_dot_s / @sqrt(s_sq * y_sq) else 0;

            if (y_dot_s <= 1e-12 or cos_theta <= 0.05) return;

            if (!self.scaled) {
                self.H.zero();

                for (0..s.len) |j| self.H.ptr(j, j).* = y_dot_s / y_sq;

                self.scaled = true;
            }

            gemv(T, &self.u, self.H, self.y, 1, 0, false);

            const u = self.u.data;

            const rho, const c = .{ 1 / y_dot_s, (dotSlice(T, y, u) / y_dot_s + 1) / y_dot_s };

            for (0..s.len) |j| for (0..s.len) |k| {
                self.H.ptr(j, k).* += -rho * (s[j] * u[k] + u[j] * s[k]) + c * s[j] * s[k];
            };
        }
    };
}

/// Fixed-length steepest descent stepper moving the coordinates against the energy gradient.
fn SteepestDescent(comptime T: type) type {
    return struct {
        pub const title = "STEEPEST DESCENT";

        step_size: T,

        /// Steepest descent never rejects a geometry.
        fn reject(_: *@This(), _: []T, _: T) bool {
            return false;
        }

        /// Moves the coordinates by -step times the gradient.
        fn step(self: *@This(), coors: []T, grad: []const T) void {
            for (coors, grad) |*x, g| x.* -= self.step_size * g;
        }
    };
}

/// Runs the shared optimization loop: evaluate, log, let the stepper reject or accept, reuse the guess, test convergence, step.
fn optimizeLoop(comptime T: type, io: std.Io, runFn: anytype, opt: anytype, algo: anytype, stepper: anytype, sys: *MolecularSystem(T), Pg: ?Matrix(T), log: bool, gpa: Allocator) anyerror!Matrix(T) {
    var run_opt = stripSecondaryOptions(opt, .{});

    run_opt.gradient = algo.gradient;

    if (algo.iterations > 0 and log) {
        const fmt = "\n" ++ @TypeOf(stepper.*).title ++ " OPTIMIZATION\n{s:4} {s:20} {s:9} {s:9} {s:9}\n";

        try printf(io, fmt, .{ "ITER", "TOTAL ENERGY", "RMS(G)", "MAX(G)", "TIME" });
    }

    var guess_density: ?Matrix(T) = if (Pg) |guess| try guess.clone(gpa) else null;
    errdefer if (guess_density) |*p| p.deinit(gpa);

    var guess_orbitals: ?Matrix(T) = null;
    defer if (guess_orbitals) |*m| m.deinit(gpa);

    for (0..algo.iterations) |i| {
        var timer = std.Io.Timestamp.now(io, .real);

        var res = try runFn(T, io, run_opt, sys, guess_density, guess_orbitals, false, gpa);
        defer res.deinit(gpa);

        if (res.grad.len == 0) return error.GradientNotAvailable;

        const grad = res.grad[0];

        const rms_grad, const energy = .{ grad.rms(), getOptimizedEnergy(run_opt, res.energy) };

        if (log) {
            var time_buf: [32]u8 = undefined;

            const time_str = formatElapsed(&time_buf, timer.untilNow(io, .real));

            try printf(io, "{d:4} {d:20.14} {e:9.3} {e:9.3} {s:9}\n", .{ i + 1, energy, rms_grad, grad.maxAbs(), time_str });
        }

        if (stepper.reject(sys.coors, energy)) {
            sys.updateCoords();

            continue;
        }

        try replaceGuess(T, &guess_density, getDensity(T, res), gpa);
        try replaceGuess(T, &guess_orbitals, getOrbitals(T, res), gpa);

        if (rms_grad < algo.threshold and grad.maxAbs() < algo.threshold) break;

        stepper.step(sys.coors, grad.data);

        sys.updateCoords();
    } else return error.OptimizationDidNotConverge;

    return guess_density.?;
}

/// Replaces a stored SCF guess matrix with a copy of the latest converged one.
fn replaceGuess(comptime T: type, guess: *?Matrix(T), latest: Matrix(T), gpa: Allocator) !void {
    const copy = try latest.clone(gpa);

    if (guess.*) |*m| m.deinit(gpa);

    guess.* = copy;
}

/// Overwrites a square matrix with the identity, the inverse Hessian guess before the first curvature pair is known.
fn resetIdentity(comptime T: type, H: *Matrix(T)) void {
    H.zero();

    for (0..H.nrow()) |j| H.ptr(j, j).* = 1;
}

/// Retrieves the target electronic state energy for geometry optimization logging.
fn getOptimizedEnergy(opt: anytype, energies: anytype) @TypeOf(energies[0]) {
    const state: usize = blk: {
        if (!comptime @hasField(@TypeOf(opt), "gradient")) break :blk 0;

        const gradopt = opt.gradient orelse break :blk 0;

        switch (gradopt) {
            inline else => |g| {
                if (!comptime @hasField(@TypeOf(g), "states")) break :blk 0;

                const states = g.states orelse break :blk 0;

                if (states.len > 0) break :blk states[0];

                break :blk 0;
            },
        }
    };

    return if (state < energies.len) energies[state] else energies[0];
}
