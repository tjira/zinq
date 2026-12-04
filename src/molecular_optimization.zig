//! Algorithms for molecular geometry optimization, including BFGS in Cartesian or redundant internal coordinates and steepest descent.

const std = @import("std");

const Allocator = std.mem.Allocator;

const Matrix = @import("tensor.zig").Matrix;
const Vector = @import("tensor.zig").Vector;
const MolecularSystem = @import("molecular_system.zig").MolecularSystem;
const Space = @import("internal_coordinates.zig").Space;

const dotSlice = @import("linear_algebra.zig").dotSlice;
const formatElapsed = @import("read_write.zig").formatElapsed;
const gemv = @import("linear_algebra.zig").gemv;
const getDensity = @import("electronic_structure.zig").getDensity;
const getOrbitals = @import("electronic_structure.zig").getOrbitals;
const cartesianInverse = @import("model_hessian.zig").cartesianInverse;
const lindhForceConstants = @import("model_hessian.zig").lindhForceConstants;
const printf = @import("read_write.zig").printf;
const stripSecondaryOptions = @import("electronic_structure.zig").stripSecondaryOptions;

/// Configuration options for BFGS quasi-Newton molecular geometry optimization.
pub fn BfgsOptions(comptime GradOpt: type) type {
    return struct {
        coordinates: Coordinates = .internal,
        gradient: GradOpt = .{ .analytic = .{} },
        hessian: InitialHessian = .lindh,
        iterations: u32 = 100,
        threshold: f64 = 1e-4,
        trust_radius: f64 = 0.3,
    };
}

/// Coordinates in which the BFGS step is taken: plain Cartesians or redundant internal coordinates.
pub const Coordinates = enum { cartesian, internal };

/// Initial BFGS inverse Hessian: the self-scaled identity or the inverse of the Lindh model Hessian.
pub const InitialHessian = enum { identity, lindh };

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
            var stepper = try Bfgs(T).init(sys.atoms, sys.coors, o.coordinates, o.hessian, o.trust_radius, gpa);
            defer stepper.deinit(gpa);

            if (log and o.coordinates == .internal and stepper.space == null) {
                try printf(io, "\nINCOMPLETE INTERNAL COORDINATES ARE REPLACED BY CARTESIAN COORDINATES\n", .{});
            }

            if (log and stepper.space != null) {
                try printf(io, "\nNUMBER OF REDUNDANT INTERNAL COORDINATES: {d}\n", .{stepper.space.?.prims.len});
            }

            return optimizeLoop(T, io, runFn, opt, o, &stepper, sys, Pg, log, gpa);
        },
        .steepest_descent => |o| {
            var stepper: SteepestDescent(T) = .{ .step_size = @floatCast(o.step) };

            return optimizeLoop(T, io, runFn, opt, o, &stepper, sys, Pg, log, gpa);
        },
    };
}

/// Quasi-Newton BFGS stepper in Cartesian or redundant internal coordinates with a model or self-scaled initial inverse Hessian.
fn Bfgs(comptime T: type) type {
    return struct {
        pub const title = "BFGS";

        space: ?Space(T),

        H: Matrix(T),

        q_old: Vector(T),
        g_old: Vector(T),

        scaled: bool = false,

        s: Vector(T),
        y: Vector(T),
        u: Vector(T),

        x_old: Vector(T),

        gq: Vector(T),
        dx: Vector(T),

        has_history: bool = false,

        energy_old: T = std.math.inf(T),

        alpha: T = 1,

        trust_radius: T,

        /// Builds the internal space when needed, falls back to Cartesians if it is incomplete, and sets the initial inverse Hessian.
        fn init(atoms: []const i32, coors: []const T, coordinates: Coordinates, hessian: InitialHessian, trust_radius: f64, gpa: Allocator) !@This() {
            var space: ?Space(T) = null;
            errdefer if (space) |*sp| sp.deinit(gpa);

            if (coordinates == .internal or hessian == .lindh) space = try Space(T).init(atoms, coors, gpa);

            const internal = coordinates == .internal and space.?.complete(coors);

            const m, const n = .{ if (internal) space.?.prims.len else coors.len, coors.len };

            var self: @This() = undefined;

            self.has_history, self.scaled, self.energy_old, self.alpha = .{ false, hessian == .lindh, std.math.inf(T), 1 };

            self.trust_radius = @floatCast(trust_radius);

            self.H = if (hessian == .lindh) try initialLindh(T, space.?, atoms, coors, internal, gpa) else try Matrix(T).init(m, m, gpa);
            errdefer self.H.deinit(gpa);

            if (hessian == .identity) resetIdentity(T, &self.H);

            const names, const sizes = .{ .{ "q_old", "g_old", "gq", "s", "y", "u", "x_old", "dx" }, .{ m, m, m, m, m, m, n, n } };

            var done: usize = 0;

            errdefer inline for (names, 0..) |name, k| if (k < done) @field(self, name).deinit(gpa);

            inline for (names, sizes) |name, size| {
                @field(self, name) = try Vector(T).init(size, gpa);

                done += 1;
            }

            if (!internal) if (space) |*sp| {
                sp.deinit(gpa);

                space = null;
            };

            self.space = space;

            return self;
        }

        /// Frees the internal space, the inverse Hessian, and the history vectors.
        fn deinit(self: *@This(), gpa: Allocator) void {
            if (self.space) |*sp| sp.deinit(gpa);

            self.H.deinit(gpa);

            inline for (.{ "q_old", "g_old", "gq", "s", "y", "u", "x_old", "dx" }) |name| @field(self, name).deinit(gpa);
        }

        /// Rejects a geometry whose energy rose: keeps H and backtracks along the previous Cartesian displacement with half the step.
        fn reject(self: *@This(), coors: []T, energy: T) bool {
            if (!(energy > self.energy_old)) {
                self.energy_old = energy;

                return false;
            }

            self.alpha *= 0.5;

            for (coors, self.x_old.data, self.dx.data) |*x, x0, d| x.* = x0 + self.alpha * d;

            return true;
        }

        /// Updates H with the curvature pair of the last step and moves along the projected -H g, clamped to the trust radius.
        fn step(self: *@This(), coors: []T, grad: []const T, gpa: Allocator) !void {
            const q = try self.currentCoordinates(coors, grad, gpa);

            if (self.has_history) {
                for (self.s.data, q, self.q_old.data) |*sj, a, b| sj.* = a - b;

                if (self.space) |sp| sp.difference(self.s.data, q, self.q_old.data);

                for (self.y.data, self.gq.data, self.g_old.data) |*yj, g, g0| yj.* = g - g0;

                self.updateInverseHessian();
            }

            @memcpy(self.q_old.data, q);

            @memcpy(self.g_old.data, self.gq.data);

            @memcpy(self.x_old.data, coors);

            self.has_history = true;

            gemv(T, &self.u, self.H, self.g_old, -1, 0, false);

            if (self.space) |*sp| sp.project(&self.u);

            const norm = @sqrt(dotSlice(T, self.u.data, self.u.data));

            if (norm > self.trust_radius) self.u.muls(self.trust_radius / norm);

            if (self.space) |*sp| sp.displace(coors, self.u);

            if (self.space == null) for (coors, self.u.data) |*x, p| {
                x.* += p;
            };

            for (self.dx.data, coors, self.x_old.data) |*d, x, x0| d.* = x - x0;

            self.alpha = 1;
        }

        /// Evaluates the optimization coordinates and stores their gradient in gq, transforming both into internals if needed.
        fn currentCoordinates(self: *@This(), coors: []const T, grad: []const T, gpa: Allocator) ![]const T {
            const sp = if (self.space) |*space| space else {
                @memcpy(self.gq.data, grad);

                return coors;
            };

            try sp.update(coors, gpa);

            sp.gradient(grad, &self.gq);

            return sp.q.data;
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
        fn step(self: *@This(), coors: []T, grad: []const T, _: Allocator) !void {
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

        try stepper.step(sys.coors, grad.data, gpa);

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

/// Returns the inverse Lindh model Hessian: diagonal 1/k in internal coordinates or the floored inverse of B^T K B in Cartesians.
fn initialLindh(comptime T: type, space: Space(T), atoms: []const i32, coors: []const T, internal: bool, gpa: Allocator) !Matrix(T) {
    const k = try gpa.alloc(T, space.prims.len);
    defer gpa.free(k);

    lindhForceConstants(T, space.prims, atoms, coors, k);

    if (!internal) return cartesianInverse(T, space.B, k, gpa);

    var H = try Matrix(T).initZero(k.len, k.len, gpa);

    for (k, 0..) |kj, j| H.ptr(j, j).* = 1 / kj;

    return H;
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
