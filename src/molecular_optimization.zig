//! Algorithms for molecular geometry optimization, including BFGS in Cartesian or redundant internal coordinates and steepest descent.

const std = @import("std");

const Allocator = std.mem.Allocator;

const Matrix = @import("tensor.zig").Matrix;
const Vector = @import("tensor.zig").Vector;
const MolecularSystem = @import("molecular_system.zig").MolecularSystem;
const Space = @import("internal_coordinates.zig").Space;

const dotSlice = @import("linear_algebra.zig").dotSlice;
const formatElapsed = @import("read_write.zig").formatElapsed;
const gemm = @import("linear_algebra.zig").gemm;
const gemv = @import("linear_algebra.zig").gemv;
const getDensity = @import("electronic_structure.zig").getDensity;
const getOrbitals = @import("electronic_structure.zig").getOrbitals;
const cartesianHessian = @import("model_hessian.zig").cartesianHessian;
const lindhForceConstants = @import("model_hessian.zig").lindhForceConstants;
const printf = @import("read_write.zig").printf;
const stripSecondaryOptions = @import("electronic_structure.zig").stripSecondaryOptions;
const syevd = @import("linear_algebra.zig").syevd;

/// Smallest trust radius reached by shrinking, which keeps the optimizer from stalling on numerical noise.
const TRUST_MIN = 1e-2;

/// Energy decrease predicted by the quadratic model below which the trust radius is not adapted, being dominated by SCF noise.
const PREDICTION_MIN = 1e-8;

/// Curvature assigned to the redundant combinations of internal coordinates, 1 - P, which keeps the RFO step out of them.
const REDUNDANT_CURVATURE = 1000.0;

/// Largest number of rescalings of a curvilinear internal step to fit its Cartesian displacement into the trust radius.
const STEP_SCALINGS = 10;

/// Relative excess of the Cartesian displacement over the trust radius tolerated after rescaling a curvilinear step.
const TRUST_EXCESS = 1.01;

/// Configuration options for BFGS quasi-Newton molecular geometry optimization.
fn BfgsOptions(comptime GradOpt: type) type {
    return struct {
        convergence: Convergence = .{},
        coordinates: Coordinates = .internal,
        gradient: GradOpt = .{ .analytic = .{} },
        hessian: InitialHessian = .lindh,
        iterations: u32 = 100,
        trust_radius: f64 = 0.3,
    };
}

/// Convergence limits on the gradient in Eh/bohr and on the Cartesian displacement of the last step in bohr.
const Convergence = struct {
    gradient_max: f64 = 3e-4,
    gradient_rms: f64 = 1e-4,
    step_max: f64 = 4e-3,
    step_rms: f64 = 2e-3,
};

/// Coordinates in which the BFGS step is taken: plain Cartesians or redundant internal coordinates.
const Coordinates = enum { cartesian, internal };

/// Initial BFGS Hessian: the self-scaled identity or the Lindh model Hessian.
const InitialHessian = enum { identity, lindh };

/// Tagged union specifying molecular geometry optimization algorithms.
pub fn OptimizeOptions(comptime GradOpt: type) type {
    return union(enum) {
        bfgs: BfgsOptions(GradOpt),
        steepest_descent: SteepestDescentOptions(GradOpt),
    };
}

/// Configuration options for steepest descent molecular geometry optimization.
fn SteepestDescentOptions(comptime GradOpt: type) type {
    return struct {
        convergence: Convergence = .{},
        gradient: GradOpt = .{ .analytic = .{} },
        iterations: u32 = 100,
        step: f64 = 1e-1,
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

/// Quasi-Newton BFGS stepper taking rational function optimization steps in an adaptive trust region, in Cartesian or internal coordinates.
fn Bfgs(comptime T: type) type {
    return struct {
        const title = "BFGS";

        trust_radius: T,

        alpha: T,

        H: Matrix(T),
        scaled: bool,
        trust_max: T,
        step_norm: T,

        space: ?Space(T),
        q_old: Vector(T),
        g_old: Vector(T),
        x_old: Vector(T),

        step_quadratic: T,
        has_history: bool,

        dx: Vector(T),
        energy_old: T,

        step_linear: T,

        /// Builds the internal space when needed, falls back to Cartesians if it is incomplete, and sets the initial Hessian.
        fn init(atoms: []const i32, coors: []const T, coordinates: Coordinates, hessian: InitialHessian, trust_radius: f64, gpa: Allocator) !@This() {
            var space: ?Space(T) = null;
            errdefer if (space) |*sp| sp.deinit(gpa);

            if (coordinates == .internal or hessian == .lindh) space = try Space(T).init(atoms, coors, gpa);

            const internal = coordinates == .internal and space.?.complete(coors);

            const m, const n = .{ if (internal) space.?.prims.len else coors.len, coors.len };

            var self: @This() = undefined;

            self.has_history, self.scaled, self.energy_old, self.alpha = .{ false, hessian == .lindh, std.math.inf(T), 1 };

            self.trust_radius, self.trust_max = .{ @floatCast(trust_radius), @floatCast(trust_radius) };

            self.step_norm, self.step_linear, self.step_quadratic = .{ 0, 0, 0 };

            self.H = if (hessian == .lindh) try initialLindh(T, space.?, atoms, coors, internal, gpa) else try Matrix(T).init(m, m, gpa);
            errdefer self.H.deinit(gpa);

            if (hessian == .identity) resetIdentity(T, &self.H);

            const names, const sizes = .{ .{ "q_old", "g_old", "x_old", "dx" }, .{ m, m, n, n } };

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

        /// Frees the internal space, the Hessian, and the history vectors.
        fn deinit(self: *@This(), gpa: Allocator) void {
            if (self.space) |*sp| sp.deinit(gpa);

            self.H.deinit(gpa);

            inline for (.{ "q_old", "g_old", "x_old", "dx" }) |name| @field(self, name).deinit(gpa);
        }

        /// Accepts a lower energy and adapts the trust radius, or backtracks along the last Cartesian displacement with half the step.
        fn reject(self: *@This(), coors: []T, energy: T) !bool {
            if (energy <= self.energy_old) {
                if (self.has_history) self.adaptTrustRadius(energy - self.energy_old);

                self.energy_old = energy;

                return false;
            }

            if (!self.has_history) return error.EnergyNotANumber;

            self.alpha *= 0.5;

            self.trust_radius = @max(TRUST_MIN, self.alpha * self.step_norm);

            for (coors, self.x_old.data, self.dx.data) |*x, x0, d| x.* = x0 + self.alpha * d;

            return true;
        }

        /// Updates H with the last curvature pair and takes the RFO step of the projected model, clamped to the trust radius.
        fn step(self: *@This(), coors: []T, grad: []const T, gpa: Allocator) !void {
            var gq = try Vector(T).init(self.H.nrow(), gpa);
            defer gq.deinit(gpa);

            var u = try Vector(T).init(self.H.nrow(), gpa);
            defer u.deinit(gpa);

            const q = try self.currentCoordinates(coors, grad, &gq, gpa);

            if (self.has_history) try self.updateHessian(q, gq, gpa);

            @memcpy(self.q_old.data, q);

            @memcpy(self.g_old.data, gq.data);

            @memcpy(self.x_old.data, coors);

            self.has_history = true;

            var Hp = try self.stepHessian(gpa);
            defer Hp.deinit(gpa);

            try rfoStep(T, Hp, self.g_old, &u, gpa);

            if (self.space) |sp| try sp.project(&u, gpa);

            try self.fitTrustRadius(coors, &u, gpa);

            try self.predictEnergyChange(Hp, u, gpa);

            self.alpha = 1;
        }

        /// Moves the coordinates along u, rescaling u until the Cartesian displacement dx fits the trust radius, and stores its norm.
        fn fitTrustRadius(self: *@This(), coors: []T, u: *Vector(T), gpa: Allocator) !void {
            for (0..STEP_SCALINGS) |i| {
                @memcpy(coors, self.x_old.data);

                if (self.space) |sp| try sp.displace(coors, u.*, gpa) else for (coors, u.data) |*x, p| {
                    x.* += p;
                }

                for (self.dx.data, coors, self.x_old.data) |*d, x, x0| d.* = x - x0;

                self.step_norm = @sqrt(dotSlice(T, self.dx.data, self.dx.data));

                if (self.step_norm <= TRUST_EXCESS * self.trust_radius or i + 1 == STEP_SCALINGS) return;

                u.muls(self.trust_radius / self.step_norm);
            }
        }

        /// Doubles the trust radius when the quadratic model was accurate on a step at the radius and quarters it when it was poor.
        fn adaptTrustRadius(self: *@This(), actual: T) void {
            const predicted = self.alpha * self.step_linear + self.alpha * self.alpha * self.step_quadratic;

            if (!(predicted < -PREDICTION_MIN)) return;

            const ratio, const length = .{ actual / predicted, self.alpha * self.step_norm };

            if (ratio > 0.75 and length > 0.8 * self.trust_radius) self.trust_radius = @min(2 * self.trust_radius, self.trust_max);

            if (ratio < 0.25) self.trust_radius = @max(TRUST_MIN, 0.25 * length);
        }

        /// Evaluates the optimization coordinates and writes their gradient to gq, transforming both into internals if needed.
        fn currentCoordinates(self: *@This(), coors: []const T, grad: []const T, gq: *Vector(T), gpa: Allocator) ![]const T {
            const sp = if (self.space) |*space| space else {
                @memcpy(gq.data, grad);

                return coors;
            };

            try sp.update(coors, gpa);

            try sp.gradient(grad, gq, gpa);

            return sp.q.data;
        }

        /// Stores the linear g.u and quadratic u.Hu/2 terms of the model energy change along the step u.
        fn predictEnergyChange(self: *@This(), Hp: Matrix(T), u: Vector(T), gpa: Allocator) !void {
            var Hu = try Vector(T).init(u.length(), gpa);
            defer Hu.deinit(gpa);

            gemv(T, &Hu, Hp, u, 1, 0, false);

            self.step_linear = dotSlice(T, self.g_old.data, u.data);

            self.step_quadratic = 0.5 * dotSlice(T, u.data, Hu.data);
        }

        /// Returns the model Hessian of the step: P H P + c (1 - P) in redundant internals with the penalty c, or H in Cartesians.
        fn stepHessian(self: *@This(), gpa: Allocator) !Matrix(T) {
            var Hp = try self.H.clone(gpa);
            errdefer Hp.deinit(gpa);

            const sp = self.space orelse return Hp;

            var HP = try Matrix(T).init(self.H.nrow(), self.H.ncol(), gpa);
            defer HP.deinit(gpa);

            gemm(T, &HP, self.H, sp.P, 1, 0, false, false);

            gemm(T, &Hp, sp.P, HP, 1, 0, false, false);

            for (0..Hp.nrow()) |j| for (0..Hp.ncol()) |k| {
                Hp.ptr(j, k).* += REDUNDANT_CURVATURE * (@as(T, @floatFromInt(@intFromBool(j == k))) - sp.P.at(j, k));
            };

            return Hp;
        }

        /// Applies the BFGS Hessian update when y.s is positive and the s-y angle is below 87 degrees, scaling H0 by y.y/y.s on first use.
        fn updateHessian(self: *@This(), q: []const T, gq: Vector(T), gpa: Allocator) !void {
            const m = q.len;

            const work = try gpa.alloc(T, 3 * m);
            defer gpa.free(work);

            const s, const y, const u = .{ work[0..m], work[m .. 2 * m], work[2 * m ..] };

            for (s, q, self.q_old.data) |*sj, a, b| sj.* = a - b;

            if (self.space) |sp| sp.difference(s, q, self.q_old.data);

            for (y, gq.data, self.g_old.data) |*yj, g, g0| yj.* = g - g0;

            const y_dot_s, const s_sq, const y_sq = .{ dotSlice(T, y, s), dotSlice(T, s, s), dotSlice(T, y, y) };

            const cos_theta = if (s_sq * y_sq > 1e-24) y_dot_s / @sqrt(s_sq * y_sq) else 0;

            if (y_dot_s <= 1e-12 or cos_theta <= 0.05) return;

            if (!self.scaled) {
                resetIdentity(T, &self.H);

                self.H.muls(y_sq / y_dot_s);

                self.scaled = true;
            }

            var uv = Vector(T).fromSlice(u);

            gemv(T, &uv, self.H, Vector(T).fromSlice(s), 1, 0, false);

            const s_H_s = dotSlice(T, s, u);

            if (!(s_H_s > 1e-12)) return;

            for (0..m) |j| for (0..m) |k| {
                self.H.ptr(j, k).* += y[j] * y[k] / y_dot_s - u[j] * u[k] / s_H_s;
            };
        }
    };
}

/// Fixed-length steepest descent stepper moving the coordinates against the energy gradient.
fn SteepestDescent(comptime T: type) type {
    return struct {
        const title = "STEEPEST DESCENT";

        step_size: T,

        /// Steepest descent never rejects a geometry.
        fn reject(_: *@This(), _: []T, _: T) !bool {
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
        const fmt = "\n" ++ @TypeOf(stepper.*).title ++ " OPTIMIZATION\n{s:4} {s:20} {s:9} {s:9} {s:9} {s:9} {s:9} {s:9}\n";

        try printf(io, fmt, .{ "ITER", "TOTAL ENERGY", "|DE|", "RMS(G)", "MAX(G)", "RMS(D)", "MAX(D)", "TIME" });
    }

    var guess_density: ?Matrix(T) = if (Pg) |guess| try guess.clone(gpa) else null;
    errdefer if (guess_density) |*p| p.deinit(gpa);

    var guess_orbitals: ?Matrix(T) = null;
    defer if (guess_orbitals) |*m| m.deinit(gpa);

    const x_accepted = try gpa.dupe(T, sys.coors);
    defer gpa.free(x_accepted);

    var energy_accepted: ?T = null;

    for (0..algo.iterations) |i| {
        var timer = std.Io.Timestamp.now(io, .real);

        var res = try runFn(T, io, run_opt, sys, guess_density, guess_orbitals, false, gpa);
        defer res.deinit(gpa);

        if (res.grad.len == 0) return error.GradientNotAvailable;

        const grad, const energy = .{ res.grad[0], getOptimizedEnergy(run_opt, res.energy) };

        const change: ?T = if (energy_accepted) |e| energy - e else null;

        const displacement = displacementNorms(T, sys.coors, x_accepted);

        if (log) {
            var time_buf: [32]u8 = undefined;

            const time_str = formatElapsed(&time_buf, timer.untilNow(io, .real));

            const values = .{ i + 1, energy, @abs(change orelse 0), grad.rms(), grad.maxAbs(), displacement[0], displacement[1], time_str };

            try printf(io, "{d:4} {d:20.14} {e:9.3} {e:9.3} {e:9.3} {e:9.3} {e:9.3} {s:9}\n", values);
        }

        if (try stepper.reject(sys.coors, energy)) {
            sys.updateCoords();

            continue;
        }

        try replaceGuess(T, &guess_density, getDensity(T, res), gpa);

        try replaceGuess(T, &guess_orbitals, getOrbitals(T, res), gpa);

        if (isConverged(T, algo.convergence, grad.rms(), grad.maxAbs(), if (change != null) displacement else null)) break;

        @memcpy(x_accepted, sys.coors);

        energy_accepted = energy;

        try stepper.step(sys.coors, grad.data, gpa);

        sys.updateCoords();
    } else return error.OptimizationDidNotConverge;

    return guess_density.?;
}

/// Tests convergence: all limits on the gradient and the last step hold, or the gradient is 100 times below its limits.
fn isConverged(comptime T: type, conv: Convergence, grad_rms: T, grad_max: T, displacement: ?[2]T) bool {
    const gradient = grad_rms < conv.gradient_rms and grad_max < conv.gradient_max;

    if (gradient and grad_max < 1e-2 * conv.gradient_max) return true;

    const step = if (displacement) |d| d[0] < conv.step_rms and d[1] < conv.step_max else false;

    return gradient and step;
}

/// Returns the RMS and maximum absolute Cartesian displacement between two geometries.
fn displacementNorms(comptime T: type, coors: []const T, reference: []const T) [2]T {
    var sum: T, var max: T = .{ 0, 0 };

    for (coors, reference) |x, x0| {
        sum += (x - x0) * (x - x0);

        max = @max(max, @abs(x - x0));
    }

    return .{ @sqrt(sum / @as(T, @floatFromInt(@max(coors.len, 1)))), max };
}

/// Writes the rational function optimization step u = v/v_last from the lowest eigenvector v of the augmented Hessian [[H, g], [g^T, 0]].
fn rfoStep(comptime T: type, H: Matrix(T), g: Vector(T), u: *Vector(T), gpa: Allocator) !void {
    const m = g.length();

    var A = try Matrix(T).initZero(m + 1, m + 1, gpa);
    defer A.deinit(gpa);

    var U = try Matrix(T).init(m + 1, m + 1, gpa);
    defer U.deinit(gpa);

    var W = try Vector(T).init(m + 1, gpa);
    defer W.deinit(gpa);

    for (0..m) |j| {
        @memcpy(A.rowSlice(j)[0..m], H.rowSlice(j));

        A.ptr(j, m).*, A.ptr(m, j).* = .{ g.at(j), g.at(j) };
    }

    try syevd(T, &W, &U, A);

    const last = U.at(m, 0);

    if (@abs(last) < 1e-12) {
        for (u.data, g.data) |*uj, gj| uj.* = -gj;

        return;
    }

    for (u.data, 0..) |*uj, j| uj.* = U.at(j, 0) / last;
}

/// Replaces a stored SCF guess matrix with a copy of the latest converged one.
fn replaceGuess(comptime T: type, guess: *?Matrix(T), latest: Matrix(T), gpa: Allocator) !void {
    const copy = try latest.clone(gpa);

    if (guess.*) |*m| m.deinit(gpa);

    guess.* = copy;
}

/// Returns the Lindh model Hessian: the diagonal force constants K in internal coordinates or B^T K B in Cartesians.
fn initialLindh(comptime T: type, space: Space(T), atoms: []const i32, coors: []const T, internal: bool, gpa: Allocator) !Matrix(T) {
    const k = try gpa.alloc(T, space.prims.len);
    defer gpa.free(k);

    lindhForceConstants(T, space.prims, atoms, coors, k);

    if (!internal) return cartesianHessian(T, space.B, k, gpa);

    var H = try Matrix(T).initZero(k.len, k.len, gpa);

    for (k, 0..) |kj, j| H.ptr(j, j).* = kj;

    return H;
}

/// Overwrites a square matrix with the identity, the Hessian guess before the first curvature pair is known.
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
