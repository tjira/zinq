//! Algorithms for molecular geometry optimization, including BFGS in Cartesian or redundant internal coordinates and steepest descent.

const std = @import("std");

const Allocator = std.mem.Allocator;

const InitialGuess = @import("electronic_structure.zig").InitialGuess;
const Matrix = @import("tensor.zig").Matrix;
const Vector = @import("tensor.zig").Vector;
const MolecularSystem = @import("molecular_system.zig").MolecularSystem;
const Primitive = @import("internal_coordinates.zig").Primitive;
const Space = @import("internal_coordinates.zig").Space;

const read_write = @import("read_write.zig");

const dotSlice = @import("linear_algebra.zig").dotSlice;
const formatElapsed = @import("read_write.zig").formatElapsed;
const gemm = @import("linear_algebra.zig").gemm;
const gemv = @import("linear_algebra.zig").gemv;
const getGuess = @import("electronic_structure.zig").getGuess;
const cartesianHessian = @import("model_hessian.zig").cartesianHessian;
const lindhForceConstants = @import("model_hessian.zig").lindhForceConstants;
const printf = @import("read_write.zig").printf;
const removeRigid = @import("internal_coordinates.zig").removeRigid;
const rigidBasis = @import("internal_coordinates.zig").rigidBasis;
const stripSecondaryOptions = @import("electronic_structure.zig").stripSecondaryOptions;
const syevd = @import("linear_algebra.zig").syevd;

const K_MIN = @import("model_hessian.zig").K_MIN;

/// Smallest trust radius reached by shrinking, which keeps the optimizer from stalling on numerical noise.
const TRUST_MIN = 1e-2;

/// Energy decrease predicted by the quadratic model below which the trust radius is not adapted, being dominated by SCF noise.
const PREDICTION_MIN = 1e-8;

/// Energy rise in Eh of a trial geometry still accepted as SCF noise, matching the default SCF energy convergence threshold.
const ENERGY_NOISE = 1e-8;

/// Curvature assigned to the redundant combinations of internal coordinates, 1 - P, which keeps the RFO step out of them.
const REDUNDANT_CURVATURE = 1000.0;

/// Largest number of rescalings of a curvilinear internal step to fit its Cartesian displacement into the trust radius.
const STEP_SCALINGS = 10;

/// Relative excess of the Cartesian displacement over the trust radius tolerated after rescaling a curvilinear step.
const TRUST_EXCESS = 1.01;

/// Fraction of the trust radius a step must reach to count as a full step that may expand the radius.
const TRUST_FULL_STEP = 0.8;

/// Ratio of actual to predicted energy change above which the quadratic model is trusted and the radius grows.
const RATIO_EXPAND = 0.75;

/// Ratio of actual to predicted energy change below which the quadratic model is poor and the radius shrinks.
const RATIO_SHRINK = 0.25;

/// Factor by which an accurate full step expands the trust radius.
const TRUST_GROWTH = 2.0;

/// Fraction of the last step length that becomes the trust radius after a poor model prediction.
const TRUST_SHRINK = 0.25;

/// Smallest curvature y^T s or s^T H s accepted in a BFGS update, keeping the inverse Hessian positive definite.
const CURVATURE_MIN = 1e-12;

/// Smallest cosine between the step and the gradient change for a BFGS update, rejecting nearly orthogonal pairs.
const CURVATURE_COS_MIN = 0.05;

/// Fraction of the maximum gradient limit below which the geometry is converged regardless of the step size.
const GRADIENT_SHORTCUT = 1e-2;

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

/// Convergence limits on the gradient in Eh/Bohr and on the Cartesian displacement of the last step in Bohr.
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

/// Optimizes the geometry in place with the calculation (runFn, opt) from the guess and returns the guess of the final geometry.
pub fn optimizeGeometry(comptime T: type, io: std.Io, calc: anytype, sys: *MolecularSystem(T), guess: InitialGuess(T), log: bool, gpa: Allocator) anyerror!InitialGuess(T) {
    const runFn, const opt = calc;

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

            var accepted = try optimizeLoop(T, io, .{ runFn, opt, o }, &stepper, sys, guess, log, gpa);
            errdefer accepted.deinit(gpa);

            if (log and stepper.rebuilds > 0) try printf(io, "\nNUMBER OF INTERNAL COORDINATE REBUILDS: {d}\n", .{stepper.rebuilds});

            return accepted;
        },
        .steepest_descent => |o| {
            var stepper: SteepestDescent(T) = .{ .step_size = @floatCast(o.step) };

            return optimizeLoop(T, io, .{ runFn, opt, o }, &stepper, sys, guess, log, gpa);
        },
    };
}

/// Quasi-Newton BFGS stepper taking rational function optimization steps in an adaptive trust region, in Cartesian or internal coordinates.
fn Bfgs(comptime T: type) type {
    return struct {
        const title = "BFGS";

        hessian: InitialHessian,

        atoms: []const i32,
        rigid_count: usize,

        trust_radius: T,

        trust_min: T,
        trust_max: T,

        alpha: T,

        H: Matrix(T),
        scaled: bool,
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

        rigid: []T,

        rebuild: bool,
        rebuilds: u32,

        /// Allocates the Cartesian history and rigid basis, then builds the optimization coordinates and the initial Hessian.
        fn init(atoms: []const i32, coors: []const T, coordinates: Coordinates, hessian: InitialHessian, trust_radius: f64, gpa: Allocator) !@This() {
            var self: @This() = undefined;

            self.atoms, self.hessian, self.trust_radius = .{ atoms, hessian, @floatCast(trust_radius) };

            self.trust_max, self.trust_min = .{ self.trust_radius, @min(TRUST_MIN, self.trust_radius) };

            self.has_history, self.energy_old, self.alpha = .{ false, std.math.inf(T), 1 };

            self.step_norm, self.step_linear, self.step_quadratic = .{ 0, 0, 0 };

            self.rigid_count, self.rebuild, self.rebuilds = .{ 0, false, 0 };

            self.x_old = try Vector(T).init(coors.len, gpa);
            errdefer self.x_old.deinit(gpa);

            self.dx = try Vector(T).init(coors.len, gpa);
            errdefer self.dx.deinit(gpa);

            self.rigid = try gpa.alloc(T, 6 * coors.len);
            errdefer gpa.free(self.rigid);

            try self.initCoordinates(coors, coordinates == .internal, gpa);

            return self;
        }

        /// Frees the optimization coordinates, the Hessian, the history vectors, and the rigid basis.
        fn deinit(self: *@This(), gpa: Allocator) void {
            self.deinitCoordinates(gpa);

            self.x_old.deinit(gpa);

            self.dx.deinit(gpa);

            gpa.free(self.rigid);
        }

        /// Accepts an energy not above the last one beyond SCF noise and adapts the trust radius, or backtracks with half the step.
        fn reject(self: *@This(), coors: []T, energy: T) !bool {
            if (std.math.isFinite(energy) and energy - self.energy_old <= ENERGY_NOISE) {
                if (self.has_history) self.adaptTrustRadius(energy - self.energy_old);

                self.energy_old = energy;

                return false;
            }

            if (!self.has_history) {
                std.log.err("ENERGY {d} OF THE INITIAL GEOMETRY IS NOT FINITE", .{energy});

                return error.EnergyNotANumber;
            }

            self.backtrack(coors);

            return true;
        }

        /// Halves a rejected Cartesian trial displacement about the last accepted geometry.
        fn backtrack(self: *@This(), coors: []T) void {
            self.alpha *= 0.5;

            self.trust_radius = @max(self.trust_min, self.alpha * self.step_norm);

            for (coors, self.x_old.data, self.dx.data) |*x, x0, d| x.* = x0 + self.alpha * d;
        }

        /// Updates H with the last curvature pair and takes the RFO step of the projected model, clamped to the trust radius.
        fn step(self: *@This(), coors: []T, grad: []const T, gpa: Allocator) !void {
            const rebuilt = try self.refreshCoordinates(coors, gpa);

            var gq = try Vector(T).init(self.H.nrow(), gpa);
            defer gq.deinit(gpa);

            var u = try Vector(T).init(self.H.nrow(), gpa);
            defer u.deinit(gpa);

            const q = try self.currentCoordinates(coors, grad, &gq, gpa);

            if (self.has_history and !rebuilt) try self.updateHessian(q, gq, gpa);

            @memcpy(self.q_old.data, q);

            self.g_old.copyFrom(gq);

            @memcpy(self.x_old.data, coors);

            self.has_history = true;

            var Hp = try self.stepHessian(gpa);
            defer Hp.deinit(gpa);

            try rfoStep(T, Hp, self.g_old, &u, gpa);

            if (self.space) |sp| try sp.project(&u, gpa) else removeRigid(T, u.data, self.rigid, self.rigid_count);

            try self.fitTrustRadius(coors, &u, gpa);

            try self.predictEnergyChange(Hp, u, gpa);

            self.alpha = 1;
        }

        /// Builds the internal space when requested, falls back to Cartesians if it is incomplete, and sets the initial Hessian.
        fn initCoordinates(self: *@This(), coors: []const T, internal: bool, gpa: Allocator) !void {
            var space: ?Space(T) = null;
            errdefer if (space) |*sp| sp.deinit(gpa);

            if (internal or self.hessian == .lindh) space = try Space(T).init(self.atoms, coors, gpa);

            const complete = internal and space.?.complete(coors);

            const m = if (complete) space.?.prims.len else coors.len;

            const lindh = self.hessian == .lindh;

            self.H = if (lindh) try initialLindh(T, space.?, self.atoms, coors, complete, gpa) else try Matrix(T).init(m, m, gpa);
            errdefer self.H.deinit(gpa);

            if (self.hessian == .identity) resetIdentity(T, &self.H);

            self.q_old = try Vector(T).init(m, gpa);
            errdefer self.q_old.deinit(gpa);

            self.g_old = try Vector(T).init(m, gpa);

            if (!complete) if (space) |*sp| {
                sp.deinit(gpa);

                space = null;
            };

            self.space, self.scaled = .{ space, self.hessian == .lindh };
        }

        /// Frees the internal space, the Hessian, and the coordinate and gradient history, whose sizes depend on the coordinates.
        fn deinitCoordinates(self: *@This(), gpa: Allocator) void {
            if (self.space) |*sp| sp.deinit(gpa);

            self.H.deinit(gpa);

            self.q_old.deinit(gpa);
            self.g_old.deinit(gpa);
        }

        /// Updates the internal space and rebuilds it after a linear angle or a failed back-transformation, or the Cartesian rigid basis.
        fn refreshCoordinates(self: *@This(), coors: []const T, gpa: Allocator) !bool {
            const sp = if (self.space) |*space| space else {
                self.rigid_count = rigidBasis(T, coors, self.rigid);

                return false;
            };

            try sp.update(coors, gpa);

            if (!self.rebuild and !sp.crossedLinear()) return false;

            const rebuilt = try self.rebuildSpace(coors, gpa);

            if (self.space == null) self.rigid_count = rigidBasis(T, coors, self.rigid);

            return rebuilt;
        }

        /// Rebuilds the primitives at the current geometry and carries the learned Hessian over, unless the primitive set is unchanged.
        fn rebuildSpace(self: *@This(), coors: []const T, gpa: Allocator) !bool {
            self.rebuild = false;

            var fresh = try Space(T).init(self.atoms, coors, gpa);
            defer fresh.deinit(gpa);

            if (samePrimitives(self.space.?.prims, fresh.prims)) return false;

            var Hx = try internalToCartesian(T, self.H, self.space.?, gpa);
            defer Hx.deinit(gpa);

            var next = self.*;

            try next.initCoordinates(coors, true, gpa);
            errdefer next.deinitCoordinates(gpa);

            if (next.space) |sp| try cartesianToInternal(T, &next.H, Hx, sp, gpa) else {
                next.H.copyFrom(Hx);

                next.H.addDiagonal(K_MIN);
            }

            next.scaled = self.scaled;

            self.deinitCoordinates(gpa);

            self.* = next;

            self.rebuilds += 1;

            return true;
        }

        /// Moves the coordinates along u, rescaling u until the Cartesian displacement dx fits the trust radius, and stores its norm.
        fn fitTrustRadius(self: *@This(), coors: []T, u: *Vector(T), gpa: Allocator) !void {
            for (0..STEP_SCALINGS) |i| {
                @memcpy(coors, self.x_old.data);

                if (self.space) |sp| self.rebuild = !try sp.displace(coors, u.*, gpa) else for (coors, u.data) |*x, p| {
                    x.* += p;
                }

                for (self.dx.data, coors, self.x_old.data) |*d, x, x0| d.* = x - x0;

                self.step_norm = @sqrt(dotSlice(T, self.dx.data, self.dx.data));

                if (self.step_norm <= TRUST_EXCESS * self.trust_radius or i + 1 == STEP_SCALINGS) return;

                u.muls(self.trust_radius / self.step_norm);
            }
        }

        /// Doubles the trust radius when the model was accurate on a full step at the radius and shrinks it to a quarter when it was poor.
        fn adaptTrustRadius(self: *@This(), actual: T) void {
            const predicted = self.alpha * self.step_linear + self.alpha * self.alpha * self.step_quadratic;

            if (!(predicted < -PREDICTION_MIN)) return;

            const ratio, const length = .{ actual / predicted, self.alpha * self.step_norm };

            const full = self.alpha == 1 and length > TRUST_FULL_STEP * self.trust_radius;

            if (ratio > RATIO_EXPAND and full) self.trust_radius = @min(TRUST_GROWTH * self.trust_radius, self.trust_max);

            if (ratio < RATIO_SHRINK) self.trust_radius = @max(self.trust_min, TRUST_SHRINK * length);
        }

        /// Returns the optimization coordinates and writes their gradient to gq, in internals or as the Cartesian one without rigid motion.
        fn currentCoordinates(self: *@This(), coors: []const T, grad: []const T, gq: *Vector(T), gpa: Allocator) ![]const T {
            const sp = self.space orelse {
                @memcpy(gq.data, grad);

                removeRigid(T, gq.data, self.rigid, self.rigid_count);

                return coors;
            };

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

            const cos_theta = if (s_sq * y_sq > 0) y_dot_s / @sqrt(s_sq * y_sq) else 0;

            if (y_dot_s <= CURVATURE_MIN or cos_theta <= CURVATURE_COS_MIN) return;

            if (!self.scaled) {
                resetIdentity(T, &self.H);

                self.H.muls(y_sq / y_dot_s);

                self.scaled = true;
            }

            var uv = Vector(T).fromSlice(u);

            gemv(T, &uv, self.H, Vector(T).fromSlice(s), 1, 0, false);

            const s_H_s = dotSlice(T, s, u);

            if (!(s_H_s > CURVATURE_MIN)) return;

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

/// Runs the shared loop over the calculation (runFn, opt, algo): evaluate, log, reject or accept, reuse the guess, test convergence, step.
fn optimizeLoop(comptime T: type, io: std.Io, calc: anytype, stepper: anytype, sys: *MolecularSystem(T), guess: InitialGuess(T), log: bool, gpa: Allocator) anyerror!InitialGuess(T) {
    const runFn, const opt, const algo = calc;

    var run_opt = stripSecondaryOptions(opt, .{});

    run_opt.gradient = algo.gradient;

    const retries = comptime @TypeOf(stepper.*) == Bfgs(T);

    var attempt: usize = 1;

    if (algo.iterations > 0 and log) try printHeader(io, @TypeOf(stepper.*).title, if (retries) attempt else null);

    var accepted = try guess.clone(gpa);
    errdefer accepted.deinit(gpa);

    const x_accepted = try gpa.dupe(T, sys.coors);
    defer gpa.free(x_accepted);

    errdefer {
        @memcpy(sys.coors, x_accepted);

        sys.updateCoords();
    }

    var energy_accepted: ?T = null;

    for (0..algo.iterations) |i| {
        var timer = std.Io.Timestamp.now(io, .real);

        var res = runFn(T, io, run_opt, sys, accepted, false, gpa) catch |err| {
            if (retries) {
                if (energy_accepted != null) switch (err) {
                    error.ScfDidNotConverge, error.CasscfDidNotConverge, error.DavidsonNotConverged, error.CphfDidNotConverge => {
                        attempt += 1;

                        if (read_write.log_capture) |writer| writer.end = 0;

                        if (log) {
                            try printf(io, "\nTRIAL STEP {d} REJECTED AFTER '{s}' FAILURE\n", .{ i + 1, @errorName(err) });

                            try printHeader(io, @TypeOf(stepper.*).title, attempt);
                        }

                        stepper.backtrack(sys.coors);

                        sys.updateCoords();

                        continue;
                    },
                    else => {},
                };
            }

            return err;
        };

        defer res.deinit(gpa);

        if (res.grad.len == 0) return error.GradientNotAvailable;

        const grad, const energy = .{ res.grad[0], getOptimizedEnergy(algo.gradient, res.energy) };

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

        try replaceGuess(T, &accepted, getGuess(T, res), gpa);

        if (isConverged(T, algo.convergence, grad.rms(), grad.maxAbs(), if (change != null) displacement else null)) break;

        @memcpy(x_accepted, sys.coors);

        energy_accepted = energy;

        try stepper.step(sys.coors, grad.data, gpa);

        sys.updateCoords();
    } else {
        std.log.err("GEOMETRY OPTIMIZATION DID NOT CONVERGE WITHIN {d} ITERATIONS", .{algo.iterations});

        return error.OptimizationDidNotConverge;
    }

    return accepted;
}

/// Prints the optimization table header, numbering the BFGS attempts that restart after an electronic solver failure.
fn printHeader(io: std.Io, comptime title: []const u8, attempt: ?usize) !void {
    const columns = .{ "ITER", "TOTAL ENERGY", "|DE|", "RMS(G)", "MAX(G)", "RMS(D)", "MAX(D)", "TIME" };

    const table = "{s:4} {s:20} {s:9} {s:9} {s:9} {s:9} {s:9} {s:9}\n";

    if (attempt) |n| return try printf(io, "\n" ++ title ++ " OPTIMIZATION ATTEMPT {d}\n" ++ table, .{n} ++ columns);

    try printf(io, "\n" ++ title ++ " OPTIMIZATION\n" ++ table, columns);
}

/// Tests convergence: all limits on the gradient and the last step hold, or the gradient is 100 times below its limits.
fn isConverged(comptime T: type, conv: Convergence, grad_rms: T, grad_max: T, displacement: ?[2]T) bool {
    const gradient = grad_rms < conv.gradient_rms and grad_max < conv.gradient_max;

    if (gradient and grad_max < GRADIENT_SHORTCUT * conv.gradient_max) return true;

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

/// Replaces the owned guess with a copy of the density, orbitals, and CI roots of the latest accepted geometry.
fn replaceGuess(comptime T: type, guess: *InitialGuess(T), latest: InitialGuess(T), gpa: Allocator) !void {
    const copy = try latest.clone(gpa);

    guess.deinit(gpa);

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

/// Transforms a Cartesian Hessian into redundant internals, H_q = G^- B H_x B^T G^-, neglecting the gradient term of the curvilinear map.
fn cartesianToInternal(comptime T: type, Hq: *Matrix(T), Hx: Matrix(T), space: Space(T), gpa: Allocator) !void {
    var A = try Matrix(T).init(space.B.nrow(), space.B.ncol(), gpa);
    defer A.deinit(gpa);

    var AH = try Matrix(T).init(space.B.nrow(), space.B.ncol(), gpa);
    defer AH.deinit(gpa);

    gemm(T, &A, space.Ginv, space.B, 1, 0, false, false);

    gemm(T, &AH, A, Hx, 1, 0, false, false);

    gemm(T, Hq, AH, A, 1, 0, false, true);
}

/// Transforms an internal Hessian into Cartesians, H_x = B^T H_q B, neglecting the gradient term of the curvilinear map.
fn internalToCartesian(comptime T: type, Hq: Matrix(T), space: Space(T), gpa: Allocator) !Matrix(T) {
    var HB = try Matrix(T).init(space.B.nrow(), space.B.ncol(), gpa);
    defer HB.deinit(gpa);

    var Hx = try Matrix(T).init(space.B.ncol(), space.B.ncol(), gpa);
    errdefer Hx.deinit(gpa);

    gemm(T, &HB, Hq, space.B, 1, 0, false, false);

    gemm(T, &Hx, space.B, HB, 1, 0, true, false);

    return Hx;
}

/// Returns true when two primitive sets contain the same kinds on the same atoms, in which case a rebuild would change nothing.
fn samePrimitives(a: []const Primitive, b: []const Primitive) bool {
    if (a.len != b.len) return false;

    for (a, b) |pa, pb| if (pa.kind != pb.kind or !std.mem.eql(usize, &pa.atoms, &pb.atoms)) return false;

    return true;
}

/// Overwrites a square matrix with the identity, the Hessian guess before the first curvature pair is known.
fn resetIdentity(comptime T: type, H: *Matrix(T)) void {
    H.zero();

    H.addDiagonal(1);
}

/// Returns the energy of the optimized state, the first state of the optimizer gradient option, or of the ground state.
pub fn getOptimizedEnergy(gradient: anytype, energies: anytype) @TypeOf(energies[0]) {
    const state = getOptimizedState(gradient);

    return if (state < energies.len) energies[state] else energies[0];
}

/// Returns the electronic state whose gradient drives the optimization: the first requested gradient state, or the ground state.
pub fn getOptimizedState(gradient: anytype) usize {
    return switch (gradient) {
        inline else => |g| blk: {
            if (comptime !@hasField(@TypeOf(g), "states")) break :blk 0;

            const states = g.states orelse break :blk 0;

            break :blk if (states.len > 0) states[0] else 0;
        },
    };
}
