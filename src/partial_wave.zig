//! Computes total and partial quantum reactive scattering cross sections via angular momentum expansion.

const std = @import("std");

const Allocator = std.mem.Allocator;

const FluxAnalysis = @import("flux_analysis.zig").FluxAnalysis;
const Matrix = @import("tensor.zig").Matrix;
const Potential = @import("potential.zig").Potential;
const Vector = @import("tensor.zig").Vector;

const printf = @import("read_write.zig").printf;
const scaleRotationalCoupling = @import("wavepacket.zig").scaleRotationalCoupling;
const suffixPath = @import("read_write.zig").suffixPath;
const syevd = @import("linear_algebra.zig").syevd;

/// Factor on the maximum flux energy that sets the wavenumber bounding the angular momenta needed for convergence.
const ENERGY_MARGIN = 1.1;

/// Partial waves added beyond the classical estimate k r_peak to converge the tunneling tail of the cross section.
const EXTRA_PARTIAL_WAVES = 4;

/// Configuration options for quantum partial wave scattering calculations.
pub const PartialWaveOptions = struct {
    log_interval: u32 = 1,
    max: ?u32 = null,
    step: u32 = 1,
    threads: ?u32 = null,
    write: PartialWaveWrite = .{},
};

/// Output file destinations for persisting computed partial wave scattering observables.
pub const PartialWaveWrite = struct {
    cross_section: ?[]const u8 = null,
};

/// Thread-safe counters and lock for parallel partial wave distribution.
pub fn PartialWaveContext(comptime T: type) type {
    return struct {
        next_j: std.atomic.Value(u32),
        in_mutx: std.Io.Mutex = .init,

        completed: std.atomic.Value(u32) = .init(0),

        failed: std.atomic.Value(bool) = .init(false),

        j_max: u32,

        /// Propagates partial wavepackets concurrently and accumulates state-resolved reaction cross sections.
        pub fn worker(self: *@This(), io: std.Io, opt: anytype, log: bool, gpa: Allocator, thread_sigma: ?*Matrix(T), comptime initFn: anytype, comptime solveFn: anytype) void {
            const pw = opt.partial_waves.?;

            var arena = std.heap.ArenaAllocator.init(gpa);
            defer arena.deinit();

            const tasks = self.j_max / pw.step + 1;

            while (true) {
                const j = self.next_j.fetchAdd(pw.step, .monotonic);

                if (j > self.j_max) break;

                const timer = std.Io.Timestamp.now(io, .real);

                _ = arena.reset(.retain_capacity);

                var opt_j = opt;

                opt_j.j_quantum_number = j;
                opt_j.partial_waves = null;

                const alloc = arena.allocator();

                inline for (@typeInfo(@TypeOf(opt_j.write)).@"struct".field_names) |name| {
                    if (@field(opt_j.write, name)) |p| {
                        @field(opt_j.write, name) = injectAngularFname(p, j, alloc) catch self.markFailed();
                    }
                }

                if (opt_j.flux_analysis) |*fa| if (fa.write.cross_section) |p| {
                    fa.write.cross_section = injectAngularFname(p, j, alloc) catch self.markFailed();
                };

                self.in_mutx.lockUncancelable(io);

                var sim = initFn(T, io, opt_j, alloc) catch |err| {
                    self.in_mutx.unlock(io);

                    std.log.err("ERROR '{s}' OCCURRED WHILE INITIALIZING THE J={d} PARTIAL WAVE SIMULATION", .{ @errorName(err), j });

                    self.failed.store(true, .monotonic);

                    continue;
                };

                self.in_mutx.unlock(io);

                defer sim.deinit(alloc);

                var res = solveFn(T, io, .{ .opt = opt_j, .sim = &sim, .eigs = 0, .log = false }, alloc) catch |err| {
                    std.log.err("ERROR '{s}' OCCURRED WHILE RUNNING THE J={d} PARTIAL WAVE SIMULATION", .{ @errorName(err), j });

                    self.failed.store(true, .monotonic);

                    continue;
                };

                defer res.deinit(alloc);

                var p_peak: T, var p_integ: T = .{ 0, 0 };

                if (res.cross_section) |*s_j| {
                    const fa = opt.flux_analysis.?;

                    const flux_res = integratePartialFlux(T, s_j, fa, opt.initial_conditions.state);

                    p_peak, p_integ = .{ flux_res.peak, flux_res.integ };

                    if (thread_sigma) |sigma| {
                        self.accumulatePartialCrossSection(sigma, s_j, fa, j, pw.step, opt.mass[0], gpa) catch {
                            self.failed.store(true, .monotonic);
                        };
                    }
                }

                const r_0 = opt.initial_conditions.position[0];

                const j_flt = @as(T, @floatFromInt(j));

                const v_cent = if (r_0 != 0) j_flt * (j_flt + 1) / (2 * opt.mass[0] * r_0 * r_0) else 0;

                const done = self.completed.fetchAdd(1, .monotonic) + 1;

                if (log and (done == 1 or (done - 1) % pw.log_interval == 0 or done == tasks)) {
                    self.logWorkerProgress(io, done - 1, j, v_cent, p_peak, p_integ, timer.untilNow(io, .real));
                }
            }
        }

        /// Flags the partial wave run as failed and yields a null output path so the task can still proceed.
        fn markFailed(self: *@This()) ?[]const u8 {
            self.failed.store(true, .monotonic);

            return null;
        }

        /// Accumulates energy-resolved reaction probability into the thread cross section matrix with trapezoidal endpoint weights.
        fn accumulatePartialCrossSection(self: @This(), sigma: *Matrix(T), s_j: *const Matrix(T), fa: anytype, j: u32, step: u32, mass_0: f64, gpa: Allocator) !void {
            if (sigma.data.len == 0) {
                sigma.* = try Matrix(T).initZero(s_j.nrow(), s_j.ncol(), gpa);
            }

            const dj: T = if (step == 1) 1 else blk: {
                const s: T = @floatFromInt(step);

                const first, const last = .{ j == 0, j + step > self.j_max };

                if (first and last) break :blk @floatFromInt(self.j_max + 1);

                if (first) break :blk 0.5 * (s + 1);

                if (last) break :blk 0.5 * (s + 1) + @as(T, @floatFromInt(self.j_max - j));

                break :blk s;
            };

            const factor = dj * std.math.pi * (2 * @as(T, @floatFromInt(j)) + 1) / (2 * @as(T, @floatCast(mass_0)));

            for (0..s_j.nrow()) |ei| {
                const E = FluxAnalysis(T).getCollisionEnergy(fa, ei);

                if (E <= 0) continue;

                for (0..s_j.ncol()) |col| {
                    sigma.ptr(ei, col).* += (factor / E) * s_j.at(ei, col);
                }
            }
        }

        /// Integrates reaction probability across energies and finds peak probability.
        fn integratePartialFlux(comptime U: type, s_j: *const Matrix(U), fa: anytype, init_state: u32) struct { peak: U, integ: U } {
            var p_peak: U, var p_integ: U, var p_prev: U = .{ 0, 0, 0 };

            var e_prev: U = FluxAnalysis(U).getCollisionEnergy(fa, 0);

            for (0..s_j.nrow()) |ei| {
                const e_curr = FluxAnalysis(U).getCollisionEnergy(fa, ei);

                var p_row: U = 0;

                for (0..s_j.ncol()) |col| {
                    if (s_j.ncol() > 1 and col == init_state) continue;

                    p_row += s_j.at(ei, col);
                }

                if (p_row > p_peak) p_peak = p_row;

                if (ei > 0) {
                    p_integ += 0.5 * (p_prev + p_row) * (e_curr - e_prev);
                }

                p_prev, e_prev = .{ p_row, e_curr };
            }

            return .{ .peak = p_peak, .integ = p_integ };
        }

        /// Formats and logs partial wave worker progress to stdout under mutual exclusion.
        fn logWorkerProgress(self: *@This(), io: std.Io, idx: u32, j: u32, v_cent: T, p_peak: T, p_integ: T, elapsed: anytype) void {
            self.in_mutx.lockUncancelable(io);

            defer self.in_mutx.unlock(io);

            const fmt = "{d:06} {d:7} {d:12.6} {e:12.3} {e:12.3} {f}\n";

            printf(io, fmt, .{ idx, j, v_cent, p_peak, p_integ, elapsed }) catch {};
        }
    };
}

/// Estimates the largest partial wave from the most restrictive barrier passed before the classical turning point, else from k r_0.
pub fn estimateMaxJ(comptime T: type, io: std.Io, opt: anytype, gpa: Allocator) !u32 {
    const fa, const npoint = .{ opt.flux_analysis.?, opt.grid.npoint };

    const dr = (opt.grid.bounds[0][1] - opt.grid.bounds[0][0]) / @as(f64, @floatFromInt(npoint));

    const r_0, const e_avail = .{ opt.initial_conditions.position[0], ENERGY_MARGIN * fa.e_max };

    var pot = try Potential(T).init(io, opt.potential, gpa);
    defer pot.deinit(gpa);

    const nstate = pot.nstate();

    const v_ref: f64 = @as(f64, @floatCast(try FluxAnalysis(T).getThreshold(opt, pot, gpa))) - fa.asymptotic_offset;

    var V = try Matrix(T).init(nstate, nstate, gpa);
    defer V.deinit(gpa);

    var U = try Matrix(T).init(nstate, nstate, gpa);
    defer U.deinit(gpa);

    var W = try Vector(T).init(nstate, gpa);
    defer W.deinit(gpa);

    const r_target = if (opt.initial_conditions.momentum[0] < 0) fa.flux_bounds[0][0] else fa.flux_bounds[0][1];

    const sign: f64, const nstep: usize = .{ if (r_target < r_0) -1 else 1, @intFromFloat(@abs(r_target - r_0) / dr) };

    var j_lim: f64, var v_prev: [2]f64 = .{ 0, .{ std.math.inf(f64), std.math.inf(f64) } };

    for (0..nstep + 1) |i| {
        const r = r_0 + sign * @as(f64, @floatFromInt(i)) * dr;

        try pot.evaluate(T, V.data, &.{@as(T, @floatCast(r))}, 0);

        if (opt.rotational_coupling) scaleRotationalCoupling(T, V.data, nstate, opt.j_quantum_number);

        const v = try statePotential(T, V, &U, &W, opt.initial_conditions.state, opt.initial_conditions.adiabatic) - v_ref;

        if (i == 0) j_lim = classicalMaxJ(opt.mass[0], e_avail - v, @max(@abs(r_0), dr));

        if (v > e_avail) break;

        if (v_prev[0] > v_prev[1] and v_prev[0] >= v) {
            j_lim = @min(j_lim, classicalMaxJ(opt.mass[0], e_avail - v_prev[0], @max(@abs(r - sign * dr), dr)));
        }

        v_prev = .{ v, v_prev[0] };
    }

    return @max(@as(u32, @intFromFloat(@ceil(j_lim))) + EXTRA_PARTIAL_WAVES, 1);
}

/// Injects the J partial wave index into output filenames.
pub fn injectAngularFname(path: []const u8, j: u32, allocator: Allocator) ![]const u8 {
    if (std.mem.indexOf(u8, path, "{J}")) |idx| {
        return try std.fmt.allocPrint(allocator, "{s}{d}{s}", .{ path[0..idx], j, path[idx + 3 ..] });
    }

    return try suffixPath(allocator, path, "J{d}", .{j});
}

/// Returns the adiabatic eigenvalue or diabatic diagonal element of the selected electronic state at a single grid point.
fn statePotential(comptime T: type, V: Matrix(T), U: *Matrix(T), W: *Vector(T), state: u32, adiabatic: bool) !f64 {
    if (!adiabatic) return @floatCast(V.at(state, state));

    try syevd(T, W, U, V);

    return @floatCast(W.at(state));
}

/// Returns the classical angular momentum r sqrt(2 mu E) whose centrifugal barrier at r equals the available kinetic energy E.
fn classicalMaxJ(mass: f64, e_kin: f64, r: f64) f64 {
    return r * std.math.sqrt(2 * mass * @max(e_kin, 0));
}
