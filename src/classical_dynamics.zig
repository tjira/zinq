//! Classical molecular dynamics trajectory simulation on adiabatic or diabatic potential energy surfaces.

const std = @import("std");

const Allocator = std.mem.Allocator;
const Complex = std.math.Complex;

const classical_forces = @import("classical_forces.zig");
const ensemble_mod = @import("ensemble.zig");
const initial_conditions_mod = @import("initial_conditions.zig");

const Ehrenfest = @import("ehrenfest_dynamics.zig").Ehrenfest;
const EhrenfestOptions = @import("ehrenfest_dynamics.zig").Options;
const ElectronicPropagator = @import("electronic_propagation.zig").ElectronicPropagator;
const Matrix = @import("tensor.zig").Matrix;
const Potential = @import("potential.zig").Potential;
const PotentialOptions = @import("potential.zig").Options;
const SurfaceHopping = @import("surface_hopping.zig").SurfaceHopping;
const SurfaceHoppingOptions = @import("surface_hopping.zig").Options;
const Thermostat = @import("thermostat.zig").Thermostat;
const ThermostatOptions = @import("thermostat.zig").Options;
const Vector = @import("tensor.zig").Vector;
const validation = @import("validation.zig");

const getMass = @import("constants.zig").getMass;
const buildModelNacvs = @import("electronic_propagation.zig").buildModelNacvs;
const createFile = @import("read_write.zig").createFile;
const getTrajectoryPath = @import("read_write.zig").getTrajectoryPath;
const printBracketed = @import("read_write.zig").printBracketed;
const printf = @import("read_write.zig").printf;
const resolveSeed = @import("random.zig").resolveSeed;
const writeMatrixGrid = @import("read_write.zig").writeMatrixGrid;
const writeXyzFrame = @import("read_write.zig").writeXyzFrame;
const writeXyzTrajectory = @import("read_write.zig").writeXyzTrajectory;

const AMU2AU = @import("constants.zig").AMU2AU;
const AU2K = @import("constants.zig").AU2K;

pub const Ensemble = ensemble_mod.Ensemble;
pub const GradientBuffer = classical_forces.GradientBuffer;
pub const InitialConditions = initial_conditions_mod.InitialConditions;

const sampleWignerAbInitio = initial_conditions_mod.sampleWignerAbInitio;

/// Configuration options for the classical molecular dynamics simulation.
pub const Options = struct {
    adiabatic: bool = true,
    initial_conditions: InitialConditions = .{},
    iterations: u32,
    log_interval: u32 = 1,
    mass: ?[]const f64 = null,
    nonadiabatic: ?NonadiabaticOptions = null,
    potential: PotentialOptions,
    stream: Write = .{},
    thermostat: ?ThermostatOptions = null,
    time_step: f64,
    trajectories: u32,
    write: Write = .{},
};

/// Tagged union for multi-state non-adiabatic trajectory propagation methods.
pub const NonadiabaticOptions = union(enum) {
    ehrenfest: EhrenfestOptions,
    surface_hopping: SurfaceHoppingOptions,
};

/// Final ensemble-averaged observables and the final positions, momenta, and active states of the trajectories, one row each.
pub fn Result(comptime T: type) type {
    return struct {
        observables: Observables(T),

        position: Matrix(T),
        momentum: Matrix(T),

        states: Vector(usize),

        /// Deallocates memory associated with the trajectory simulation result observables.
        pub fn deinit(self: *@This(), gpa: Allocator) void {
            self.observables.deinit(gpa);

            self.position.deinit(gpa);
            self.momentum.deinit(gpa);

            self.states.deinit(gpa);
        }
    };
}

/// Output paths for recording or streaming trajectory observables to disk during dynamics.
const Write = struct {
    kinetic_energy: ?[]const u8 = null,
    momentum: ?[]const u8 = null,
    population: ?[]const u8 = null,
    position: ?[]const u8 = null,
    potential_energy: ?[]const u8 = null,
    state_coefficient: ?[]const u8 = null,
    state_potential_energy: ?[]const u8 = null,
    temperature: ?[]const u8 = null,
    total_energy: ?[]const u8 = null,
};

/// Trajectory observables named after the write and stream option fields that request them.
const Quantity = enum {
    kinetic_energy,
    momentum,
    population,
    position,
    potential_energy,
    state_coefficient,
    state_potential_energy,
    temperature,
    total_energy,

    /// Returns the field of the averaged observables struct that stores this quantity, if any.
    fn field(comptime self: @This()) ?[]const u8 {
        return switch (self) {
            .kinetic_energy => "ekin",
            .momentum => "mom",
            .population => "pop",
            .position => "pos",
            .potential_energy => "epot",
            .state_coefficient => "state_coef",
            .state_potential_energy => "state_epot",
            .temperature => "temp",
            .total_energy => null,
        };
    }

    /// Returns true for Cartesian vector quantities written as XYZ frames for molecular systems.
    fn isCartesian(self: @This()) bool {
        return self == .position or self == .momentum;
    }

    /// Returns the number of values per trajectory for this quantity.
    fn width(self: @This(), ndim: usize, nstate: usize) usize {
        return switch (self) {
            .momentum, .position => ndim,
            .population, .state_coefficient, .state_potential_energy => nstate,
            else => 1,
        };
    }
};

/// Manages real-time streaming output files, one per trajectory, for every requested observable.
const StreamWriter = struct {
    files: [@typeInfo(Quantity).@"enum".field_names.len]?[]std.Io.File = @splat(null),

    /// Opens trajectory output files for configured observables and writes matrix headers where applicable.
    pub fn init(io: std.Io, stream: Write, atoms: []const i32, ndim: usize, ntraj: usize, nstep: usize, nstate: usize, gpa: Allocator) !@This() {
        var self = @This(){};
        errdefer self.deinit(io, gpa);

        inline for (comptime std.enums.values(Quantity)) |q| if (@field(stream, @tagName(q))) |path| {
            const files = try gpa.alloc(std.Io.File, ntraj);
            errdefer gpa.free(files);

            var count: usize = 0;
            errdefer for (files[0..count]) |*f| f.close(io);

            var buffer: [1024]u8 = undefined;

            for (0..ntraj) |k| {
                const fname = try getTrajectoryPath(path, k, ntraj, gpa);
                defer gpa.free(fname);

                files[k] = try createFile(io, fname);

                count += 1;

                if (q.isCartesian() and atoms.len > 0) continue;

                var writer = files[k].writerStreaming(io, &buffer);

                try writer.interface.print("{d} {d}\n", .{ nstep, q.width(ndim, nstate) + 1 });

                try writer.interface.flush();
            }

            self.files[@backingInt(q)] = files;
        };

        return self;
    }

    /// Closes all trajectory output files and deallocates handles.
    pub fn deinit(self: *@This(), io: std.Io, gpa: Allocator) void {
        for (self.files) |maybe| if (maybe) |files| {
            for (files) |*file| file.close(io);

            gpa.free(files);
        };
    }

    /// Appends the current step's per-trajectory values of every streamed observable.
    pub fn write(self: @This(), comptime T: type, io: std.Io, sim: SimulationState(T), atoms: []const i32, time: T) !void {
        var buffer: [8192]u8 = undefined;

        const ndim, const nstate = .{ sim.elpoten.ndim(), sim.elpoten.nstate() };

        inline for (comptime std.enums.values(Quantity)) |q| if (self.files[@backingInt(q)]) |files| {
            for (files, 0..) |file, k| {
                var writer = file.writerStreaming(io, &buffer);

                if (q.isCartesian() and atoms.len > 0) {
                    const vals = if (q == .position) sim.ensemble.r.rowSlice(k) else sim.ensemble.p.rowSlice(k);

                    const state = if (sim.propag.isSurfaceHopping()) sim.ensemble.s.at(k) else null;

                    try writeXyzFrame(T, &writer.interface, atoms, vals, time, state, if (q == .position) .position else .momentum);
                }

                if (!q.isCartesian() or atoms.len == 0) {
                    const vals = sim.scratch.data[0..q.width(ndim, nstate)];

                    trajectoryValues(T, sim, q, k, vals);

                    try writer.interface.print("{d:20.14}", .{time});

                    for (vals) |v| try writer.interface.print(" {d:20.14}", .{v});

                    try writer.interface.writeByte('\n');
                }

                try writer.interface.flush();
            }
        };
    }
};

/// Accumulates ensemble-averaged observables at every step for the requested output files.
fn History(comptime T: type) type {
    return struct {
        rows: [@typeInfo(Quantity).@"enum".field_names.len]?Matrix(T) = @splat(null),

        index: usize = 0,

        /// Allocates per-quantity history matrices for the requested output files.
        pub fn init(ndim: usize, nstate: usize, iters: usize, write: Write, gpa: Allocator) !@This() {
            var hist = @This(){};
            errdefer hist.deinit(gpa);

            inline for (comptime std.enums.values(Quantity)) |q| if (@field(write, @tagName(q)) != null) {
                hist.rows[@backingInt(q)] = try Matrix(T).init(iters, q.width(ndim, nstate), gpa);
            };

            return hist;
        }

        /// Deallocates history storage arrays.
        pub fn deinit(self: *@This(), gpa: Allocator) void {
            for (&self.rows) |*maybe| if (maybe.*) |*m| m.deinit(gpa);
        }

        /// Appends the current step's ensemble averages of every recorded quantity.
        pub fn append(self: *@This(), sim: SimulationState(T)) void {
            inline for (comptime std.enums.values(Quantity)) |q| if (self.rows[@backingInt(q)]) |m| {
                ensembleMean(T, sim, q, m.rowSlice(self.index));
            };

            self.index += 1;
        }

        /// Writes the accumulated history of dynamics observables to output files.
        pub fn writeFiles(self: *@This(), io: std.Io, atoms: []const i32, dt: f64, write: Write) !void {
            const end = dt * @as(T, @floatFromInt(self.index - 1));

            inline for (comptime std.enums.values(Quantity)) |q| if (@field(write, @tagName(q))) |path| {
                const rows = self.rows[@backingInt(q)].?.takeRows(self.index);

                if (q.isCartesian() and atoms.len > 0) {
                    try writeXyzTrajectory(T, io, path, atoms, rows, @floatCast(dt), if (q == .position) .position else .momentum);
                } else try writeMatrixGrid(T, io, path, rows, 0, end, false);
            };
        }
    };
}

/// Holds ensemble-averaged physical observables evaluated at a specific time step of dynamics.
fn Observables(comptime T: type) type {
    return struct {
        pos: ?Vector(T) = null,
        mom: ?Vector(T) = null,
        pop: ?Vector(T) = null,

        state_coef: ?Vector(T) = null,
        state_epot: ?Vector(T) = null,

        epot: ?T = null,
        ekin: ?T = null,
        temp: ?T = null,

        /// Computes the ensemble-averaged observables needed for logging or writing from the current simulation state.
        pub fn init(sim: SimulationState(T), write: Write, log: bool, has_thermo: bool, gpa: Allocator) !@This() {
            var obs = @This(){};
            errdefer obs.deinit(gpa);

            const ndim, const nstate, const etot = .{ sim.elpoten.ndim(), sim.elpoten.nstate(), write.total_energy != null };

            inline for (comptime std.enums.values(Quantity)) |q| if (comptime q.field()) |name| {
                const needed = switch (q) {
                    .temperature => (log and has_thermo) or write.temperature != null,
                    .state_coefficient => (log or write.state_coefficient != null) and sim.propag.coefs() != null,
                    .state_potential_energy => log or write.state_potential_energy != null,
                    .kinetic_energy, .potential_energy => log or etot or @field(write, @tagName(q)) != null,
                    else => log or @field(write, @tagName(q)) != null,
                };

                if (needed) {
                    var v = try Vector(T).init(q.width(ndim, nstate), gpa);

                    ensembleMean(T, sim, q, v.data);

                    if (comptime @FieldType(@This(), name) == ?T) {
                        defer v.deinit(gpa);

                        @field(obs, name) = v.at(0);
                    } else @field(obs, name) = v;
                }
            };

            return obs;
        }

        /// Deallocates arrays stored in the observables struct.
        pub fn deinit(self: *@This(), gpa: Allocator) void {
            inline for (.{ "pos", "mom", "pop", "state_coef", "state_epot" }) |name| {
                if (@field(self, name)) |*v| v.deinit(gpa);
            }
        }
    };
}

/// Numerical integrator for classical trajectories and surface hopping updates.
fn Propagator(comptime T: type) type {
    return struct {
        /// Trajectory propagation method utilizing adiabatic/diabatic surface hopping or mean-field Ehrenfest dynamics.
        pub const Namd = union(enum) {
            surface_hopping: SurfaceHopping(T),
            ehrenfest: Ehrenfest(T),
        };

        nonadia_dynamic: ?Namd = null,
        thermo: ?Thermostat(T) = null,

        nacv: Matrix(T),

        dt: T,

        /// Initializes the time propagator and optional surface hopping solver.
        pub fn init(opt: Options, ndim: usize, nstate: usize, gpa: Allocator) !@This() {
            const istate = opt.initial_conditions.state;

            var nacv = try Matrix(T).init(opt.trajectories, ndim * nstate * nstate, gpa);
            errdefer nacv.deinit(gpa);

            var nonadia_dynamic: ?Namd = null;

            if (opt.nonadiabatic) |naopt| if (naopt == .surface_hopping) {
                const sh_opt, const trajs = .{ naopt.surface_hopping, opt.trajectories };

                const sh = try SurfaceHopping(T).init(sh_opt, nstate, trajs, istate, opt.adiabatic, gpa);

                nonadia_dynamic = .{ .surface_hopping = sh };
            };

            if (opt.nonadiabatic) |naopt| if (naopt == .ehrenfest) {
                const eh = try Ehrenfest(T).init(naopt.ehrenfest, nstate, opt.trajectories, istate, opt.adiabatic, gpa);

                nonadia_dynamic = .{ .ehrenfest = eh };
            };

            const thermo = if (opt.thermostat) |topt| Thermostat(T).init(topt, @floatCast(opt.time_step)) else null;

            return .{ .dt = @floatCast(opt.time_step), .nonadia_dynamic = nonadia_dynamic, .thermo = thermo, .nacv = nacv };
        }

        /// Deallocates surface hopping resources.
        pub fn deinit(self: *@This(), gpa: Allocator) void {
            self.nacv.deinit(gpa);

            if (self.nonadia_dynamic) |*namd| switch (namd.*) {
                inline else => |*n| n.deinit(gpa),
            };
        }

        /// Returns the Ehrenfest mean-field coefficients that weight forces and populations, if Ehrenfest dynamics is active.
        pub fn ehrenfestCoefs(self: @This()) ?Matrix(Complex(T)) {
            return if (self.nonadia_dynamic) |n| (if (n == .ehrenfest) n.ehrenfest.prop.coefics else null) else null;
        }

        /// Returns true when trajectories carry a discrete active state that hops between surfaces.
        pub fn isSurfaceHopping(self: @This()) bool {
            return if (self.nonadia_dynamic) |n| n == .surface_hopping else false;
        }

        /// Returns electronic wavefunction coefficients for nonadiabatic dynamics if active.
        pub fn coefs(self: @This()) ?Matrix(Complex(T)) {
            if (self.nonadia_dynamic) |n| switch (n) {
                .surface_hopping => |sh| return sh.coefs(),
                .ehrenfest => |eh| return eh.coefs(),
            };

            return null;
        }

        /// Integrates equations of motion using the Velocity Verlet algorithm.
        pub fn step(self: *@This(), ens: *Ensemble(T), gb: *GradientBuffer(T), pot: *Potential(T), time: T) !void {
            if (self.thermo) |*thermo| {
                thermo.apply(&ens.p, ens.m, ens.ndof, 0.5);

                if (ens.rigid_free) _ = ens.projectRigidMotion();
            }

            for (0..ens.r.nrow()) |i| for (0..ens.r.ncol()) |j| {
                ens.p.ptr(i, j).* += 0.5 * ens.m[j] * ens.a.at(i, j) * self.dt;

                ens.r.ptr(i, j).* += (ens.p.at(i, j) / ens.m[j]) * self.dt;
            };

            try self.updateGradients(ens, gb, pot, time);

            if (self.nonadia_dynamic) |*n| if (n.* == .ehrenfest) {
                try n.ehrenfest.step(ens, gb.V, gb.W, gb.U, self.nacv, pot.isTd(), self.dt);
            };

            const coefics = self.ehrenfestCoefs();

            gb.setAccelerations(ens, pot.*, if (coefics) |*c| c else null);

            for (0..ens.r.nrow()) |i| for (0..ens.r.ncol()) |j| {
                ens.p.ptr(i, j).* += 0.5 * ens.m[j] * ens.a.at(i, j) * self.dt;
            };

            if (self.thermo) |*thermo| {
                thermo.apply(&ens.p, ens.m, ens.ndof, 0.5);

                if (ens.rigid_free) _ = ens.projectRigidMotion();
            }

            if (self.nonadia_dynamic) |*n| if (n.* == .surface_hopping) {
                if (try n.surface_hopping.hop(ens, gb.V, gb.W, gb.U, self.nacv, pot.isTd(), self.dt)) {
                    if (pot.* == .ab_initio) for (0..ens.s.length()) |i| {
                        const state = ens.s.at(i);

                        if (state != n.surface_hopping.targets[i]) try gb.updateAbInitioAfterHop(ens.r, pot, i, state);
                    };

                    gb.setAccelerations(ens, pot.*, null);
                }
            };
        }

        /// Evaluates forces and, when needed, derivative couplings in the basis selected by electronic propagation.
        fn updateGradients(self: *@This(), ens: *const Ensemble(T), gb: *GradientBuffer(T), pot: *Potential(T), time: T) !void {
            if (pot.* == .ab_initio) {
                const mean_field = if (self.nonadia_dynamic) |n| n == .ehrenfest else false;

                return gb.updateAbInitio(ens.r, pot, if (mean_field) null else ens.s.data, &self.nacv);
            }

            const electronic = self.electronicPropagator();

            try gb.evaluateModelPotential(ens.r, pot.*, time);

            if (gb.adia) if (electronic) |el| el.alignBasis(&gb.U, pot.nstate());

            try gb.evaluateModelGradients(ens.r, pot.*, time);

            const uses_nacv = if (electronic) |el| el.coupling != null and el.coupling.? == .nacv else false;

            if (gb.adia and (uses_nacv or self.isSurfaceHopping())) buildModelNacvs(T, &self.nacv, gb.grad_H, gb.W);
        }

        /// Retrieves the electronic amplitude propagator that owns the wavefunction basis history.
        fn electronicPropagator(self: *@This()) ?*ElectronicPropagator(T) {
            const n = if (self.nonadia_dynamic) |*n| n else return null;

            return switch (n.*) {
                .ehrenfest => |*eh| &eh.prop,
                .surface_hopping => |*sh| switch (sh.method) {
                    .fewest_switches => |*fs| &fs.prop,
                    .landau_zener => null,
                },
            };
        }
    };
}

/// Bundles the active ensemble, potential, propagator, and gradient buffers.
fn SimulationState(comptime T: type) type {
    return struct {
        ensemble: Ensemble(T),
        gb: GradientBuffer(T),
        elpoten: Potential(T),
        propag: Propagator(T),

        scratch: Vector(T),

        /// Deallocates all resources held within the simulation state.
        pub fn deinit(self: *@This(), gpa: Allocator) void {
            inline for (@typeInfo(@This()).@"struct".field_names) |name| {
                @field(self, name).deinit(gpa);
            }
        }
    };
}

/// Bundles the simulation options, state, and logging flag for the solver.
fn SolveContext(comptime T: type) type {
    return struct { opt: Options, sim: *SimulationState(T), log: bool };
}

/// Runs the classical dynamics simulation and returns the accumulated observables.
pub fn run(comptime T: type, io: std.Io, input: Options, log: bool, gpa: Allocator) !Result(T) {
    try validation.checkInvalidInput(input);

    const opt = resolveSeeds(io, input);

    var timer = std.Io.Timestamp.now(io, .real);

    var sim = try init(T, io, opt, log, gpa);
    defer sim.deinit(gpa);

    if (log) try printf(io, "\nCLASSICAL DYNAMICS INIT: {f}\n", .{timer.untilNow(io, .real)});

    var obs = try solve(T, io, .{ .opt = opt, .sim = &sim, .log = log }, gpa);
    errdefer obs.deinit(gpa);

    if (log) {
        try printFinalPopulations(T, io, obs, opt);
    }

    var position = try sim.ensemble.r.clone(gpa);
    errdefer position.deinit(gpa);

    var momentum = try sim.ensemble.p.clone(gpa);
    errdefer momentum.deinit(gpa);

    return .{ .observables = obs, .position = position, .momentum = momentum, .states = try sim.ensemble.s.clone(gpa) };
}

/// Verifies that user-supplied mass and phase space vectors match the coordinate dimension of the potential.
fn checkDimensions(opt: Options, ndim: usize) !void {
    const ic = opt.initial_conditions;

    const gamma: ?[]const f64 = if (ic.distribution) |dist| switch (dist) {
        .wigner => |wig| wig.gamma,
        else => null,
    } else null;

    inline for (.{ opt.mass, ic.position, ic.momentum, gamma }) |maybe| if (maybe) |vec| if (vec.len != ndim) {
        std.log.err("INPUT VECTOR OF LENGTH {d} DOES NOT MATCH THE {d} DIMENSIONS OF THE POTENTIAL", .{ vec.len, ndim });

        return error.InvalidInput;
    };
}

/// Replaces every zero pseudorandom seed (sampling, Langevin thermostat, surface hopping) with a seed taken from the wall clock.
fn resolveSeeds(io: std.Io, opt: Options) Options {
    var resolved = opt;

    resolved.initial_conditions.seed = resolveSeed(io, opt.initial_conditions.seed);

    if (resolved.thermostat) |*thermo| if (thermo.* == .langevin) {
        thermo.langevin.seed = resolveSeed(io, thermo.langevin.seed);
    };

    if (resolved.nonadiabatic) |*na| if (na.* == .surface_hopping) switch (na.surface_hopping) {
        inline else => |*sh| sh.seed = resolveSeed(io, sh.seed),
    };

    return resolved;
}

/// Initializes the simulation state, potential, and initial ensemble.
fn init(comptime T: type, io: std.Io, opt: Options, log: bool, gpa: Allocator) !SimulationState(T) {
    var pot = try Potential(T).init(io, opt.potential, gpa);
    errdefer pot.deinit(gpa);

    if (pot == .ab_initio) pot.ab_initio.spin_check = opt.nonadiabatic != null;

    if (opt.initial_conditions.state >= pot.nstate()) {
        std.log.err("REQUESTED ELECTRONIC STATE EXCEEDS NUMBER OF AVAILABLE STATES", .{});

        return error.InvalidInput;
    }

    try checkDimensions(opt, pot.ndim());

    const mass = try gpa.alloc(T, pot.ndim());
    defer gpa.free(mass);

    switch (pot) {
        .ab_initio => |ab| for (0..ab.msys.atoms.len) |i| {
            const m_au = try getMass(T, ab.msys.atoms[i]) * AMU2AU;

            mass[i * 3 + 0] = m_au;
            mass[i * 3 + 1] = m_au;
            mass[i * 3 + 2] = m_au;
        },

        inline else => for (opt.mass.?, 0..) |m, i| {
            mass[i] = @floatCast(m);
        },
    }

    var ensemble = try Ensemble(T).init(pot.ndim(), opt.trajectories, mass, gpa);
    errdefer ensemble.deinit(gpa);

    var gb = try GradientBuffer(T).init(pot.ndim(), pot.nstate(), opt.trajectories, opt.adiabatic, gpa);
    errdefer gb.deinit(gpa);

    var prop = try Propagator(T).init(opt, pot.ndim(), pot.nstate(), gpa);
    errdefer prop.deinit(gpa);

    const default_pos = switch (pot) {
        .ab_initio => |ab| ab.msys.coors,

        inline else => null,
    };

    const is_ab_initio_wigner = if (opt.initial_conditions.distribution) |dist| switch (dist) {
        .wigner => |wig| wig.method != null or opt.potential == .ab_initio,
        inline else => false,
    } else false;

    if (is_ab_initio_wigner) {
        try sampleWignerAbInitio(T, io, &ensemble, opt, pot.ab_initio.msys.atoms, log, gpa);
    }

    if (!is_ab_initio_wigner) {
        ensemble.sampleGaussian(opt.initial_conditions, default_pos);
    }

    if (pot == .ab_initio) {
        ensemble.removeRigidMotion();

        const temp = if (opt.initial_conditions.distribution) |dist| switch (dist) {
            .maxwell_boltzmann => |mb| mb.temperature,
            inline else => null,
        } else null;

        if (temp) |t_val| {
            ensemble.rescaleTemperature(@floatCast(t_val));
        }
    }

    try prop.updateGradients(&ensemble, &gb, &pot, 0);

    if (prop.nonadia_dynamic) |*n| if (n.* == .surface_hopping) {
        n.surface_hopping.update(if (opt.adiabatic) gb.W else gb.V, gb.U);
    };

    if (prop.nonadia_dynamic) |*n| if (n.* == .ehrenfest) {
        n.ehrenfest.update(if (opt.adiabatic) gb.W else gb.V, gb.U);
    };

    const coefs = if (prop.nonadia_dynamic) |*n| (if (n.* == .ehrenfest) &n.ehrenfest.prop.coefics else null) else null;

    gb.setAccelerations(&ensemble, pot, coefs);

    const scratch = try Vector(T).init(@max(pot.ndim(), pot.nstate()), gpa);

    return .{ .ensemble = ensemble, .elpoten = pot, .propag = prop, .gb = gb, .scratch = scratch };
}

/// Prints the final population fractions of electronic states to stdout.
fn printFinalPopulations(comptime T: type, io: std.Io, obs: Observables(T), opt: Options) !void {
    if (opt.nonadiabatic == null) return;

    if (obs.pop) |pop| {
        if (pop.length() <= 1) return;

        try printf(io, "\n", .{});

        const na = opt.nonadiabatic.?;

        const is_fssh = na == .surface_hopping and na.surface_hopping == .fewest_switches;

        for (0..pop.length()) |i| {
            if (is_fssh and obs.state_coef != null) {
                const fmt = "FINAL POPULATION OF ELECTRONIC STATE {d:02}: {d:.8} (COEF: {d:.8})\n";

                try printf(io, fmt, .{ i, pop.at(i), obs.state_coef.?.at(i) });
            }

            if (!is_fssh or obs.state_coef == null) {
                try printf(io, "FINAL POPULATION OF ELECTRONIC STATE {d:02}: {d:.8}\n", .{ i, pop.at(i) });
            }
        }
    }
}

/// Prints the column headers for the real-time dynamics logging output.
fn printHeader(io: std.Io, ndim: usize, nstate: usize, has_thermo: bool) !void {
    try printf(io, "\nREAL-TIME PROPAGATION", .{});

    const col_width = @as(usize, 12) * @min(ndim, @as(usize, 3)) + (if (ndim > 3) @as(usize, 5) else @as(usize, 0));

    const pop_width = @as(usize, 11) * @min(nstate, @as(usize, 3)) + (if (nstate > 3) @as(usize, 5) else @as(usize, 0));

    const fmt = "\n{[0]s:8} {[1]s:12} {[2]s:12} {[3]s:12} {[4]s}{[5]s:[6]} {[7]s:[8]} {[9]s:[10]} {[11]s:4}\n";

    const tuple = .{
        "ITER",

        "EKIN (Eh)",
        "EPOT (Eh)",
        "ETOT (Eh)",

        if (has_thermo) "TEMP (K)     " else "",

        "POS (a0)",

        col_width,

        "MOM (hb/a0)",

        col_width,

        "POP (-)",

        pop_width,

        "TIME",
    };

    try printf(io, fmt, tuple);
}

/// Prints the current iteration step's physical observables and elapsed time.
fn printIteration(comptime T: type, io: std.Io, obs: Observables(T), i: usize, has_thermo: bool, timer: *std.Io.Timestamp) !void {
    const ekin, const epot = .{ obs.ekin orelse std.math.nan(T), obs.epot orelse std.math.nan(T) };

    try printf(io, "{d:8} {d:12.6} {d:12.6} {d:12.6} ", .{ i, ekin, epot, ekin + epot });

    if (has_thermo) if (obs.temp) |temp| try printf(io, "{d:12.2} ", .{temp});

    inline for (.{ obs.pos, obs.mom, obs.pop }, .{ 10, 10, 9 }) |maybe, width| if (maybe) |v| {
        try printBracketed(T, io, v.data, width, 3);
    };

    try printf(io, "{f}\n", .{timer.untilNow(io, .real)});

    timer.* = std.Io.Timestamp.now(io, .real);
}

/// Propagates the classical equations of motion over the specified number of time steps.
fn solve(comptime T: type, io: std.Io, ctx: SolveContext(T), gpa: Allocator) !Observables(T) {
    const ndim, const nstate, const has_thermo = .{ ctx.sim.elpoten.ndim(), ctx.sim.elpoten.nstate(), ctx.opt.thermostat != null };

    if (ctx.log) try printHeader(io, ndim, nstate, has_thermo);

    const atoms: []const i32 = switch (ctx.sim.elpoten) {
        .ab_initio => |ab| ab.msys.atoms,
        inline else => &.{},
    };

    const iters = ctx.opt.iterations + 1;

    var stream_writer = try StreamWriter.init(io, ctx.opt.stream, atoms, ndim, ctx.sim.ensemble.r.nrow(), iters, nstate, gpa);
    defer stream_writer.deinit(io, gpa);

    var hist = try History(T).init(ndim, nstate, iters, ctx.opt.write, gpa);
    defer hist.deinit(gpa);

    var timer = std.Io.Timestamp.now(io, .real);

    for (0..iters) |i| {
        const time = @as(T, @floatFromInt(i)) * ctx.opt.time_step;

        if (i > 0) try ctx.sim.propag.step(&ctx.sim.ensemble, &ctx.sim.gb, &ctx.sim.elpoten, time);

        try stream_writer.write(T, io, ctx.sim.*, atoms, time);

        hist.append(ctx.sim.*);

        if (ctx.log and ((i % ctx.opt.log_interval == 0) or (i == ctx.opt.iterations))) {
            var obs = try Observables(T).init(ctx.sim.*, .{}, true, has_thermo, gpa);
            defer obs.deinit(gpa);

            try printIteration(T, io, obs, i, has_thermo, &timer);
        }
    }

    try hist.writeFiles(io, atoms, ctx.opt.time_step, ctx.opt.write);

    return try Observables(T).init(ctx.sim.*, ctx.opt.write, true, has_thermo, gpa);
}

/// Averages the per-trajectory values of an observable over the ensemble.
fn ensembleMean(comptime T: type, sim: SimulationState(T), q: Quantity, out: []T) void {
    const ntraj, const vals = .{ sim.ensemble.r.nrow(), sim.scratch.data[0..out.len] };

    @memset(out, 0);

    for (0..ntraj) |k| {
        trajectoryValues(T, sim, q, k, vals);

        for (out, vals) |*o, v| o.* += v / @as(T, @floatFromInt(ntraj));
    }
}

/// Evaluates the values of an observable for a single trajectory k, using Ehrenfest coefficients when they are active.
fn trajectoryValues(comptime T: type, sim: SimulationState(T), q: Quantity, k: usize, out: []T) void {
    const ens, const gb, const n = .{ sim.ensemble, sim.gb, sim.elpoten.nstate() };

    const coefs, const s = .{ sim.propag.ehrenfestCoefs(), ens.s.at(k) };

    switch (q) {
        .position => @memcpy(out, ens.r.rowSlice(k)),
        .momentum => @memcpy(out, ens.p.rowSlice(k)),
        .population => for (out, 0..) |*o, m| {
            o.* = if (coefs) |c| c.at(k, m).squaredMagnitude() else if (m == s) 1 else 0;
        },
        .state_coefficient => for (out, 0..) |*o, m| {
            o.* = if (sim.propag.coefs()) |c| c.at(k, m).squaredMagnitude() else 0;
        },
        .state_potential_energy => for (out, 0..) |*o, m| {
            o.* = if (gb.adia) gb.W.at(k, m) else gb.V.at(k, m * n + m);
        },
        .kinetic_energy, .temperature, .total_energy, .potential_energy => {
            const ekin = ens.kineticEnergy(k);

            var epot: T = 0;

            if (coefs) |c| for (0..n) |l| for (0..n) |m| {
                const rho = c.at(k, l).conjugate().mul(c.at(k, m)).re;

                if (gb.adia and l == m) epot += rho * gb.W.at(k, l);

                if (!gb.adia) epot += rho * gb.V.at(k, l * n + m);
            };

            if (coefs == null) epot = if (gb.adia) gb.W.at(k, s) else gb.V.at(k, s * n + s);

            const ndof = @as(T, @floatFromInt(ens.ndof));

            out[0] = switch (q) {
                .kinetic_energy => ekin,
                .potential_energy => epot,
                .total_energy => ekin + epot,
                else => if (ens.ndof == 0) 0 else 2 * ekin / ndof * AU2K,
            };
        },
    }
}
