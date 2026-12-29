//! Grid-based quantum dynamics propagation of molecular wavefunctions on coupled potential energy surfaces.

const std = @import("std");

const Allocator = std.mem.Allocator;
const Complex = std.math.Complex;

const Observables = @import("quantum_observables.zig").Observables;
const PartialWaveContext = @import("partial_wave.zig").PartialWaveContext;
const PartialWaveOptions = @import("partial_wave.zig").PartialWaveOptions;
const Propagator = @import("split_operator.zig").SplitOperator;
const FluxAnalysis = @import("flux_analysis.zig").FluxAnalysis;
const Grid = @import("spatial_grid.zig").Grid;
const Hamiltonian = @import("wavepacket.zig").Hamiltonian;
const InitialConditions = @import("wavepacket.zig").InitialConditions;
const Matrix = @import("tensor.zig").Matrix;
const Potential = @import("potential.zig").Potential;
const PotentialOptions = @import("potential.zig").Options;
const Vector = @import("tensor.zig").Vector;
const Wavefunction = @import("wavepacket.zig").Wavefunction;

const checkInvalidInput = @import("validation.zig").checkInvalidInput;
const computeSpectrum = @import("spectral_analysis.zig").computeSpectrum;
const estimateMaxJ = @import("partial_wave.zig").estimateMaxJ;
const geru = @import("linear_algebra.zig").geru;
const printBracketed = @import("read_write.zig").printBracketed;
const printf = @import("read_write.zig").printf;
const resolveThreads = @import("threading.zig").resolveThreads;
const seededPrng = @import("random.zig").seededPrng;
const suffixPath = @import("read_write.zig").suffixPath;
const writeMatrixHjoin = @import("read_write.zig").writeMatrixHjoin;
const writeMatrixGrid = @import("read_write.zig").writeMatrixGrid;

/// Norm of the reproducible noise, relative to the normalized packet, that supplies every symmetry sector and channel in ITP.
const ITP_SEED = 1e-3;

/// Configuration options for split-operator quantum dynamics wavepacket propagation on a grid.
pub const Options = struct {
    absorbing_potential: ?AbsorbingPotential = null,
    adiabatic: bool = false,
    flux_analysis: ?FluxAnalysisOptions = null,
    grid: GridOptions,
    imaginary: ?Imaginary = null,
    initial_conditions: InitialConditions,
    iterations: u32,
    j_quantum_number: u32 = 0,
    log_interval: u32 = 1,
    mass: []const f64,
    memory: Memory = .{},
    partial_waves: ?PartialWaveOptions = null,
    potential: PotentialOptions,
    rotational_coupling: bool = false,
    spectrum: ?SpectrumOptions = null,
    time_step: f64,
    write: Write = .{},
};

/// Quantum flux analysis settings for computing energy-resolved transmission cross sections.
const FluxAnalysisOptions = struct {
    asymptotic_offset: f64 = 0,
    e_max: f64,
    e_min: f64,
    flux_bounds: []const [2]f64,
    logarithmic: bool = false,
    npoint: usize,
    write: FluxAnalysisWrite = .{},
};

/// Coordinate grid bounds and point discretization for wavefunction representation.
const GridOptions = struct {
    bounds: []const [2]f64,
    cylindrical: bool = false,
    npoint: u32,
};

/// Spectral analysis parameters for Fourier transforming wavefunction autocorrelation functions.
const SpectrumOptions = struct {
    padding: u32 = 0,
    threshold: f64 = 1e-6,
    write: SpectrumWrite = .{},
};

/// Final observables and diabatic wavefunctions of every state and the autocorrelation function, spectrum, and cross sections if requested.
pub fn Result(comptime T: type) type {
    return struct {
        observables: std.ArrayList(Observables(T)),

        wavefunctions: std.ArrayList(Matrix(Complex(T))) = .empty,

        acf: ?Vector(Complex(T)) = null,

        spectrum: ?Vector(T) = null,

        cross_section: ?Matrix(T) = null,

        /// Deallocates memory associated with the quantum dynamics results.
        pub fn deinit(self: *@This(), gpa: Allocator) void {
            for (0..self.observables.items.len) |i| {
                self.observables.items[i].deinit(gpa);
            }

            self.observables.deinit(gpa);

            for (self.wavefunctions.items) |*W| W.deinit(gpa);

            self.wavefunctions.deinit(gpa);

            if (self.acf) |*acf| acf.deinit(gpa);

            if (self.spectrum) |*spectrum| spectrum.deinit(gpa);

            if (self.cross_section) |*cs| {
                cs.deinit(gpa);
            }
        }
    };
}

/// Negative imaginary potential parameters for absorbing outgoing boundary wavepackets.
const AbsorbingPotential = struct {
    bounds: []const [2]f64,
    exponent: f64 = 0.001,
    stop_norm: ?f64 = null,
    track_population: bool = false,
};

/// Output file paths for recording reaction flux cross sections.
const FluxAnalysisWrite = struct {
    cross_section: ?[]const u8 = null,
};

/// Settings for imaginary-time eigenstate propagation and its Hamiltonian residual tolerance in Eh.
const Imaginary = struct {
    nstate: u32 = 1,
    tolerance: f64 = 1e-3,
};

/// Memory caching toggles for grid coordinates, potential surfaces, and propagators.
const Memory = struct {
    grid: bool = true,
    potential: bool = true,
    propagator: bool = true,
};

/// Output file paths for recording autocorrelation functions and absorption spectra.
const SpectrumWrite = struct {
    acf: ?[]const u8 = null,
    spectrum: ?[]const u8 = null,
};

/// File paths for exporting time-dependent wavefunctions and expectation values to disk.
const Write = struct {
    acf: ?[]const u8 = null,
    kinetic_energy: ?[]const u8 = null,
    momentum: ?[]const u8 = null,
    norm: ?[]const u8 = null,
    population: ?[]const u8 = null,
    position: ?[]const u8 = null,
    potential_energy: ?[]const u8 = null,
    total_energy: ?[]const u8 = null,
    wavefunction: ?[]const u8 = null,
};

/// Accumulates time-dependent wavefunctions, autocorrelation functions, and expectation values.
fn History(comptime T: type) type {
    return struct {
        acf: ?Vector(Complex(T)) = null,

        pos: ?Matrix(T) = null,
        mom: ?Matrix(T) = null,
        pop: ?Matrix(T) = null,

        epot: ?Matrix(T) = null,
        ekin: ?Matrix(T) = null,
        etot: ?Matrix(T) = null,
        norm: ?Matrix(T) = null,

        wfn: ?Matrix(T) = null,

        flux_acc: ?Matrix(Complex(T)) = null,
        flux_phs: ?Vector(Complex(T)) = null,

        e_thrs: T = 0,

        index: usize = 0,

        /// Allocates memory for wavefunctions and observables history arrays.
        pub fn init(ndim: usize, nstate: usize, npoint: usize, iters: usize, write: Write, spectrum: bool, opt: Options, gpa: Allocator) !@This() {
            var hist = @This(){};
            errdefer hist.deinit(gpa);

            var store_ekin, var store_epot = .{ write.kinetic_energy != null, write.potential_energy != null };

            const store_wfn = write.wavefunction != null;

            store_epot = store_epot or write.total_energy != null;
            store_ekin = store_ekin or write.total_energy != null;

            const store_etot = write.total_energy != null;

            const wfn_nrow = try std.math.powi(usize, npoint, ndim);

            if (write.position != null) hist.pos = try Matrix(T).init(iters, ndim, gpa);
            if (write.momentum != null) hist.mom = try Matrix(T).init(iters, ndim, gpa);

            if (write.population != null) {
                hist.pop = try Matrix(T).init(iters, nstate, gpa);
            }

            if (write.norm != null) {
                hist.norm = try Matrix(T).init(iters, 1, gpa);
            }

            if (store_wfn) {
                hist.wfn = try Matrix(T).init(wfn_nrow, 2 * nstate * iters, gpa);
            }

            if (store_etot) hist.etot = try Matrix(T).init(iters, 1, gpa);
            if (store_ekin) hist.ekin = try Matrix(T).init(iters, 1, gpa);
            if (store_epot) hist.epot = try Matrix(T).init(iters, 1, gpa);

            if (spectrum) {
                hist.acf = try Vector(Complex(T)).init(iters, gpa);
            }

            if (opt.flux_analysis) |flux_opt| {
                const n = flux_opt.npoint;

                hist.flux_acc = try Matrix(Complex(T)).initZero(n * nstate, wfn_nrow, gpa);

                hist.flux_phs = try Vector(Complex(T)).init(n, gpa);
            }

            return hist;
        }

        /// Deallocates the wavefunction and observable history matrices.
        pub fn deinit(self: *@This(), gpa: Allocator) void {
            if (self.acf) |*acf| acf.deinit(gpa);
            if (self.pos) |*pos| pos.deinit(gpa);
            if (self.mom) |*mom| mom.deinit(gpa);
            if (self.pop) |*pop| pop.deinit(gpa);

            if (self.epot) |*epot| epot.deinit(gpa);
            if (self.ekin) |*ekin| ekin.deinit(gpa);
            if (self.etot) |*etot| etot.deinit(gpa);
            if (self.norm) |*norm| norm.deinit(gpa);

            if (self.wfn) |*wfn| wfn.deinit(gpa);

            if (self.flux_acc) |*flux_acc| flux_acc.deinit(gpa);
            if (self.flux_phs) |*flux_phs| flux_phs.deinit(gpa);
        }

        /// Appends the current wavefunction and observables to the propagation history.
        pub fn append(self: *@This(), wfn: Wavefunction(T), obs: Observables(T)) void {
            const step_idx = self.index;

            if (self.wfn) |*storage| for (0..wfn.W.ncol()) |j| for (0..wfn.W.nrow()) |i| {
                storage.ptr(j, 2 * (step_idx * wfn.W.nrow() + i) + 0).* = wfn.W.at(i, j).re;
                storage.ptr(j, 2 * (step_idx * wfn.W.nrow() + i) + 1).* = wfn.W.at(i, j).im;
            };

            if (self.pos) |*pos| if (obs.pos) |v| {
                for (0..v.length()) |j| pos.ptr(step_idx, j).* = v.at(j);
            };

            if (self.mom) |*mom| if (obs.mom) |v| {
                for (0..v.length()) |j| mom.ptr(step_idx, j).* = v.at(j);
            };

            if (self.pop) |*pop| if (obs.pop) |v| {
                for (0..v.length()) |j| pop.ptr(step_idx, j).* = v.at(j);
            };

            if (self.epot) |*epot| {
                if (obs.epot) |v| epot.ptr(step_idx, 0).* = v;
            }

            if (self.ekin) |*ekin| {
                if (obs.ekin) |v| ekin.ptr(step_idx, 0).* = v;
            }

            if (self.norm) |*norm| {
                if (obs.norm) |v| norm.ptr(step_idx, 0).* = v;
            }

            if (self.etot) |*etot| {
                etot.ptr(step_idx, 0).* = obs.etot.?;
            }

            if (self.acf) |*acf| {
                acf.ptr(step_idx).* = obs.acf.?;
            }

            self.index += 1;
        }

        /// Adds the diabatic wavefunction weighted by exp(iEt) to the energy-resolved flux accumulator, called before append.
        pub fn appendFlux(self: *@This(), wfn: Wavefunction(T), opt: Options) void {
            const accum, const phases = .{ self.flux_acc orelse return, self.flux_phs.? };

            const t = @as(T, @floatFromInt(self.index)) * opt.time_step;

            for (0..phases.length()) |ei| {
                const E = FluxAnalysis(T).getCollisionEnergy(opt.flux_analysis.?, ei) + self.e_thrs;

                phases.data[ei] = Complex(T).init(std.math.cos(E * t), std.math.sin(E * t));
            }

            for (0..wfn.W.nrow()) |f| {
                var a_mat = accum.sliceRows(f * phases.length(), phases.length());

                geru(Complex(T), &a_mat, phases, wfn.W.row(f), Complex(T).init(1, 0));
            }
        }

        /// Writes the accumulated history and spectra to output files and returns the autocorrelation, spectrum, and cross section.
        pub fn writeFiles(self: *@This(), io: std.Io, grid: Grid(T), opt: Options, ham: Hamiltonian(T), pot: Potential(T), gpa: Allocator) !Result(T) {
            var result: Result(T) = .{ .observables = .empty };
            errdefer result.deinit(gpa);

            const dt, const end = .{ opt.time_step, opt.time_step * @as(T, @floatFromInt(self.index - 1)) };

            if (opt.write.acf) |path| {
                try writeMatrixGrid(Complex(T), io, path, self.acf.?.slice(0, self.index).asMatrix(), 0, end, false);
            }

            const fields = .{ "position", "momentum", "population", "potential_energy", "kinetic_energy", "norm", "total_energy" };

            inline for (fields, .{ "pos", "mom", "pop", "epot", "ekin", "norm", "etot" }) |name, hist_name| {
                if (@field(opt.write, name)) |path| {
                    try writeMatrixGrid(T, io, path, @field(self, hist_name).?.takeRows(self.index), 0, end, false);
                }
            }

            if (opt.write.wavefunction) |path| {
                if (grid.r) |r| {
                    try writeMatrixHjoin(T, io, path, r, self.wfn.?, 2 * pot.nstate() * self.index);
                }

                if (grid.r == null) {
                    var temp_r = try Matrix(T).init(grid.nrow(), grid.ncol(), gpa);
                    defer temp_r.deinit(gpa);

                    for (0..grid.nrow()) |i| for (0..grid.ncol()) |j| {
                        temp_r.ptr(i, j).* = grid.getR(i, j);
                    };

                    try writeMatrixHjoin(T, io, path, temp_r, self.wfn.?, 2 * pot.nstate() * self.index);
                }
            }

            if (self.acf) |acf| result.acf = try acf.slice(0, self.index).clone(gpa);

            if (opt.spectrum) |spec| {
                const rows = self.acf.?.slice(0, self.index);

                var acfpd, var sigma = try computeSpectrum(T, rows, dt, spec.padding, spec.threshold, gpa);

                defer acfpd.deinit(gpa);

                errdefer sigma.deinit(gpa);

                if (spec.write.acf) |path| {
                    const acf_end = dt * @as(T, @floatFromInt(acfpd.length() - 1));

                    try writeMatrixGrid(Complex(T), io, path, acfpd.asMatrix(), 0, acf_end, false);
                }

                if (spec.write.spectrum) |path| {
                    const nyquist, const nt = .{ std.math.pi / dt, @as(T, @floatFromInt(sigma.length())) };

                    try writeMatrixGrid(T, io, path, sigma.asMatrix(), -nyquist, nyquist * (nt - 2) / nt, false);
                }

                result.spectrum = sigma;
            }

            if (opt.flux_analysis) |flux_opt| {
                var fa = try FluxAnalysis(T).init(opt, gpa);
                defer fa.deinit(gpa);

                var rotation = if (opt.adiabatic) try adiabaticRotation(T, grid, ham, pot, gpa) else null;
                defer if (rotation) |*u| u.deinit(gpa);

                var sigma = try fa.run(grid, self.flux_acc.?, pot.nstate(), rotation, gpa);
                errdefer sigma.deinit(gpa);

                if (flux_opt.write.cross_section) |path| {
                    const e_min: T, const e_max: T = .{ @floatCast(flux_opt.e_min), @floatCast(flux_opt.e_max) };

                    try writeMatrixGrid(T, io, path, sigma, e_min, e_max, flux_opt.logarithmic);
                }

                result.cross_section = sigma;
            }

            return result;
        }
    };
}

/// Worker routine wrapper for concurrent partial wavepacket propagation tasks.
fn PartialWaveWorker(comptime T: type) type {
    return struct {
        /// Executes partial wave propagation worker thread.
        pub fn run(ctx: *PartialWaveContext(T), io: std.Io, opt: Options, log: bool, gpa: Allocator, thread_sigma: *Matrix(T)) void {
            ctx.worker(io, opt, log, gpa, thread_sigma, init, solve);
        }
    };
}

/// Bundles the grids, Hamiltonian, wavefunction, propagator, and boundaries for simulation.
fn SimulationState(comptime T: type) type {
    return struct {
        wfn_kpgrids: Grid(T),
        hams: Hamiltonian(T),
        epoten: Potential(T),
        wfn: Wavefunction(T),
        propg: Propagator(T),
        pop_apabs: Vector(T),

        orthw: std.ArrayList(Wavefunction(T)),

        /// Deallocates all resources held in the quantum simulation state.
        pub fn deinit(self: *@This(), gpa: Allocator) void {
            for (0..self.orthw.items.len) |i| self.orthw.items[i].deinit(gpa);

            inline for (@typeInfo(@This()).@"struct".field_names) |name| {
                @field(self, name).deinit(gpa);
            }
        }
    };
}

/// Bundles simulation options, state, target eigenvalue index, and logging flags.
fn SolveContext(comptime T: type) type {
    return struct { opt: Options, sim: *SimulationState(T), eigs: usize, log: bool };
}

/// Executes the grid-based split-operator wavepacket propagation simulation.
pub fn run(comptime T: type, io: std.Io, opt: Options, log: bool, gpa: Allocator) !Result(T) {
    try checkInvalidInput(opt);

    if (opt.partial_waves != null) {
        return try runPartialWaves(T, io, opt, log, gpa);
    }

    var result: Result(T) = .{ .observables = .empty };
    errdefer result.deinit(gpa);

    if (log) try printf(io, "\nQUANTUM DYNAMICS INIT: ", .{});

    var timer = std.Io.Timestamp.now(io, .real);

    var sim = try init(T, io, opt, gpa);
    defer sim.deinit(gpa);

    if (log) try printf(io, "{f}\n", .{timer.untilNow(io, .real)});

    const nroots = if (opt.imaginary) |imag| imag.nstate else 1;

    for (0..nroots) |i| {
        var paths = std.heap.ArenaAllocator.init(gpa);
        defer paths.deinit();

        var root_opt = opt;

        if (nroots > 1) inline for (@typeInfo(Write).@"struct".field_names) |field| {
            if (@field(opt.write, field)) |path| {
                @field(root_opt.write, field) = try suffixPath(paths.allocator(), path, "{d:0>2}", .{i});
            }
        };

        var res = try solve(T, io, .{ .opt = root_opt, .sim = &sim, .eigs = i, .log = log }, gpa);
        errdefer res.deinit(gpa);

        if (i + 1 < nroots) {
            var cloned = try sim.wfn.clone(gpa);
            errdefer cloned.deinit(gpa);

            try sim.orthw.append(gpa, cloned);
        }

        var obs = res.observables.swapRemove(0);
        errdefer obs.deinit(gpa);

        res.observables.deinit(gpa);

        res.observables = .empty;

        inline for (.{ "acf", "spectrum", "cross_section" }) |field| if (@field(res, field)) |value| {
            if (@field(result, field)) |*old| old.deinit(gpa);

            @field(result, field), @field(res, field) = .{ value, null };
        };

        try result.wavefunctions.ensureUnusedCapacity(gpa, 1);

        result.wavefunctions.appendAssumeCapacity(try sim.wfn.W.clone(gpa));

        try result.observables.append(gpa, obs);

        if (log) {
            try printFinalPopulations(T, io, obs);
        }
    }

    if (log) try printFinalEnergies(T, io, result.observables);

    return result;
}

/// Collects the local potential eigenvectors U of every grid point, one row of nstate^2 entries per point, for adiabatic flux.
fn adiabaticRotation(comptime T: type, grid: Grid(T), ham: Hamiltonian(T), pot: Potential(T), gpa: Allocator) !Matrix(T) {
    var U = try Matrix(T).init(grid.nrow(), pot.nstate() * pot.nstate(), gpa);
    errdefer U.deinit(gpa);

    for (0..grid.nrow()) |j| {
        _, const u = try ham.getEigensystem(grid, pot, 0, j);

        @memcpy(U.rowSlice(j), u);
    }

    return U;
}

/// Initializes the grid, wavefunction, Hamiltonian, and Fourier plans.
fn init(comptime T: type, io: std.Io, opt: Options, gpa: Allocator) !SimulationState(T) {
    var pot = try Potential(T).init(io, opt.potential, gpa);
    errdefer pot.deinit(gpa);

    if (opt.initial_conditions.state >= pot.nstate()) {
        std.log.err("REQUESTED ELECTRONIC STATE EXCEEDS NUMBER OF AVAILABLE STATES", .{});

        return error.InvalidInput;
    }

    if (pot.ndim() != opt.grid.bounds.len) {
        std.log.err("POTENTIAL DIMENSION {d} DOES NOT MATCH THE {d} DIMENSIONS OF THE GRID", .{ pot.ndim(), opt.grid.bounds.len });

        return error.InvalidInput;
    }

    const dt = if (opt.imaginary) |_| Complex(T).init(0, -opt.time_step) else Complex(T).init(opt.time_step, 0);

    var grid = try Grid(T).init(opt.grid.bounds, opt.grid.npoint, opt.grid.cylindrical, !opt.memory.grid, gpa);
    errdefer grid.deinit(gpa);

    var wfn = try Wavefunction(T).init(pot.ndim(), pot.nstate(), opt.grid.npoint, gpa);
    errdefer wfn.deinit(gpa);

    const mass = try gpa.alloc(T, opt.mass.len);
    defer gpa.free(mass);

    for (opt.mass, 0..) |m, i| {
        mass[i] = @floatCast(m);
    }

    var ham = try Hamiltonian(T).init(grid, pot, mass, opt.j_quantum_number, opt.rotational_coupling, !opt.memory.potential, gpa);
    errdefer ham.deinit(gpa);

    var prop = try Propagator(T).init(grid, ham, pot, opt.absorbing_potential, dt, !opt.memory.propagator, gpa);
    errdefer prop.deinit(gpa);

    var pop_apabs = try Vector(T).initZero(pot.nstate(), gpa);
    errdefer pop_apabs.deinit(gpa);

    return .{
        .epoten = pot,
        .propg = prop,
        .wfn = wfn,
        .wfn_kpgrids = grid,
        .hams = ham,
        .pop_apabs = pop_apabs,
        .orthw = .empty,
    };
}

/// Returns the flat index of the grid point nearest to a position, with the last axis varying fastest as in the grid layout.
fn nearestGridPoint(comptime T: type, grid: Grid(T), position: []const f64) usize {
    var index: usize = 0;

    for (grid.lim, position) |lim, x| {
        const step = (lim[1] - lim[0]) / @as(T, @floatFromInt(grid.npoint));

        const n = std.math.clamp(@round((@as(T, @floatCast(x)) - lim[0]) / step), 0, @as(T, @floatFromInt(grid.npoint - 1)));

        index = index * grid.npoint + @as(usize, @intFromFloat(n));
    }

    return index;
}

/// Prints final energies of target vibronic states to stdout.
fn printFinalEnergies(comptime T: type, io: std.Io, obs: std.ArrayList(Observables(T))) !void {
    try printf(io, "\n", .{});

    for (0..obs.items.len) |i| {
        const ekin = obs.items[i].ekin orelse std.math.nan(T);
        const epot = obs.items[i].epot orelse std.math.nan(T);

        const etot = ekin + epot;

        try printf(io, "FINAL ENERGY OF VIBRONIC STATE {d:02}: {d:13.8} Eh\n", .{ i, etot });
    }
}

/// Prints the final electronic state populations to stdout.
fn printFinalPopulations(comptime T: type, io: std.Io, obs: Observables(T)) !void {
    if (obs.pop) |pop| {
        try printf(io, "\n", .{});

        for (0..pop.length()) |i| {
            try printf(io, "FINAL POPULATION OF ELECTRONIC STATE {d:02}: {d:.8}\n", .{ i, pop.at(i) });
        }
    }
}

/// Prints column headers for real-time propagation or an imaginary-time eigenstate search.
fn printHeader(io: std.Io, eigs: usize, ndim: usize, nstate: usize, imag: ?Imaginary) !void {
    if (imag) |itp| {
        try printf(io, "\nITP OF STATE {d}/{d}", .{ eigs + 1, itp.nstate });
    }

    if (imag == null) {
        try printf(io, "\nREAL-TIME PROPAGATION", .{});
    }

    const fmt = "\n{[0]s:8} {[1]s:12} {[2]s:12} {[3]s:12} {[4]s:[5]} {[6]s:[7]} {[8]s:[9]} {[10]s:10} {[11]s:4}\n";

    const tuple = .{
        "ITER",

        "EKIN (Eh)",
        "EPOT (Eh)",
        "ETOT (Eh)",

        "POS (a0)",
        12 * ndim,

        "MOM (hb/a0)",
        12 * ndim,

        "POP (-)",
        11 * nstate,

        "NORM (-)",
        "TIME",
    };

    try printf(io, fmt, tuple);
}

/// Prints the current time step's quantum observables and wall time.
fn printIteration(comptime T: type, io: std.Io, obs: Observables(T), i: usize, timer: *std.Io.Timestamp) !void {
    const ekin = obs.ekin orelse std.math.nan(T);
    const epot = obs.epot orelse std.math.nan(T);

    const etot = ekin + epot;

    try printf(io, "{d:8} {d:12.6} {d:12.6} {d:12.6} ", .{ i, ekin, epot, etot });

    inline for (.{ obs.pos, obs.mom, obs.pop }, .{ 10, 10, 9 }) |maybe, width| if (maybe) |v| {
        try printBracketed(T, io, v.data, width, v.length());
    };

    if (obs.norm) |norm| {
        try printf(io, "{e:10.3} ", .{norm});
    }

    try printf(io, "{f}\n", .{timer.untilNow(io, .real)});

    timer.* = std.Io.Timestamp.now(io, .real);
}

/// Computes total reactive cross sections by summing partial wave contributions across angular momentum states.
fn runPartialWaves(comptime T: type, io: std.Io, opt: Options, log: bool, gpa: Allocator) !Result(T) {
    const pw = opt.partial_waves.?;
    const fa = opt.flux_analysis.?;

    const j_max = if (pw.max) |m| m else try estimateMaxJ(T, io, opt, gpa);

    const nthreads = @min(resolveThreads(pw.threads), j_max / pw.step + 1);

    if (log) {
        const params = .{ 0, j_max, pw.step, nthreads };

        try printf(io, "\nPARTIAL-WAVES RUNS FROM J={d} TO J={d} WITH STEP {d} USING {d} THREADS\n", params);

        const cols = .{ "INDEX", "J", "VCENT (Eh)", "PEAK P (-)", "INTEG P (Eh)", "TIME" };

        try printf(io, "{s:6} {s:7} {s:12} {s:12} {s:12} {s}\n", cols);
    }

    const thread_sigmas = try gpa.alloc(Matrix(T), nthreads);

    defer {
        for (thread_sigmas) |*s| if (s.data.len > 0) s.deinit(gpa);

        gpa.free(thread_sigmas);
    }

    @memset(thread_sigmas, .{ .data = &.{}, .shape = .{ 0, 0 } });

    var ctx = PartialWaveContext(T){ .j_max = j_max, .next_j = .init(0) };

    if (nthreads == 1) {
        ctx.worker(io, opt, log, gpa, &thread_sigmas[0], init, solve);
    }

    if (nthreads > 1) {
        var threads = try gpa.alloc(std.Thread, nthreads);
        defer gpa.free(threads);

        var spawned: usize = 0;

        defer for (threads[0..spawned]) |t| t.join();

        errdefer ctx.next_j.store(j_max + 1, .monotonic);

        for (0..nthreads) |t| {
            threads[t] = try std.Thread.spawn(.{}, PartialWaveWorker(T).run, .{ &ctx, io, opt, log, gpa, &thread_sigmas[t] });

            spawned += 1;
        }
    }

    if (ctx.failed.load(.monotonic)) {
        std.log.err("ONE OR MORE PARTIAL WAVES FAILED, THE CROSS SECTION WOULD BE INCOMPLETE", .{});

        return error.PartialWaveFailed;
    }

    var total: ?Matrix(T) = null;
    errdefer if (total) |*t| t.deinit(gpa);

    for (thread_sigmas) |s| if (s.data.len > 0) {
        if (total == null) total = try Matrix(T).initZero(s.nrow(), s.ncol(), gpa);

        for (0..s.data.len) |i| total.?.data[i] += s.data[i];
    };

    if (total) |t| if (pw.write.cross_section) |cs| {
        const e_min: T, const e_max: T = .{ @floatCast(fa.e_min), @floatCast(fa.e_max) };

        try writeMatrixGrid(T, io, cs, t, e_min, e_max, fa.logarithmic);
    };

    return .{ .observables = .empty, .cross_section = total };
}

/// Propagates the wavepacket over the specified iterations using split-operator steps.
fn solve(comptime T: type, io: std.Io, ctx: SolveContext(T), gpa: Allocator) !Result(T) {
    const opt, var e_thrs: T = .{ ctx.opt, 0 };

    if (opt.flux_analysis) |fa| {
        const asymp: T = @floatCast(fa.asymptotic_offset);

        e_thrs = (try FluxAnalysis(T).getThreshold(opt, ctx.sim.epoten, gpa)) - asymp;
    }

    const ndim, const nstate, const npoint = .{ ctx.sim.epoten.ndim(), ctx.sim.epoten.nstate(), opt.grid.npoint };

    if (ctx.log) try printHeader(io, ctx.eigs, ndim, nstate, opt.imaginary);

    try ctx.sim.wfn.setGaussian(opt.initial_conditions, ctx.sim.wfn_kpgrids);

    ctx.sim.pop_apabs.zero();

    const c_acf = opt.spectrum != null or opt.write.acf != null;

    var hist = try History(T).init(ndim, nstate, npoint, @as(usize, opt.iterations) + 1, opt.write, c_acf, opt, gpa);
    defer hist.deinit(gpa);

    hist.e_thrs = e_thrs;

    if (opt.initial_conditions.adiabatic) {
        const ref = nearestGridPoint(T, ctx.sim.wfn_kpgrids, opt.initial_conditions.position);

        try ctx.sim.wfn.toDiabaticAligned(ctx.sim.hams, ctx.sim.wfn_kpgrids, ctx.sim.epoten, 0, ref, gpa);
    }

    if (opt.imaginary != null) try seedImaginaryState(T, ctx.sim, ctx.eigs);

    const track_cap_pop = if (opt.absorbing_potential) |ap| ap.track_population else false;

    var wfn0 = if (c_acf) try ctx.sim.wfn.clone(gpa) else null;
    defer if (wfn0) |*w| w.deinit(gpa);

    var timer = std.Io.Timestamp.now(io, .real);

    var last_time: T = @as(T, @floatFromInt(opt.iterations)) * opt.time_step;

    for (0..@as(usize, opt.iterations) + 1) |i| {
        const time = (@as(T, @floatFromInt(i)) - 0.5) * opt.time_step;

        const ap, const obst = .{ opt.absorbing_potential, @as(T, @floatFromInt(i)) * opt.time_step };

        if (i > 0 and ctx.sim.epoten.isTd()) {
            try ctx.sim.hams.update(ctx.sim.wfn_kpgrids, ctx.sim.epoten, time, gpa);

            try ctx.sim.propg.update(ctx.sim.wfn_kpgrids, ctx.sim.hams, ctx.sim.epoten, time, ap);
        }

        if (i > 0) try ctx.sim.propg.step(ctx.sim, ap, opt.adiabatic, track_cap_pop, time, gpa);

        if (opt.imaginary != null and i > 0) {
            projectImaginaryState(T, ctx.sim);

            try normalizeImaginaryState(T, ctx.sim);
        }

        const is_log_step = ctx.log and ((i % opt.log_interval == 0) or (i == opt.iterations));

        const needs_ham = is_log_step or i == opt.iterations or observesPotential(opt);

        if (i > 0 and needs_ham and ctx.sim.epoten.isTd()) {
            try ctx.sim.hams.update(ctx.sim.wfn_kpgrids, ctx.sim.epoten, obst, gpa);
        }

        var obs = try Observables(T).init(ctx.sim, wfn0, opt.write, opt.adiabatic, is_log_step, obst, gpa);
        defer obs.deinit(gpa);

        hist.appendFlux(ctx.sim.wfn, opt);

        const need_a_wfn = opt.write.wavefunction != null and opt.adiabatic;

        if (need_a_wfn) {
            try ctx.sim.wfn.toAdiabatic(ctx.sim.hams, ctx.sim.wfn_kpgrids, ctx.sim.epoten, obst, gpa);
        }

        hist.append(ctx.sim.wfn, obs);

        if (need_a_wfn) {
            try ctx.sim.wfn.toDiabatic(ctx.sim.hams, ctx.sim.wfn_kpgrids, ctx.sim.epoten, obst, gpa);
        }

        if (is_log_step) {
            try printIteration(T, io, obs, i, &timer);
        }

        if (opt.absorbing_potential) |cap| if (cap.stop_norm) |stop_norm| {
            const norm = ctx.sim.wfn.norm(ctx.sim.wfn_kpgrids);

            if (norm < stop_norm) {
                if (i > 0 and !needs_ham and ctx.sim.epoten.isTd()) {
                    try ctx.sim.hams.update(ctx.sim.wfn_kpgrids, ctx.sim.epoten, obst, gpa);
                }

                var stop_o = try Observables(T).init(ctx.sim, wfn0, opt.write, opt.adiabatic, true, obst, gpa);
                defer stop_o.deinit(gpa);

                if (ctx.log and !is_log_step) try printIteration(T, io, stop_o, i, &timer);

                last_time = obst;

                break;
            }
        };
    }

    if (opt.imaginary != null) try checkImaginaryResidual(T, ctx, io, gpa);

    var result = try hist.writeFiles(io, ctx.sim.wfn_kpgrids, opt, ctx.sim.hams, ctx.sim.epoten, gpa);
    errdefer result.deinit(gpa);

    var obs = try Observables(T).init(ctx.sim, wfn0, opt.write, opt.adiabatic, true, last_time, gpa);
    errdefer obs.deinit(gpa);

    try result.observables.append(gpa, obs);

    return result;
}

/// Returns whether the written expectation values or wavefunctions need the potential V(t) or its eigenvectors at every step.
fn observesPotential(opt: Options) bool {
    if (opt.write.potential_energy != null or opt.write.total_energy != null) return true;

    return opt.adiabatic and (opt.write.population != null or opt.write.wavefunction != null);
}

/// Adds reproducible noise to every channel and deflates the lower roots.
fn seedImaginaryState(comptime T: type, sim: *SimulationState(T), seed: usize) !void {
    var prng = seededPrng(seed);

    const random = prng.random();

    const scale = ITP_SEED / @sqrt(sim.wfn_kpgrids.dr * @as(T, @floatFromInt(sim.wfn.W.data.len)));

    for (sim.wfn.W.data) |*z| z.re += scale * random.floatNorm(T);

    projectImaginaryState(T, sim);

    try normalizeImaginaryState(T, sim);
}

/// Restores the odd radial parity of a cylindrical grid, from which rounding drifts to lower even states, and deflates the lower roots.
fn projectImaginaryState(comptime T: type, sim: *SimulationState(T)) void {
    if (sim.wfn_kpgrids.cylindrical) {
        const n = sim.wfn_kpgrids.npoint;

        for (0..sim.wfn.W.data.len / n) |j| {
            const row = sim.wfn.W.data[j * n ..][0..n];

            row[0], row[n / 2] = .{ Complex(T).init(0, 0), Complex(T).init(0, 0) };

            for (1..n / 2) |k| {
                const odd = row[k].sub(row[n - k]).mul(Complex(T).init(0.5, 0));

                row[k], row[n - k] = .{ odd, Complex(T).init(-odd.re, -odd.im) };
            }
        }
    }

    for (sim.orthw.items) |lower| {
        const overlap = lower.overlap(sim.wfn, sim.wfn_kpgrids);

        for (sim.wfn.W.data, lower.W.data) |*z, v| z.* = z.sub(overlap.mul(v));
    }
}

/// Normalizes the projected state, rejecting a collapsed or nonfinite wavefunction.
fn normalizeImaginaryState(comptime T: type, sim: *SimulationState(T)) !void {
    sim.wfn.normalize(sim.wfn_kpgrids) catch |err| {
        std.log.err("IMAGINARY-TIME WAVEFUNCTION NORM MUST BE FINITE AND POSITIVE AFTER PROJECTION", .{});

        return err;
    };
}

/// Reports the norm of the Hamiltonian residual (H - <H>) psi on the grid and warns when it exceeds the tolerance.
fn checkImaginaryResidual(comptime T: type, ctx: SolveContext(T), io: std.Io, gpa: Allocator) !void {
    const sim = ctx.sim;

    const grid, const nstate = .{ sim.wfn_kpgrids, sim.wfn.W.nrow() };

    var Hpsi = try sim.wfn.clone(gpa);
    defer Hpsi.deinit(gpa);

    Hpsi.fft(-1);

    for (0..grid.nrow()) |i| {
        const kinetic = Complex(T).init(sim.hams.kineticEnergyAt(grid, i), 0);

        for (0..nstate) |k| Hpsi.W.ptr(k, i).* = Hpsi.W.at(k, i).mul(kinetic);
    }

    Hpsi.fft(1);

    for (0..grid.nrow()) |i| {
        const V = try sim.hams.getV(grid, sim.epoten, 0, i);

        for (0..nstate) |k| for (0..nstate) |l| {
            Hpsi.W.ptr(k, i).* = Hpsi.W.at(k, i).add(Complex(T).init(V[k * nstate + l], 0).mul(sim.wfn.W.at(l, i)));
        };
    }

    const energy = Complex(T).init(sim.wfn.overlap(Hpsi, grid).re, 0);

    var residual_sq: T = 0;

    for (sim.wfn.W.data, Hpsi.W.data) |psi, hpsi| residual_sq += hpsi.sub(energy.mul(psi)).squaredMagnitude();

    const residual = @sqrt(residual_sq * grid.dr);

    if (!(residual <= ctx.opt.imaginary.?.tolerance)) {
        const fmt = "\nIMAGINARY-TIME STATE {d} HAS HAMILTONIAN RESIDUAL {e:.2} Eh ABOVE THE {e:.2} Eh TOLERANCE" ++
            " AND MAY NOT BE CONVERGED\n";

        return std.log.warn(fmt, .{ ctx.eigs, residual, ctx.opt.imaginary.?.tolerance });
    }

    if (ctx.log) try printf(io, "\nIMAGINARY-TIME STATE {d} CONVERGED WITH {e:.2} Eh HAMILTONIAN RESIDUAL\n", .{ ctx.eigs, residual });
}
