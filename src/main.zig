//! Command-line entry point for running molecular dynamics and quantum chemistry simulations.

const builtin = @import("builtin");
const config = @import("config");
const std = @import("std");

const Allocator = std.mem.Allocator;

pub const analytic_gradient = @import("analytic_gradient.zig");
pub const casscf = @import("casscf.zig");
pub const casscf_gradient = @import("casscf_gradient.zig");
pub const casscf_orbital = @import("casscf_orbital.zig");
pub const chain_of_spheres = @import("chain_of_spheres.zig");
pub const cimport = @import("cimport.zig");
pub const classical_dynamics = @import("classical_dynamics.zig");
pub const classical_forces = @import("classical_forces.zig");
pub const configuration_interaction = @import("configuration_interaction.zig");
pub const constants = @import("constants.zig");
pub const cube = @import("cube.zig");
pub const davidson = @import("davidson.zig");
pub const density_fitting = @import("density_fitting.zig");
pub const density_functional_theory = @import("density_functional_theory.zig");
pub const determinant = @import("determinant.zig");
pub const diis = @import("diis.zig");
pub const dual = @import("dual.zig");
pub const ehrenfest_dynamics = @import("ehrenfest_dynamics.zig");
pub const electronic_propagation = @import("electronic_propagation.zig");
pub const electronic_structure = @import("electronic_structure.zig");
pub const ensemble = @import("ensemble.zig");
pub const exprtk = @import("exprtk.zig");
pub const flux_analysis = @import("flux_analysis.zig");
pub const fourier_transform = @import("fourier_transform.zig");
pub const frequency_analysis = @import("frequency_analysis.zig");
pub const hartree_fock = @import("hartree_fock.zig");
pub const initial_conditions = @import("initial_conditions.zig");
pub const integer_arithmetic = @import("integer_arithmetic.zig");
pub const integral_transform = @import("integral_transform.zig");
pub const integrator = @import("integrator.zig");
pub const internal_coordinates = @import("internal_coordinates.zig");
pub const lebedev_quadrature = @import("lebedev_quadrature.zig");
pub const line_plot = @import("line_plot.zig");
pub const linear_algebra = @import("linear_algebra.zig");
pub const matrix_logarithm = @import("matrix_logarithm.zig");
pub const model_hessian = @import("model_hessian.zig");
pub const molecular_grid = @import("molecular_grid.zig");
pub const molecular_integrals = @import("molecular_integrals.zig");
pub const molecular_optimization = @import("molecular_optimization.zig");
pub const molecular_system = @import("molecular_system.zig");
pub const moller_plesset = @import("moller_plesset.zig");
pub const nuclear_derivative = @import("nuclear_derivative.zig");
pub const orbital_response = @import("orbital_response.zig");
pub const parser = @import("parser.zig");
pub const partial_wave = @import("partial_wave.zig");
pub const population_analysis = @import("population_analysis.zig");
pub const potential = @import("potential.zig");
pub const potential_plot = @import("potential_plot.zig");
pub const prime_numbers = @import("prime_numbers.zig");
pub const quantum_dynamics = @import("quantum_dynamics.zig");
pub const quantum_observables = @import("quantum_observables.zig");
pub const random = @import("random.zig");
pub const read_write = @import("read_write.zig");
pub const reduced_density_matrix = @import("reduced_density_matrix.zig");
pub const rigid_body = @import("rigid_body.zig");
pub const slater_condon = @import("slater_condon.zig");
pub const spatial_grid = @import("spatial_grid.zig");
pub const spectral_analysis = @import("spectral_analysis.zig");
pub const spin_analysis = @import("spin_analysis.zig");
pub const split_operator = @import("split_operator.zig");
pub const surface_hopping = @import("surface_hopping.zig");
pub const tensor = @import("tensor.zig");
pub const tensor_contraction = @import("tensor_contraction.zig");
pub const thermostat = @import("thermostat.zig");
pub const threading = @import("threading.zig");
pub const two_electron_contraction = @import("two_electron_contraction.zig");
pub const validation = @import("validation.zig");
pub const value = @import("value.zig");
pub const viewer = @import("viewer.zig");
pub const wavepacket = @import("wavepacket.zig");
pub const xc_functional = @import("xc_functional.zig");

const printf = read_write.printf;

/// Standard library overrides routing log messages through a capturable sink so the viewer can display validation errors.
pub const std_options: std.Options = .{ .logFn = read_write.logMessage };

/// Parsed configuration options representing target molecular dynamics or electronic structure jobs.
pub const Options = struct {
    zinq: []union(enum) {
        casscf: casscf.Options,
        classical_dynamics: classical_dynamics.Options,
        configuration_interaction: configuration_interaction.Options,
        fourier_transform: fourier_transform.Options,
        hartree_fock: hartree_fock.Options,
        line_plot: line_plot.Options,
        molecular_integrals: molecular_integrals.Options,
        molecular_view: viewer.Options,
        molint: molecular_integrals.Options,
        moller_plesset: moller_plesset.Options,
        potential_plot: potential_plot.Options,
        prime_numbers: prime_numbers.Options,
        quantum_dynamics: quantum_dynamics.Options,
        tensor: tensor.Options,
    },
};

/// Physical memory of this process in bytes, the current resident set and its peak since exec, as reported by the kernel.
const ResidentMemory = struct {
    current: u64,
    peak: u64,
};

/// Exit code of this process on Windows, a failure until the requested actions succeed.
var exit_code: u8 = 1;

/// Main entry point returning the exit code and printing the message of a failure together with the name of its error.
pub fn main(init: std.process.Init) u8 {
    if (builtin.os.tag == .windows) _ = atexit(terminate);

    var buffer: [4096]u8 = undefined;

    var message = std.Io.Writer.fixed(&buffer);

    read_write.log_capture = &message;
    defer read_write.log_capture = null;

    execute(init) catch |err| {
        std.debug.print("\n{s}{s}{t}\n", .{ message.buffered(), if (message.end > 0) " -- " else "", err });

        if (@errorReturnTrace()) |trace| if (trace.index > 0) std.debug.dumpErrorReturnTrace(trace);

        return 1;
    };

    exit_code = 0;

    return 0;
}

/// Prints the library versions and executes the actions requested on the command line.
fn execute(init: std.process.Init) !void {
    const baseline = residentMemory(init.io);

    const args = try init.minimal.args.toSlice(init.arena.allocator());

    if (try viewer.openDetachedWindow(init.io, args, init.gpa)) return;

    var timer = std.Io.Timestamp.now(init.io, .real);

    const v = builtin.zig_version;

    try printf(init.io, "ZIG: v{d}.{d}.{d}, ZINQ: {s}\n\n", .{ v.major, v.minor, v.patch, config.version });

    try printf(init.io, "OPENBLAS: {s}, ", .{config.openblas_version});

    try printf(init.io, "LIBINT: {s}, LIBXC: {s}\n", .{ config.libint_version, config.libxc_version });

    try printDefaultThreads(init.io, threading.initDefault(init.environ_map));

    var parsobj = try parser.Parser.init(args, init.arena.allocator());

    try parsobj.dispatch(init.io, init.gpa, init.arena.allocator());

    if (parsobj.action == .help) return;

    const elapsed, const final = .{ timer.untilNow(init.io, .real), residentMemory(init.io) };

    try printf(init.io, "\nTOTAL EXECUTION TIME: {f}", .{elapsed});

    if (baseline != null and final != null) {
        try printf(init.io, ", PEAK MEMORY INCREASE: {Bi:.2}\n", .{final.?.peak -| baseline.?.current});
    } else {
        try printf(init.io, "\n", .{});
    }
}

/// Runs the jobs of an input file with BLAS defaulting to one thread and returns false if the file does not exist.
pub fn run(comptime T: type, io: std.Io, fname: []const u8, gpa: Allocator, arena: Allocator) !bool {
    const parsed = try parse(Options, io, fname, arena) orelse return false;

    threading.setBlasThreads(1);

    for (0..parsed.value.zinq.len) |i| {
        try printf(io, "\nRUNNING TARGET: {s}/#{d}\n", .{ fname, i + 1 });

        try printf(io, "\n{f}\n", .{std.json.fmt(parsed.value.zinq[i], .{ .whitespace = .indent_4 })});

        switch (parsed.value.zinq[i]) {
            inline .casscf, .configuration_interaction, .hartree_fock, .moller_plesset => |field| {
                var result = try electronic_structure.run(T, io, field, true, gpa);
                defer result.deinit(gpa);
            },
            inline .fourier_transform, .tensor => |field, tag| {
                try runPrecision(@field(@This(), @tagName(tag)).run, io, field, field.precision, gpa);
            },
            .line_plot => |field| try line_plot.run(io, field, gpa),
            .molecular_view => |field| try viewer.runView(io, field, gpa),
            .molint => |field| {
                var result = try molecular_integrals.run(T, io, field, true, gpa);
                defer result.deinit(gpa);
            },
            .prime_numbers => |field| {
                var result = try prime_numbers.run(io, field, true, gpa);
                defer result.deinit(gpa);
            },
            inline else => |field, tag| {
                var result = try @field(@This(), @tagName(tag)).run(T, io, field, true, gpa);
                defer result.deinit(gpa);
            },
        }
    }

    return true;
}

/// Runs a job generic over its scalar type with the type of the requested floating-point precision and frees its result.
pub fn runPrecision(comptime job: anytype, io: std.Io, opt: anytype, precision: value.Precision, gpa: Allocator) !void {
    switch (precision) {
        inline else => |p| {
            var result = try job(p.Type(), io, opt, true, gpa);
            defer result.deinit(gpa);
        },
    }
}

/// Reads and parses the JSON configuration file containing molecular simulation parameters.
pub fn parse(comptime T: type, io: std.Io, fname: []const u8, arena: Allocator) !?std.json.Parsed(T) {
    const fcontent = std.Io.Dir.cwd().readFileAlloc(io, fname, arena, .unlimited) catch |err| {
        if (err == error.FileNotFound) return null;

        std.log.err("INPUT FILE '{s}' COULD NOT BE READ", .{fname});

        return err;
    };

    var scanner = std.json.Scanner.initCompleteInput(arena, fcontent);
    defer scanner.deinit();

    var diagnostics: std.json.Diagnostics = .{};

    scanner.enableDiagnostics(&diagnostics);

    return std.json.parseFromTokenSource(T, arena, &scanner, .{}) catch |err| {
        const line, const column = .{ diagnostics.getLine(), diagnostics.getColumn() };

        std.log.err("JSON ERROR AT LINE {d} AND COLUMN {d} OF THE '{s}' INPUT FILE", .{ line, column, fname });

        return err;
    };
}

/// Prints the thread count used by jobs that leave 'nthreads' unset, naming 'OMP_NUM_THREADS' when it supplied the value.
fn printDefaultThreads(io: std.Io, source: threading.DefaultSource) !void {
    const count = threading.default_count;

    switch (source) {
        .builtin => try printf(io, "\nDEFAULT THREADS: {d}\n", .{count}),
        .environment => try printf(io, "\nDEFAULT THREADS: {d} FROM 'OMP_NUM_THREADS' VARIABLE\n", .{count}),
        .invalid_environment => try printf(io, "\nDEFAULT THREADS: {d} WITH INVALID 'OMP_NUM_THREADS' IGNORED\n", .{count}),
    }
}

/// Returns the current and peak physical memory of this process, read from the kernel on Linux, macOS, and Windows.
fn residentMemory(io: std.Io) ?ResidentMemory {
    switch (comptime builtin.os.tag) {
        .linux => {
            var buffer: [4096]u8 = undefined;

            const status = std.Io.Dir.cwd().readFile(io, "/proc/self/status", &buffer) catch return null;

            const current = statusKibibytes(status, "VmRSS:") orelse return null;

            return .{ .current = current, .peak = statusKibibytes(status, "VmHWM:") orelse return null };
        },
        .macos, .ios => {
            var info: std.c.task_vm_info_data_t = undefined;

            var count = std.c.TASK.VM.INFO_COUNT;

            if (std.c.task_info(std.c.mach_task_self(), std.c.TASK.VM.INFO, @ptrCast(&info), &count) != 0) return null;

            return .{ .current = info.resident_size, .peak = info.resident_size_peak };
        },
        .windows => {
            const windows = std.os.windows;

            var counters: windows.PROCESS.VM_COUNTERS = undefined;

            const process, const size = .{ windows.current_process, @sizeOf(windows.PROCESS.VM_COUNTERS) };

            const status = windows.ntdll.NtQueryInformationProcess(process, .VmCounters, &counters, size, null);

            return if (status == .SUCCESS) .{ .current = counters.WorkingSetSize, .peak = counters.PeakWorkingSetSize } else null;
        },
        else => return null,
    }
}

/// Returns the byte value of a kibibyte field such as 'VmRSS:' in the Linux '/proc/self/status' text.
fn statusKibibytes(status: []const u8, comptime key: []const u8) ?u64 {
    const start = (std.mem.indexOf(u8, status, key) orelse return null) + key.len;

    var fields = std.mem.tokenizeAny(u8, status[start..], " \t\n");

    return 1024 * (std.fmt.parseInt(u64, fields.next() orelse return null, 10) catch return null);
}

/// Ends the process on Windows before OpenBLAS kills its slow threads, since one that dies with the loader lock blocks the exit forever.
fn terminate() callconv(.c) void {
    _ = fflush(null);

    _ = std.os.windows.ntdll.NtTerminateProcess(std.os.windows.current_process, @fromBackingInt(@as(u32, exit_code)));
}

/// Registers a function called at the exit of the process, in the reverse order of the registration.
extern "c" fn atexit(function: *const fn () callconv(.c) void) c_int;

/// Writes the buffered data of a C stream, or of all of them for a null pointer.
extern "c" fn fflush(stream: ?*anyopaque) c_int;
