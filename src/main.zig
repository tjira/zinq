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
pub const integral_transform = @import("integral_transform.zig");
pub const integrator = @import("integrator.zig");
pub const internal_coordinates = @import("internal_coordinates.zig");
pub const lebedev_quadrature = @import("lebedev_quadrature.zig");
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
        molecular_integrals: molecular_integrals.Options,
        molint: molecular_integrals.Options,
        moller_plesset: moller_plesset.Options,
        potential_plot: potential_plot.Options,
        quantum_dynamics: quantum_dynamics.Options,
        tensor: tensor.Options,
    },
};

/// Main entry point printing library versions and executing molecular simulation targets.
pub fn main(init: std.process.Init) !void {
    threading.setBlasThreads(1);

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

    try printf(init.io, "\nTOTAL EXECUTION TIME: {f}\n", .{timer.untilNow(init.io, .real)});
}

/// Runs the specified electronic structure or molecular dynamics jobs.
pub fn run(comptime T: type, io: std.Io, fname: []const u8, gpa: Allocator, arena: Allocator) !void {
    const parsed = try parse(Options, io, fname, arena) orelse return;

    for (0..parsed.value.zinq.len) |i| {
        try printf(io, "\nRUNNING TARGET: {s}/#{d}\n", .{ fname, i + 1 });

        try printf(io, "\n{f}\n", .{std.json.fmt(parsed.value.zinq[i], .{ .whitespace = .indent_4 })});

        switch (parsed.value.zinq[i]) {
            inline .casscf, .configuration_interaction, .hartree_fock, .moller_plesset => |field| {
                var result = try electronic_structure.run(T, io, field, true, gpa);
                defer result.deinit(gpa);
            },
            .molint => |field| {
                var result = try molecular_integrals.run(T, io, field, true, gpa);
                defer result.deinit(gpa);
            },
            inline else => |field, tag| {
                var result = try @field(@This(), @tagName(tag)).run(T, io, field, true, gpa);
                defer result.deinit(gpa);
            },
        }
    }
}

/// Reads and parses the JSON configuration file containing molecular simulation parameters.
fn parse(comptime T: type, io: std.Io, fname: []const u8, arena: Allocator) !?std.json.Parsed(T) {
    const fcontent = std.Io.Dir.cwd().readFileAlloc(io, fname, arena, .unlimited) catch |err| {
        if (err == error.FileNotFound) {
            try printf(io, "\nINPUT FILE '{s}' NOT FOUND\n", .{fname});

            return null;
        }

        return err;
    };

    return try std.json.parseFromSlice(T, arena, fcontent, .{});
}

/// Prints the thread count used by jobs that leave 'nthreads' unset, naming 'OMP_NUM_THREADS' when it supplied the value.
fn printDefaultThreads(io: std.Io, source: threading.DefaultSource) !void {
    const count = threading.default_count;

    switch (source) {
        .builtin => try printf(io, "\nDEFAULT THREADS: {d}\n", .{count}),
        .environment => try printf(io, "\nDEFAULT THREADS: {d} FROM 'OMP_NUM_THREADS'\n", .{count}),
        .invalid_environment => try printf(io, "\nDEFAULT THREADS: {d} WITH INVALID 'OMP_NUM_THREADS' IGNORED\n", .{count}),
    }
}
