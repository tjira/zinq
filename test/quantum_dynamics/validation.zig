//! Tests that inconsistent quantum dynamics inputs are rejected with the message naming their cause and that valid ones are accepted.

const std = @import("std");
const zinq = @import("zinq");

const gpa = std.testing.allocator;

/// Valid input from which every rejected input differs in the tested options only.
const valid = zinq.quantum_dynamics.Options{
    .potential = .{ .harmonic = .{} },
    .grid = .{ .bounds = &.{.{ -8, 8 }}, .npoint = 32 },
    .initial_conditions = .{ .position = &.{1}, .momentum = &.{0}, .gamma = &.{1} },
    .mass = &.{1},
    .iterations = 1,
    .time_step = 0.1,
};

/// Valid analysis of the flux through the ends of an interval inside the grid of the valid input.
const flux: @FieldType(zinq.quantum_dynamics.Options, "flux_analysis") = .{
    .flux_bounds = &.{.{ -4, 4 }},
    .e_min = 0.1,
    .e_max = 1,
    .npoint = 5,
};

/// Valid cylindrical input with a radial axis that is symmetric about zero.
const cylindrical = zinq.quantum_dynamics.Options{
    .potential = .{ .harmonic = .{ .k = &.{ 1, 1 } } },
    .grid = .{ .bounds = &.{ .{ -8, 8 }, .{ -8, 8 } }, .npoint = 32, .cylindrical = true },
    .initial_conditions = .{ .position = &.{ 1, 0 }, .momentum = &.{ 0, 0 }, .gamma = &.{ 1, 1 } },
    .mass = &.{ 1, 1 },
    .iterations = 1,
    .time_step = 0.1,
};

// Validates an input with the required options only and three that combine as many options as possible: scattering with partial waves, absorbing boundaries, and a spectrum, a search for several eigenstates, and a cylindrical grid with a flux analysis. All of them are consistent and must be accepted. This guards against checks that are too strict.
test "Minimal Input and Consistent Scattering, Eigenstate, and Cylindrical Inputs Pass the Validation" {
    try zinq.validation.checkInvalidInput(valid);

    var opt = valid;

    opt.absorbing_potential = .{ .bounds = &.{.{ -8, 6 }}, .stop_norm = 0.1, .track_population = true };

    opt.flux_analysis, opt.partial_waves, opt.spectrum = .{ flux, .{ .max = 3, .step = 2 }, .{ .padding = 8 } };

    opt.adiabatic, opt.rotational_coupling, opt.initial_conditions.momentum = .{ true, true, &.{-1} };

    try zinq.validation.checkInvalidInput(opt);

    opt = valid;

    opt.imaginary, opt.write = .{ .{ .nstate = 3 }, .{ .position = "r.mat", .wavefunction = "w.mat" } };

    try zinq.validation.checkInvalidInput(opt);

    opt = cylindrical;

    opt.flux_analysis = flux;

    opt.flux_analysis.?.flux_bounds = &.{ .{ -4, 4 }, .{ -5, 5 } };

    try zinq.validation.checkInvalidInput(opt);
}

// Rejects time steps, masses, and grids that do not define a propagation. The Fourier transform needs a power of two of grid points, every axis needs a finite positive length, and the momentum of the packet must be smaller than the largest one the grid can represent, pi divided by the grid spacing, or it would appear as a different one.
test "Invalid Time Steps, Masses, Grids, and Momenta beyond the Grid Limit Are Rejected" {
    for ([_]f64{ 0, -1, std.math.nan(f64), std.math.inf(f64) }) |step| {
        try expectFieldRejected("time_step", step, "TIME STEP MUST BE FINITE AND GREATER THAN 0");
    }

    try expectFieldRejected("mass", &.{0}, "MASS MUST BE FINITE AND GREATER THAN 0");

    try expectFieldRejected("mass", &.{ 1, 1 }, "MASS VECTOR MUST HAVE THE SAME LENGTH AS POSITION VECTOR");

    try expectFieldRejected("log_interval", 0, "LOG INTERVAL MUST BE GREATER THAN 0");

    const limits = "GRID BOUNDS MIN MUST BE FINITE AND LESS THAN MAX";

    const single = "GRID POINT COUNT MUST BE AT LEAST 2 SO THE ZERO MODE HAS ZERO MOMENTUM";

    const uneven = "GRID POINT COUNT 48 MUST BE A POWER OF TWO FOR THE FOURIER TRANSFORM";

    try expectFieldRejected("grid", .{ .bounds = &.{.{ -8, 8 }}, .npoint = 1 }, single);

    try expectFieldRejected("grid", .{ .bounds = &.{.{ -8, 8 }}, .npoint = 48 }, uneven);

    try expectFieldRejected("grid", .{ .bounds = &.{}, .npoint = 32 }, "GRID BOUNDS MUST NOT BE EMPTY");

    try expectFieldRejected("grid", .{ .bounds = &.{.{ 8, 8 }}, .npoint = 32 }, limits);

    try expectFieldRejected("grid", .{ .bounds = &.{.{ -8, std.math.inf(f64) }}, .npoint = 32 }, limits);

    var opt = valid;

    opt.initial_conditions.momentum = &.{-2 * std.math.pi};

    try expectRejected(opt, "INITIAL MOMENTUM EXCEEDS THE GRID NYQUIST LIMIT");
}

// Rejects packets whose vectors do not have one value for every coordinate or whose width is not positive. The number of coordinates and electronic states of the potential is known only when it is created, so a grid with a wrong dimension and a state that does not exist are reported at the start of the run.
test "Initial Packets That Do Not Fit the Grid or the Potential Are Rejected" {
    const Packet = @FieldType(zinq.quantum_dynamics.Options, "initial_conditions");

    const packets = [_]Packet{
        .{ .position = &.{}, .momentum = &.{0}, .gamma = &.{1} },

        .{ .position = &.{1}, .momentum = &.{ 0, 0 }, .gamma = &.{1} },

        .{ .position = &.{1}, .momentum = &.{0}, .gamma = &.{ 1, 1 } },

        .{ .position = &.{1}, .momentum = &.{0}, .gamma = &.{0} },
    };

    const messages = [_][]const u8{
        "INITIAL POSITION VECTOR MUST NOT BE EMPTY",

        "INITIAL MOMENTUM AND POSITION VECTORS MUST HAVE THE SAME LENGTH",

        "INITIAL GAMMA VECTOR MUST HAVE THE SAME LENGTH AS POSITION VECTOR",

        "INITIAL GAMMA VALUES MUST BE FINITE AND GREATER THAN 0",
    };

    for (packets, messages) |packet, message| {
        var opt = valid;

        opt.initial_conditions, opt.mass = .{ packet, if (packet.position.len == 0) &.{} else valid.mass };

        try expectRejected(opt, message);
    }

    var opt = valid;

    opt.grid.bounds = &.{ .{ -8, 8 }, .{ -8, 8 } };

    try expectRejected(opt, "INITIAL CONDITIONS DIMENSION DOES NOT MATCH GRID DIMENSION");

    opt = valid;

    opt.potential = .{ .henon_heiles = .{} };

    try expectFailure(opt, "POTENTIAL DIMENSION 2 DOES NOT MATCH THE 1 DIMENSIONS OF THE GRID");

    opt = valid;

    opt.initial_conditions.state = 1;

    try expectFailure(opt, "REQUESTED ELECTRONIC STATE EXCEEDS NUMBER OF AVAILABLE STATES");

    opt = valid;

    opt.initial_conditions.position = &.{1e3};

    try expectFailure(opt, "INITIAL WAVEPACKET WITH GRID NORM 0e0 CANNOT BE NORMALIZED");
}

// Rejects absorbing boundaries outside the grid, without a strength, or with a limit of the norm that is never or immediately reached, and spectra whose window does not decay.
test "Invalid Absorbing Boundaries and Spectrum Windows Are Rejected" {
    const dimension, const limits = .{
        "ABSORBING POTENTIAL BOUNDS DIMENSION DOES NOT MATCH GRID DIMENSION",

        "ABSORBING POTENTIAL BOUNDS MUST LIE WITHIN GRID BOUNDS AND CB[0] < CB[1]",
    };

    try expectFieldRejected("absorbing_potential", .{ .bounds = &.{ .{ -6, 6 }, .{ -6, 6 } } }, dimension);

    for ([_][1][2]f64{ .{.{ -9, 6 }}, .{.{ -6, 9 }}, .{.{ 6, -6 }} }) |bounds| {
        try expectFieldRejected("absorbing_potential", .{ .bounds = &bounds }, limits);
    }

    const exponent, const norm = .{
        "ABSORBING POTENTIAL EXPONENT MUST BE GREATER THAN 0",

        "ABSORBING POTENTIAL STOP_NORM MUST BE BETWEEN 0 AND 1",
    };

    try expectFieldRejected("absorbing_potential", .{ .bounds = &.{.{ -6, 6 }}, .exponent = 0 }, exponent);

    for ([_]f64{ 0, 1 }) |stop_norm| {
        try expectFieldRejected("absorbing_potential", .{ .bounds = &.{.{ -6, 6 }}, .stop_norm = stop_norm }, norm);

        try expectFieldRejected("spectrum", .{ .threshold = stop_norm }, "SPECTRUM THRESHOLD MUST BE BETWEEN 0 AND 1");
    }
}

// Rejects searches for eigenstates without states or steps and in combination with options that need real time. Imaginary time makes excited states decay instead of oscillate, so it has no flux, spectrum, or absorption, and a potential that changes with time has no eigenstates.
test "Imaginary Time with Missing Iterations or Real-Time Options Is Rejected" {
    var opt = valid;

    opt.imaginary = .{};

    var changed = opt;

    changed.iterations = 0;

    try expectRejected(changed, "ITP STATE AND ITERATION COUNTS MUST BE GREATER THAN 0");

    changed = opt;

    changed.imaginary.?.nstate = 0;

    try expectRejected(changed, "ITP STATE AND ITERATION COUNTS MUST BE GREATER THAN 0");

    changed = opt;

    changed.imaginary.?.tolerance = 0;

    try expectRejected(changed, "ITP TOLERANCE MUST BE FINITE AND POSITIVE");

    changed = opt;

    changed.potential = .{ .time_linear = .{} };

    try expectRejected(changed, "ITP EIGENSTATE SEARCH REQUIRES A TIME-INDEPENDENT POTENTIAL");

    changed = opt;

    changed.absorbing_potential = .{ .bounds = &.{.{ -6, 6 }} };

    try expectRejected(changed, "ABSORBING POTENTIAL IS ONLY SUPPORTED FOR REAL-TIME PROPAGATION");

    changed = opt;

    changed.spectrum = .{};

    try expectRejected(changed, "FLUX AND SPECTRUM ANALYSIS REQUIRE REAL-TIME PROPAGATION");

    changed.spectrum, changed.flux_analysis = .{ null, flux };

    try expectRejected(changed, "FLUX AND SPECTRUM ANALYSIS REQUIRE REAL-TIME PROPAGATION");
}

// Rejects flux analyses with surfaces outside the grid or with an energy range that is empty, negative, or cannot be divided logarithmically. The energy must also be conserved, which a potential with an explicit time dependence does not allow, and the probability refers to a collision along the first coordinate, so the other momenta must be zero.
test "Flux Analyses with Invalid Surfaces, Energies, Potentials, or Momenta Are Rejected" {
    const surfaces = "FLUX BOUNDS MUST LIE WITHIN GRID BOUNDS EXCLUDING THE LAST GRID POINT AND FB[0] < FB[1]";

    for ([_][1][2]f64{ .{.{ -9, 4 }}, .{.{ -4, 8 }}, .{.{ 4, -4 }} }) |bounds| try expectFluxRejected("flux_bounds", &bounds, surfaces);

    try expectFluxRejected("flux_bounds", &.{}, "FLUX ANALYSIS BOUNDS DIMENSION DOES NOT MATCH GRID DIMENSION");

    try expectFluxRejected("e_min", -0.1, "FLUX ANALYSIS E_MIN MUST BE NON-NEGATIVE");

    try expectFluxRejected("e_max", 0.1, "FLUX ANALYSIS E_MAX MUST BE GREATER THAN E_MIN");

    try expectFluxRejected("asymptotic_offset", 1, "FLUX ANALYSIS ASYMPTOTIC OFFSET MUST BE LESS THAN E_MAX");

    try expectFluxRejected("npoint", 1, "FLUX ANALYSIS NPOINT MUST BE AT LEAST 2");

    var opt = valid;

    opt.flux_analysis = flux;

    opt.flux_analysis.?.logarithmic, opt.flux_analysis.?.e_min = .{ true, 0 };

    try expectRejected(opt, "LOGARITHMIC FLUX ANALYSIS REQUIRES POSITIVE E_MIN");

    opt.flux_analysis, opt.potential = .{ flux, .{ .time_linear = .{} } };

    try expectRejected(opt, "ENERGY-RESOLVED FLUX ANALYSIS IS NOT SUPPORTED FOR TIME-DEPENDENT POTENTIALS");

    opt = cylindrical;

    opt.grid.cylindrical, opt.flux_analysis, opt.initial_conditions.momentum = .{ false, flux, &.{ 1, 0.1 } };

    try expectRejected(opt, "FLUX ANALYSIS REQUIRES ONLY THE FIRST MOMENTUM COORDINATE TO BE NON-ZERO");
}

// Rejects partial waves without a flux, a step, or a surface at a positive distance, and an angular momentum on a grid with more than one coordinate. The centrifugal potential belongs to a distance from the center, which only a single coordinate can represent.
test "Partial Waves and Angular Momenta Without a Single Radial Coordinate and a Flux Analysis Are Rejected" {
    var opt = valid;

    opt.partial_waves = .{};

    try expectRejected(opt, "PARTIAL WAVES REQUIRE FLUX ANALYSIS TO BE CONFIGURED");

    opt.flux_analysis, opt.partial_waves = .{ flux, .{ .step = 0 } };

    try expectRejected(opt, "PARTIAL WAVES STEP MUST BE GREATER THAN 0");

    opt.partial_waves = .{ .log_interval = 0 };

    try expectRejected(opt, "PARTIAL WAVES LOG INTERVAL MUST BE GREATER THAN 0");

    opt.partial_waves, opt.flux_analysis.?.flux_bounds = .{ .{}, &.{.{ -4, 0 }} };

    try expectRejected(opt, "PARTIAL WAVES REQUIRE POSITIVE FLUX BOUND");

    opt = cylindrical;

    opt.grid.cylindrical, opt.partial_waves = .{ false, .{} };

    try expectRejected(opt, "PARTIAL WAVES REQUIRE EXACTLY 1 GRID DIMENSION");

    opt.partial_waves, opt.j_quantum_number = .{ null, 1 };

    try expectRejected(opt, "NONZERO J QUANTUM NUMBER REQUIRES EXACTLY 1 GRID DIMENSION");

    opt.j_quantum_number, opt.rotational_coupling = .{ 0, true };

    try expectRejected(opt, "ROTATIONAL COUPLING REQUIRES EXACTLY 1 GRID DIMENSION");
}

// Rejects cylindrical grids whose last coordinate cannot be the distance from the axis. The radial axis is extended symmetrically to negative values, so its bounds, the absorbing boundaries, and the flux surfaces must be symmetric about zero and the packet must be centered on the axis without a radial momentum.
test "Cylindrical Grids Without a Symmetric Radial Coordinate Are Rejected" {
    var opt = valid;

    opt.grid.cylindrical = true;

    try expectRejected(opt, "CYLINDRICAL SIMULATION REQUIRES AT LEAST 2 GRID DIMENSIONS");

    opt.j_quantum_number = 1;

    try expectRejected(opt, "CYLINDRICAL SIMULATION DOES NOT SUPPORT NONZERO J QUANTUM NUMBER");

    opt = cylindrical;

    opt.grid.bounds = &.{ .{ -8, 8 }, .{ 0, 8 } };

    try expectRejected(opt, "CYLINDRICAL SIMULATION REQUIRES SYMMETRIC RADIAL GRID BOUNDS");

    opt = cylindrical;

    opt.initial_conditions.position = &.{ 1, 1 };

    try expectRejected(opt, "CYLINDRICAL SIMULATION REQUIRES RADIAL POSITION TO BE ZERO");

    opt = cylindrical;

    opt.initial_conditions.momentum = &.{ 0, 1 };

    try expectRejected(opt, "CYLINDRICAL SIMULATION REQUIRES RADIAL MOMENTUM TO BE ZERO");

    opt = cylindrical;

    opt.absorbing_potential = .{ .bounds = &.{ .{ -6, 6 }, .{ -5, 6 } } };

    try expectRejected(opt, "CYLINDRICAL SIMULATION REQUIRES SYMMETRIC RADIAL ABSORBING POTENTIAL BOUNDS");

    opt.absorbing_potential, opt.flux_analysis = .{ null, flux };

    opt.flux_analysis.?.flux_bounds = &.{ .{ -4, 4 }, .{ -4, 5 } };

    try expectRejected(opt, "CYLINDRICAL SIMULATION REQUIRES SYMMETRIC RADIAL FLUX BOUNDS");
}

// Rejects potentials that cannot be used on a grid: an ab initio potential, whose energies are known only along trajectories, a custom matrix that is not square, and one that is not symmetric. The last two would describe no physical Hamiltonian, and an asymmetric one would not conserve the norm.
test "Ab Initio, Non-Square, and Asymmetric Potentials Are Rejected" {
    const system = zinq.molecular_system.System{ .atoms = &.{.{ .element = "He", .coordinates = .{ 0, 0, 0 } }} };

    const hartree_fock = zinq.potential.Options{ .ab_initio = .{ .hartree_fock = .{ .system = system, .basis = "builtin:sto-3g" } } };

    try expectFieldRejected("potential", hartree_fock, "AB INITIO POTENTIAL IS NOT SUPPORTED FOR QUANTUM DYNAMICS");

    var opt = valid;

    opt.potential = .{ .custom = .{ .matrix = &.{ &.{ "r1", "0" }, &.{"0"} }, .ndim = 1 } };

    try expectFailure(opt, "POTENTIAL MATRIX MUST BE SQUARE BUT ROW 2 OF 2 HAS 1 ELEMENTS");

    opt.potential = .{ .custom = .{ .matrix = &.{ &.{ "r1", "0.1" }, &.{ "0.2", "r1" } }, .ndim = 1 } };

    try expectFailure(opt, "CUSTOM POTENTIAL ELEMENTS (0, 1) AND (1, 0) ARE NOT FINITE OR NOT SYMMETRIC");
}

/// Expects the run of an input that passes the validation to fail with the message.
fn expectFailure(opt: zinq.quantum_dynamics.Options, message: []const u8) !void {
    try zinq.validation.checkInvalidInput(opt);

    var buffer: [512]u8 = undefined;

    var writer = std.Io.Writer.fixed(&buffer);

    zinq.read_write.log_capture = &writer;
    defer zinq.read_write.log_capture = null;

    var res = zinq.quantum_dynamics.run(f64, std.testing.io, opt, false, gpa) catch {
        return try std.testing.expectEqualStrings(message, writer.buffered());
    };

    res.deinit(gpa);

    return error.TestUnexpectedResult;
}

/// Expects the valid input to be rejected with the message after one of its options is replaced.
fn expectFieldRejected(comptime field: []const u8, value: @FieldType(zinq.quantum_dynamics.Options, field), message: []const u8) !void {
    var opt = valid;

    @field(opt, field) = value;

    try expectRejected(opt, message);
}

/// Expects the valid flux analysis to be rejected with the message after one of its options is replaced.
fn expectFluxRejected(comptime field: []const u8, value: @FieldType(@TypeOf(flux.?), field), message: []const u8) !void {
    var opt = valid;

    opt.flux_analysis = flux;

    @field(opt.flux_analysis.?, field) = value;

    try expectRejected(opt, message);
}

/// Expects the validation to reject the input with exactly the given message.
fn expectRejected(opt: zinq.quantum_dynamics.Options, message: []const u8) !void {
    var buffer: [512]u8 = undefined;

    var writer = std.Io.Writer.fixed(&buffer);

    zinq.read_write.log_capture = &writer;
    defer zinq.read_write.log_capture = null;

    try std.testing.expectError(error.InvalidInput, zinq.validation.checkInvalidInput(opt));

    try std.testing.expectEqualStrings(message, writer.buffered());
}
