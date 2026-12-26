//! Tests that inconsistent quantum dynamics inputs are rejected with the message naming their cause and that valid ones are accepted.

const std = @import("std");
const zinq = @import("zinq");

const changed = @import("../support.zig").changed;
const expectAccepted = @import("../support.zig").expectAccepted;
const expectError = @import("../support.zig").expectError;
const expectRejections = @import("../support.zig").expectRejections;
const expectRunFailures = @import("../support.zig").expectRunFailures;
const solve = @import("../support.zig").solve;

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

/// Valid analysis of the flux through a box that is symmetric about the axis of the cylindrical input.
const box: @TypeOf(flux) = .{
    .flux_bounds = &.{ .{ -4, 4 }, .{ -5, 5 } },
    .e_min = 0.1,
    .e_max = 1,
    .npoint = 5,
};

/// Valid cylindrical input with an analysis of the flux through the box.
const scattering = changed(cylindrical, .{ .flux_analysis = box });

// Guards against checks that are too strict.
test "Minimal Input and Consistent Scattering, Eigenstate, and Cylindrical Inputs Pass the Validation" {
    const changes = .{
        .{},
        .{
            .initial_conditions = .{ .momentum = &.{-1} },
            .absorbing_potential = .{ .bounds = &.{.{ -8, 6 }}, .stop_norm = 0.1, .track_population = true },
            .flux_analysis = flux,
            .partial_waves = .{ .max = 3, .step = 2 },
            .spectrum = .{ .padding = 8 },
            .adiabatic = true,
            .rotational_coupling = true,
        },
        .{
            .imaginary = .{ .nstate = 3 },
            .write = .{ .position = "r.mat", .wavefunction = "w.mat" },
        },
    };

    try expectAccepted(valid, changes);

    try expectAccepted(scattering, .{.{}});
}

// A momentum above pi divided by the grid spacing would appear as a different one.
test "Invalid Time Steps, Masses, Grids, and Momenta beyond the Grid Limit Are Rejected" {
    const nan, const inf = .{ std.math.nan(f64), std.math.inf(f64) };

    try expectRejections(valid, .{
        .{ "TIME STEP MUST BE FINITE AND GREATER ", .{ .time_step = 0 } },
        .{ "TIME STEP MUST BE FINITE AND GREATER", .{ .time_step = -1 } },
        .{ "TIME STEP MUST BE FINITE AND GREATE", .{ .time_step = nan } },
        .{ "TIME STEP MUST BE FINITE AND GREATE", .{ .time_step = inf } },
        .{ "MASS MUST BE FINITE AND GREATER THAN 0", .{ .mass = &.{0} } },
        .{ "MASS VECTOR MUST HAVE THE SAME LE", .{ .mass = &.{ 1, 1 } } },
        .{ "LOG INTERVAL MUST BE GREATER THAN ", .{ .log_interval = 0 } },
        .{ "GRID POINT COUNT MUST BE AT", .{ .grid = .{ .npoint = 1 } } },
        .{ "GRID POINT COUNT 48 MUST B", .{ .grid = .{ .npoint = 48 } } },
        .{ "GRID BOUNDS MUST NOT BE ", .{ .grid = .{ .bounds = &.{} } } },

        .{ "GRID BOUNDS MIN MUST BE FINITE AND LESS THAN MAX", .{ .grid = .{ .bounds = &.{.{ 8, 8 }} } } },
        .{ "GRID BOUNDS MIN MUST BE FINITE AND LESS THAN ", .{ .grid = .{ .bounds = &.{.{ -8, inf }} } } },
        .{ "INITIAL MOMENTUM EXCEEDS ", .{ .initial_conditions = .{ .momentum = &.{-2 * std.math.pi} } } },
    });
}

// The dimension and the states of the potential are known only when it is created, so errors in them appear at the start of the run.
test "Initial Packets That Do Not Fit the Grid or the Potential Are Rejected" {
    try expectRejections(valid, .{
        .{ "INITIAL POSITION VECTOR MUST NOT BE EM", .{ .initial_conditions = .{ .position = &.{} }, .mass = &.{} } },
        .{ "INITIAL MOMENTUM AND POSITION VECTORS MUST HAV", .{ .initial_conditions = .{ .momentum = &.{ 0, 0 } } } },
        .{ "INITIAL GAMMA VECTOR MUST HAVE THE SAME LENGTH AS", .{ .initial_conditions = .{ .gamma = &.{ 1, 1 } } } },
        .{ "INITIAL GAMMA VALUES MUST BE FINITE AND GREATER THAN 0", .{ .initial_conditions = .{ .gamma = &.{0} } } },
        .{ "INITIAL CONDITIONS DIMENSION DOES NOT MATCH ", .{ .grid = .{ .bounds = &.{ .{ -8, 8 }, .{ -8, 8 } } } } },
    });

    try expectRunFailures(valid, .{
        .{ "POTENTIAL DIMENSION 2 DOES NOT MATCH THE 1 DIMENSIONS OF THE ", .{ .potential = .{ .henon_heiles = .{} } } },
        .{ "REQUESTED ELECTRONIC STATE EXCEEDS NUMBER OF AVAILABLE STATES", .{ .initial_conditions = .{ .state = 1 } } },
        .{ "INITIAL WAVEPACKET WITH GRID NORM 0e0 CANNOT BE NORM", .{ .initial_conditions = .{ .position = &.{1e3} } } },
    });
}

// Such a boundary would absorb nothing or stop the propagation never or immediately.
test "Invalid Absorbing Boundaries and Spectrum Windows Are Rejected" {
    try expectRejections(changed(valid, .{ .absorbing_potential = .{ .bounds = &.{.{ -6, 6 }} } }), .{
        .{ "ABSORBING POTENTIAL BOUNDS DI", .{ .absorbing_potential = .{ .bounds = &.{ .{ -6, 6 }, .{ -6, 6 } } } } },
        .{ "ABSORBING POTENTIAL BOUNDS MUST LIE WITHIN ", .{ .absorbing_potential = .{ .bounds = &.{.{ -9, 6 }} } } },
        .{ "ABSORBING POTENTIAL BOUNDS MUST LIE WITHIN ", .{ .absorbing_potential = .{ .bounds = &.{.{ -6, 9 }} } } },
        .{ "ABSORBING POTENTIAL BOUNDS MUST LIE WITHIN ", .{ .absorbing_potential = .{ .bounds = &.{.{ 6, -6 }} } } },
        .{ "ABSORBING POTENTIAL STOP_NORM MUST BE BETWEEN 0 AND 1", .{ .absorbing_potential = .{ .stop_norm = 0 } } },
        .{ "ABSORBING POTENTIAL STOP_NORM MUST BE BETWEEN 0 AND 1", .{ .absorbing_potential = .{ .stop_norm = 1 } } },

        .{ "ABSORBING POTENTIAL EXPONENT MUST BE GREATER THAN 0", .{ .absorbing_potential = .{ .exponent = 0 } } },
    });

    try expectRejections(valid, .{
        .{ "SPECTRUM THRESHOLD MUST BE BETWEEN 0 AND 1", .{ .spectrum = .{ .threshold = 0 } } },
        .{ "SPECTRUM THRESHOLD MUST BE BETWEEN 0 AND 1", .{ .spectrum = .{ .threshold = 1 } } },
    });
}

// Excited states decay instead of oscillate in imaginary time, and a potential that changes with time has no eigenstates.
test "Imaginary Time with Missing Iterations or Real-Time Options Is Rejected" {
    try expectRejections(changed(valid, .{ .imaginary = .{} }), .{
        .{ "ITP STATE AND ITERATION COUNTS MUST BE GREATER THAN 0", .{ .iterations = 0 } },
        .{ "ITP STATE AND ITERATION COUNTS MUST BE ", .{ .imaginary = .{ .nstate = 0 } } },
        .{ "ITP TOLERANCE MUST BE FINITE AND POS", .{ .imaginary = .{ .tolerance = 0 } } },
        .{ "ITP EIGENSTATE SEARCH REQUIRES A", .{ .potential = .{ .time_linear = .{} } } },
        .{ "FLUX AND SPECTRUM ANALYSIS REQUIRE REAL-TIME PROPAGAT", .{ .spectrum = .{} } },
        .{ "FLUX AND SPECTRUM ANALYSIS REQUIRE REAL-TIME PR", .{ .flux_analysis = flux } },

        .{ "ABSORBING POTENTIAL IS ONLY SUPPORTED FOR REAL-TIME PROPAGATION", .{ .absorbing_potential = .{ .bounds = &.{.{ -6, 6 }} } } },
    });
}

// The energy must be conserved, and the probability refers to a collision along the first coordinate.
test "Flux Analyses with Invalid Surfaces, Energies, Potentials, or Momenta Are Rejected" {
    try expectRejections(changed(valid, .{ .flux_analysis = flux }), .{
        .{ "FLUX BOUNDS MUST LIE WITHIN G", .{ .flux_analysis = .{ .flux_bounds = &.{.{ -9, 4 }} } } },
        .{ "FLUX BOUNDS MUST LIE WITHIN G", .{ .flux_analysis = .{ .flux_bounds = &.{.{ -4, 8 }} } } },
        .{ "FLUX BOUNDS MUST LIE WITHIN G", .{ .flux_analysis = .{ .flux_bounds = &.{.{ 4, -4 }} } } },
        .{ "FLUX ANALYSIS BOUNDS DIMENSION DOES NOT", .{ .flux_analysis = .{ .flux_bounds = &.{} } } },
        .{ "FLUX ANALYSIS E_MAX MUST BE GREATER THAN E_MIN", .{ .flux_analysis = .{ .e_max = 0.1 } } },
        .{ "FLUX ANALYSIS ASYMPTOTIC OFFSET MUST", .{ .flux_analysis = .{ .asymptotic_offset = 1 } } },
        .{ "LOGARITHMIC FLUX ANALYSIS R", .{ .flux_analysis = .{ .logarithmic = true, .e_min = 0 } } },
        .{ "ENERGY-RESOLVED FLUX ANALYSIS IS NOT SUPPORT", .{ .potential = .{ .time_linear = .{} } } },

        .{ "FLUX ANALYSIS E_MIN MUST BE NON-NEGAT", .{ .flux_analysis = .{ .e_min = -0.1 } } },
        .{ "FLUX ANALYSIS NPOINT MUST BE AT LEAST 2", .{ .flux_analysis = .{ .npoint = 1 } } },
    });

    try expectRejections(scattering, .{
        .{ "FLUX ANALYSIS REQUIRES ONLY THE", .{ .grid = .{ .cylindrical = false }, .initial_conditions = .{ .momentum = &.{ 1, 0.1 } } } },
    });
}

// The centrifugal potential belongs to a distance from the center, which only a single coordinate can represent.
test "Partial Waves and Angular Momenta Without a Single Radial Coordinate and a Flux Analysis Are Rejected" {
    try expectRejections(valid, .{
        .{ "PARTIAL WAVES REQUIRE FLUX ANALYSIS TO BE CONFIGURED", .{ .partial_waves = .{} } },
    });

    try expectRejections(changed(valid, .{ .flux_analysis = flux }), .{
        .{ "PARTIAL WAVES STEP MUST BE GREATER THAN 0", .{ .partial_waves = .{ .step = 0 } } },
        .{ "PARTIAL WAVES LOG INTERVAL MUST B", .{ .partial_waves = .{ .log_interval = 0 } } },

        .{ "PARTIAL WAVES REQUIRE POSITIVE FLUX BOUND", .{ .partial_waves = .{}, .flux_analysis = .{ .flux_bounds = &.{.{ -4, 0 }} } } },
    });

    try expectRejections(changed(cylindrical, .{ .grid = .{ .cylindrical = false } }), .{
        .{ "PARTIAL WAVES REQUIRE EXACTLY 1 GRID DIMENSION", .{ .partial_waves = .{} } },
        .{ "NONZERO J QUANTUM NUMBER REQUIRES EXACTLY 1 G", .{ .j_quantum_number = 1 } },
        .{ "ROTATIONAL COUPLING REQUIRES EXACTLY 1 ", .{ .rotational_coupling = true } },
    });
}

// The radial axis is extended symmetrically to negative values, and the packet must be centered on it.
test "Cylindrical Grids Without a Symmetric Radial Coordinate Are Rejected" {
    try expectRejections(changed(valid, .{ .grid = .{ .cylindrical = true } }), .{
        .{ "CYLINDRICAL SIMULATION REQUIRES AT LEAST 2 GRID DIMENSIONS", .{} },
        .{ "CYLINDRICAL SIMULATION DOES NOT SUP", .{ .j_quantum_number = 1 } },
    });

    try expectRejections(cylindrical, .{
        .{ "CYLINDRICAL SIMULATION REQUIRES SYMMETRIC RADIAL GRID BOU", .{ .grid = .{ .bounds = &.{ .{ -8, 8 }, .{ 0, 8 } } } } },
        .{ "CYLINDRICAL SIMULATION REQUIRES RADIAL POSITION TO BE ZERO", .{ .initial_conditions = .{ .position = &.{ 1, 1 } } } },
        .{ "CYLINDRICAL SIMULATION REQUIRES RADIAL MOMENTUM TO BE ZERO", .{ .initial_conditions = .{ .momentum = &.{ 0, 1 } } } },

        .{ "CYLINDRICAL SIMULATION REQUIRES SYMMETRIC RADIAL AB", .{ .absorbing_potential = .{ .bounds = &.{ .{ -6, 6 }, .{ -5, 6 } } } } },
    });

    try expectRejections(scattering, .{
        .{ "CYLINDRICAL SIMULATION REQUIRES SYMMETRIC RADIAL FLU", .{ .flux_analysis = .{ .flux_bounds = &.{ .{ -4, 4 }, .{ -4, 5 } } } } },
    });
}

// Ab initio energies are known only along trajectories, and an asymmetric matrix would not conserve the norm.
test "Ab Initio, Non-Square, and Asymmetric Potentials Are Rejected" {
    const system = zinq.molecular_system.System{ .atoms = &.{.{ .element = "He", .coordinates = .{ 0, 0, 0 } }} };

    const hartree_fock = zinq.potential.Options{ .ab_initio = .{ .hartree_fock = .{ .system = system, .basis = "builtin:sto-3g" } } };

    try expectRejections(valid, .{
        .{ "AB INITIO POTENTIAL IS NOT SUPPORTED FOR QUANTUM DYNAMICS", .{ .potential = hartree_fock } },
    });

    try expectRunFailures(valid, .{
        .{ "CUSTOM POTENTIAL ELEM", .{ .potential = .{ .custom = .{ .matrix = &.{ &.{ "r1", "0.1" }, &.{ "0.2", "r1" } }, .ndim = 1 } } } },
    });

    const opt = changed(valid, .{ .potential = .{ .custom = .{ .matrix = &.{ &.{ "r1", "0" }, &.{"0"} }, .ndim = 1 } } });

    try zinq.validation.checkInvalidInput(opt);

    try expectError(error.NonSquareMatrix, "POTENTIAL MATRIX MUST BE SQUARE BUT ROW 2 OF 2 HAS 1 ELEMENTS", solve, .{opt});
}
