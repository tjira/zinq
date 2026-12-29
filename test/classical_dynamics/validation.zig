//! Tests that inconsistent classical dynamics inputs are rejected with the message naming their cause and that valid ones are accepted.

const std = @import("std");
const zinq = @import("zinq");

const changed = @import("../support.zig").changed;
const expectAccepted = @import("../support.zig").expectAccepted;
const expectFailure = @import("../support.zig").expectFailure;
const expectRejected = @import("../support.zig").expectRejected;
const expectRejections = @import("../support.zig").expectRejections;
const expectRunFailures = @import("../support.zig").expectRunFailures;
const h2 = @import("../molecules.zig").h2;

/// Valid input in a model potential from which most rejected inputs differ in the tested options only.
const valid = zinq.classical_dynamics.Options{
    .potential = .{ .tully_1 = .{} },
    .initial_conditions = .{ .position = &.{-1}, .momentum = &.{20} },
    .mass = &.{2000},
    .iterations = 1,
    .time_step = 1,
    .trajectories = 2,
};

/// Hartree-Fock calculation of the hydrogen molecule used by the ab initio potentials.
const hartree_fock = zinq.hartree_fock.Options{ .system = .{ .atoms = &h2 }, .basis = "builtin:sto-3g" };

/// Hartree-Fock calculation of the same molecule with analytic gradients.
const hf_gradient = changed(hartree_fock, .{ .gradient = .{ .analytic = .{} } });

/// Valid configuration interaction surfaces with everything that nonadiabatic dynamics needs.
const ci = zinq.configuration_interaction.Options{
    .hartree_fock = hartree_fock,
    .space = .{ .cas = .{ .active_electrons = 2, .active_orbitals = 2, .spin_penalty = 1 } },
    .nstate = 2,
    .gradient = .{ .analytic = .{} },
    .nacv = .{ .numeric = .{} },
};

/// Valid ab initio input with thermal momenta.
const molecular = zinq.classical_dynamics.Options{
    .potential = .{ .ab_initio = .{ .configuration_interaction = ci } },
    .initial_conditions = .{ .distribution = .{ .maxwell_boltzmann = .{} } },
    .iterations = 1,
    .time_step = 1,
    .trajectories = 2,
};

// Guards against checks that are too strict.
test "Minimal, Thermostated, Nonadiabatic, and Ab Initio Inputs Pass the Validation" {
    const changes = .{
        .{},
        .{
            .initial_conditions = .{ .distribution = .{ .wigner = .{ .gamma = &.{1} } } },
            .thermostat = .{ .langevin = .{ .gamma = 0, .temperature = 0 } },
        },
        .{
            .adiabatic = false,
            .nonadiabatic = .{ .surface_hopping = .{ .landau_zener = .{} } },
        },
    };

    try expectAccepted(valid, changes);

    const electronic = comptime .{
        .{},
        .{
            .nonadiabatic = ehrenfest(.{}),
            .write = .{ .state_coefficient = "c.mat" },
        },
        .{
            .nonadiabatic = hopping(.{ .alpha = 0.1, .reflect_frustrated = true }),
            .write = .{ .state_coefficient = "c.mat" },
        },
    };

    inline for (.{ valid, molecular }) |opt| try expectAccepted(opt, electronic);
}

// The dimension and the states of the potential are known only when it is created, so errors in them appear at the start of the run.
test "Invalid Steps, Counts, Masses, and Initial Vectors Are Rejected" {
    const nan, const inf = .{ std.math.nan(f64), std.math.inf(f64) };

    try expectRejections(valid, .{
        .{ "TIME STEP MUST BE GREATER ", .{ .time_step = 0 } },
        .{ "TIME STEP MUST BE GREATER", .{ .time_step = -1 } },
        .{ "TIME STEP MUST BE GREATE", .{ .time_step = nan } },
        .{ "TIME STEP MUST BE GREATE", .{ .time_step = inf } },
        .{ "NUMBER OF TRAJECTORIES ", .{ .trajectories = 0 } },
        .{ "LOG INTERVAL MUST BE GR", .{ .log_interval = 0 } },
        .{ "MASS VECTOR MUST BE PROVIDED", .{ .mass = null } },
        .{ "MASS MUST BE GREATER THAN 0", .{ .mass = &.{0} } },
        .{ "MASS VECTOR MUST HAVE ", .{ .mass = &.{ 1, 1 } } },

        .{ "INITIAL POSITION VECTOR MUST BE PROVI", .{ .initial_conditions = .{ .position = null, .momentum = null } } },
        .{ "INITIAL MOMENTUM AND POSITION VECTORS MUST HAVE T", .{ .initial_conditions = .{ .momentum = &.{ 1, 1 } } } },
        .{ "INITIAL POSITION VECTOR MUST NOT BE EMPTY", .{ .initial_conditions = .{ .position = &.{} }, .mass = &.{} } },
    });

    try expectRunFailures(valid, .{
        .{ "INPUT VECTOR OF LENGTH 1 DOES NOT MATCH THE 2 DIMENSIONS OF T", .{ .potential = .{ .henon_heiles = .{} } } },
        .{ "REQUESTED ELECTRONIC STATE EXCEEDS NUMBER OF AVAILABLE STATES", .{ .initial_conditions = .{ .state = 2 } } },
    });
}

// The widths of a packet have no temperature, and a model potential has no molecule with vibrations.
test "Invalid Thermal and Wigner Distributions in Model Potentials Are Rejected" {
    const hf = zinq.potential.AbInitioOptions{ .hartree_fock = hartree_fock };

    try expectRejections(valid, .{
        .{ "MAXWELL-BOLTZMANN TEMPERAT", .{ .initial_conditions = .{ .distribution = .{ .maxwell_boltzmann = .{ .temperature = -1 } } } } },
        .{ "GAMMA AND METHOD MUST NOT ", .{ .initial_conditions = .{ .distribution = .{ .wigner = .{ .gamma = &.{1}, .method = hf } } } } },
        .{ "EITHER GAMMA OR METHOD MUST BE SPECIFIED FOR WIGNER SAMP", .{ .initial_conditions = .{ .distribution = .{ .wigner = .{} } } } },
        .{ "TEMPERATURE IS NOT S", .{ .initial_conditions = .{ .distribution = .{ .wigner = .{ .gamma = &.{1}, .temperature = 300 } } } } },
        .{ "WIGNER TEMPERATURE MUST", .{ .initial_conditions = .{ .distribution = .{ .wigner = .{ .method = hf, .temperature = -1 } } } } },
        .{ "WIGNER GAMMA VALUES MUST BE GREATER THAN", .{ .initial_conditions = .{ .distribution = .{ .wigner = .{ .gamma = &.{0} } } } } },
        .{ "WIGNER GAMMA VECTOR MUST HAVE THE S", .{ .initial_conditions = .{ .distribution = .{ .wigner = .{ .gamma = &.{ 1, 1 } } } } } },

        .{ "WIGNER GAMMA VECTOR MUST NOT BE EMPTY", .{ .initial_conditions = .{ .distribution = .{ .wigner = .{ .gamma = &.{} } } } } },
    });

    try expectRejections(changed(valid, .{ .initial_conditions = .{ .position = null, .momentum = null } }), .{
        .{ "AB INITIO METHOD FOR WIGNER SAMPLING IS NO", .{ .initial_conditions = .{ .distribution = .{ .wigner = .{ .method = hf } } } } },
    });
}

// Positions, momenta, and widths follow from the vibrations of exactly one state of the same molecule.
test "Invalid Wigner Distributions of Molecules Are Rejected" {
    try expectRejections(molecular, .{
        .{ "GAMMA VECTOR IS NOT SUPPORTED FOR AB INI", .{ .initial_conditions = .{ .distribution = .{ .wigner = .{ .gamma = &.{1} } } } } },
        .{ "INITIAL POSITION MUS", .{ .initial_conditions = .{ .distribution = .{ .wigner = .{} }, .position = &.{ 0, 0, 0, 0, 0, 1 } } } },
        .{ "INITIAL MOMENTUM MUS", .{ .initial_conditions = .{ .distribution = .{ .wigner = .{} }, .momentum = &.{ 0, 0, 0, 0, 0, 1 } } } },
    });

    const casscf = zinq.casscf.Options{
        .hartree_fock = hartree_fock,
        .active_electrons = 2,
        .active_orbitals = 2,
        .hessian = .{ .numeric = .{} },
        .nacv = .{ .numeric = .{} },
        .nstate = 2,
    };

    try zinq.validation.checkInvalidInput(sampledWith(vibrating(.{})));

    const rows = [_]struct { []const u8, zinq.potential.AbInitioOptions }{
        .{ "HESSIAN MUST BE CONFIGURED IN ELECTRONIC STRUCTURE METHOD FO", vibrating(.{ .hessian = null }) },
        .{ "WIGNER SAMPLING REQUIRE", vibrating(.{ .hessian = .{ .numeric = .{ .states = &.{ 0, 1 } } } }) },
        .{ "GRADIENT MUST NOT BE SPECIFIED IN ELECTRONI", vibrating(.{ .gradient = .{ .analytic = .{} } }) },
        .{ "GRADIENT MUST NOT BE SPECIFIED IN HARTREE-FOCK F", vibrating(.{ .hartree_fock = hf_gradient }) },
        .{ "NACV MUST NOT BE SPECIFIED IN ELECTRONIC STRUCTU", vibrating(.{ .nacv = .{ .numeric = .{} } }) },
        .{ "NACV MUST NOT BE SPECIFIED IN ELECTRONIC STRUCTURE FOR WIGNER SAMPLING", .{ .casscf = casscf } },
    };

    for (rows) |row| try expectRejected(sampledWith(row[1]), row[0]);

    const change = .{
        .system = .{ .atoms = &.{.{ .element = "He", .coordinates = .{ 0, 0, 0 } }} },
        .hessian = .{ .numeric = .{} },
    };

    const helium = changed(hartree_fock, change);

    const opt = sampledWith(.{ .hartree_fock = helium });

    try zinq.validation.checkInvalidInput(opt);

    try expectFailure(opt, "WIGNER REFERENCE ATOMS MUST MATCH THE DYNAMICS POTENTIAL IN NUMBER, ELEMENT, AND ORDER");
}

// The dynamics chooses the states itself, and only adiabatic ones exist.
test "Ab Initio Potentials with Missing Gradients or Unsupported Calculations Are Rejected" {
    try expectRejections(molecular, .{
        .{ "MASS VECTOR MUST NOT BE PROVIDED FOR AB INITIO POTENTIAL", .{ .mass = &.{1} } },
        .{ "DIABATIC SIMULATION IS NOT SUPPORTED FOR AB INITIO ", .{ .adiabatic = false } },
        .{ "FREQUENCY CALCULATION IS N", .{ .potential = surface(.{ .frequency = .{} }) } },
        .{ "GRADIENT CALCULATION IS MA", .{ .potential = surface(.{ .gradient = null }) } },

        .{ "GEOMETRY OPTIMIZATION IS NOT SUPPO", .{ .potential = surface(.{ .optimize = .{ .bfgs = .{} } }) } },
        .{ "HESSIAN CALCULATION IS NOT SUPPO", .{ .potential = surface(.{ .hessian = .{ .numeric = .{} } }) } },
        .{ "AT LEAST 2 STATES ARE REQUIRED FOR NACV CALCULATION", .{ .potential = surface(.{ .nstate = 1 }) } },

        .{ "GRADIENT STATE MUST NOT BE SPECIFIED FOR ", .{ .potential = surface(.{ .gradient = .{ .analytic = .{ .states = &.{0} } } }) } },
        .{ "NACV PAIRS MUST NOT BE SPECIFIED FOR AB", .{ .potential = surface(.{ .nacv = .{ .numeric = .{ .pairs = &.{.{ 0, 1 }} } } }) } },
    });

    const mp2 = zinq.moller_plesset.Options{ .hartree_fock = hartree_fock, .order = 2, .gradient = .{ .analytic = .{} } };

    try expectRejections(changed(molecular, .{ .initial_conditions = .{ .state = 2 } }), .{
        .{ "REQUESTED ELECTRONIC STATE EXCEEDS NUMBER OF ELECTRONIC STATES", .{} },

        .{ "REQUESTED ELECTRONIC STATE IS NOT SUPPORTED FOR HARTRE", .{ .potential = .{ .ab_initio = .{ .hartree_fock = hf_gradient } } } },
        .{ "REQUESTED ELECTRONIC STATE IS NOT SUPPORTED FOR MOLLER-PLESS", .{ .potential = .{ .ab_initio = .{ .moller_plesset = mp2 } } } },
    });
}

// States of another spin would cross those of interest and exchange their order.
test "Nonadiabatic Dynamics Without Several Ab Initio States of One Spin or Their Couplings Is Rejected" {
    const coupled = comptime changed(molecular, .{ .nonadiabatic = ehrenfest(.{}) });

    try expectRejections(coupled, .{
        .{ "TRUNCATED CI IS NOT SUP", .{ .potential = surface(.{ .space = .{ .excitations = .{ .levels = &.{ 1, 2 } } } }) } },
        .{ "ONLY SINGLET AND TRIPLET MULTIPLIC", .{ .potential = surface(.{ .space = .{ .cas = .{ .multiplicity = 5 } } }) } },
        .{ "FINITE POSITIVE SPIN PENALTY IS", .{ .potential = surface(.{ .space = .{ .cas = .{ .spin_penalty = null } } }) } },
        .{ "AT LEAST 2 STATES ARE REQUIRED FOR AB INITIO NONADIABATIC DYNAMICS", .{ .potential = surface(.{ .nstate = 1 }) } },
        .{ "ONLY NACV COUPLING IS SUPPORTED FOR AB INITIO", .{ .nonadiabatic = ehrenfest(.{ .coupling = .{ .hst = .{} } }) } },
        .{ "AB INITIO NONADIABATIC DYNAMICS IS ONLY S", .{ .potential = .{ .ab_initio = .{ .hartree_fock = hf_gradient } } } },

        .{ "NACV MUST BE CONFIGURED FOR AB INITIO EHRENFEST AND FSSH", .{ .potential = surface(.{ .nacv = null }) } },
    });
}

// Coupling vectors miss the explicit change of a potential with time, and the momentum can be reflected only along such a vector.
test "Invalid Surface Hopping and Ehrenfest Options Are Rejected" {
    try expectRejections(valid, .{
        .{ "TIME-DERIVATIVE COUPLING MUST BE EXPLICITLY PROVIDED FOR ADIABATIC EH", .{ .nonadiabatic = ehrenfest(.{ .coupling = null }) } },
        .{ "TIME-DERIVATIVE COUPLING MUST BE EXPLICITLY PROVIDED FOR ADIABATIC FSSH", .{ .nonadiabatic = hopping(.{ .coupling = null }) } },
        .{ "FRUSTRATED HOP REFLECTION REQUIR", .{ .nonadiabatic = hopping(.{ .coupling = .{ .hst = .{} }, .reflect_frustrated = true }) } },

        .{ "ELECTRONIC SUBSTEP COUNT MUST BE GREAT", .{ .nonadiabatic = ehrenfest(.{ .nstep = 0 }) } },
        .{ "NORM TOLERANCE MUST BE POSITI", .{ .nonadiabatic = ehrenfest(.{ .norm_tolerance = 0 }) } },
        .{ "ELECTRONIC SUBSTEP COUNT MUST BE GREATER", .{ .nonadiabatic = hopping(.{ .nstep = 0 }) } },
        .{ "NORM TOLERANCE MUST BE POSITIVE", .{ .nonadiabatic = hopping(.{ .norm_tolerance = 0 }) } },
        .{ "DECOHERENCE PARAMETER ALPHA MUST BE POSI", .{ .nonadiabatic = hopping(.{ .alpha = 0 }) } },
    });

    inline for (comptime .{ ehrenfest(.{}), hopping(.{}) }) |method| {
        const linear = comptime changed(valid, .{ .potential = .{ .time_linear = .{} }, .nonadiabatic = method });

        try expectRejections(linear, .{
            .{ "NACV TDC MISSES THE EXPLICIT TIME DEPENDENCE OF THE POTENTIAL, USE 'hst' OR 'npi' COUP", .{} },
            .{ "TIME-DERIVATIVE COUPLING IS NOT SUPPORTED FOR DIABATIC SIMULATIONS", .{ .adiabatic = false } },
        });
    }

    try expectRejections(changed(valid, .{ .adiabatic = false }), .{
        .{ "DECOHERENCE CORRECTION IS ONLY SUPPO", .{ .nonadiabatic = .{ .surface_hopping = .{ .fewest_switches = .{ .alpha = 0.1 } } } } },
        .{ "MULTI-STATE LANDAU-ZENER SEL", .{ .nonadiabatic = .{ .surface_hopping = .{ .landau_zener = .{ .multi_state = .nearest } } } } },
    });
}

// The energy must be conserved over the hops, and the Landau-Zener algorithm does not propagate coefficients.
test "Invalid Thermostats and Missing Electronic Coefficients Are Rejected" {
    try expectRejections(valid, .{
        .{ "TEMPERATURE MUST BE NON-NEGATIVE", .{ .thermostat = .{ .berendsen = .{ .tau = 1, .temperature = -1 } } } },
        .{ "TEMPERATURE MUST BE NON-NEGATIV", .{ .thermostat = .{ .langevin = .{ .gamma = 1, .temperature = -1 } } } },
        .{ "COUPLING CONSTANT TAU MUST BE P", .{ .thermostat = .{ .berendsen = .{ .tau = 0, .temperature = 300 } } } },
        .{ "FRICTION COEFFICIENT MUST BE ", .{ .thermostat = .{ .langevin = .{ .gamma = -1, .temperature = 300 } } } },
        .{ "STATE COEFFICIENT OUTPUT IS ONLY SUPPORTED WITH FEWEST", .{ .write = .{ .state_coefficient = "c.mat" } } },
    });

    try expectRejections(changed(valid, .{ .nonadiabatic = ehrenfest(.{}) }), .{
        .{ "THERMOSTATS ARE NOT SUPPORTED FOR NONADIABATIC DYNA", .{ .thermostat = .{ .langevin = .{ .gamma = 1, .temperature = 300 } } } },
    });

    try expectRejections(changed(valid, .{ .nonadiabatic = .{ .surface_hopping = .{ .landau_zener = .{} } } }), .{
        .{ "STATE COEFFICIENT OUTPUT IS ONLY SUPPORTED WITH FEWEST SWITCHES OR EHRENFE", .{ .stream = .{ .state_coefficient = "c.mat" } } },
    });
}

/// Returns the ab initio input with a Wigner distribution of the vibrations calculated by the method.
fn sampledWith(method: zinq.potential.AbInitioOptions) zinq.classical_dynamics.Options {
    return changed(molecular, .{ .initial_conditions = .{ .distribution = .{ .wigner = .{ .method = method } } } });
}

/// Returns Ehrenfest dynamics with coupling vectors after the change.
inline fn ehrenfest(comptime change: anytype) zinq.classical_dynamics.NonadiabaticOptions {
    return .{ .ehrenfest = changed(@as(zinq.ehrenfest_dynamics.Options, .{ .coupling = .{ .nacv = .{} } }), change) };
}

/// Returns fewest-switches surface hopping with coupling vectors after the change.
inline fn hopping(comptime change: anytype) zinq.classical_dynamics.NonadiabaticOptions {
    const valid_hopping = @FieldType(zinq.surface_hopping.Options, "fewest_switches"){ .coupling = .{ .nacv = .{} } };

    return .{ .surface_hopping = .{ .fewest_switches = changed(valid_hopping, change) } };
}

/// Returns the potential of the configuration interaction surfaces after the change.
inline fn surface(comptime change: anytype) zinq.potential.Options {
    return .{ .ab_initio = .{ .configuration_interaction = changed(ci, change) } };
}

/// Returns the calculation of the vibrations on the lowest configuration interaction surface after the change.
inline fn vibrating(comptime change: anytype) zinq.potential.AbInitioOptions {
    const valid_vibrations = changed(ci, .{ .gradient = null, .nacv = null, .hessian = .{ .numeric = .{} } });

    return .{ .configuration_interaction = changed(valid_vibrations, change) };
}
