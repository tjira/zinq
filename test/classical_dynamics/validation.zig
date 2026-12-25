//! Tests that inconsistent classical dynamics inputs are rejected with the message naming their cause and that valid ones are accepted.

const std = @import("std");
const zinq = @import("zinq");

const gpa = std.testing.allocator;

const Method = zinq.configuration_interaction.Options;

const Nonadiabatic = zinq.classical_dynamics.NonadiabaticOptions;

const FewestSwitches = @FieldType(zinq.surface_hopping.Options, "fewest_switches");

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
const hartree_fock = zinq.hartree_fock.Options{
    .system = .{ .atoms = &.{ .{ .element = "H", .coordinates = .{ 0, 0, 0 } }, .{ .element = "H", .coordinates = .{ 0, 0, 0.74 } } } },
    .basis = "builtin:sto-3g",
};

/// Hartree-Fock calculation of the same molecule with analytic gradients.
const hartree_fock_gradient = zinq.hartree_fock.Options{
    .system = hartree_fock.system,
    .basis = hartree_fock.basis,
    .gradient = .{ .analytic = .{} },
};

/// Valid configuration interaction surfaces with everything that nonadiabatic dynamics needs.
const ci = Method{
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

/// Valid fewest-switches surface hopping with coupling vectors.
const hopping = FewestSwitches{ .coupling = .{ .nacv = .{} } };

/// Valid Ehrenfest dynamics with coupling vectors.
const ehrenfest = zinq.ehrenfest_dynamics.Options{ .coupling = .{ .nacv = .{} } };

// Validates an input with the required options only, a thermostated one with Wigner sampling, and nonadiabatic inputs in both representations and on ab initio surfaces. All of them are consistent and must be accepted. This guards against checks that are too strict.
test "Minimal, Thermostated, Nonadiabatic, and Ab Initio Inputs Pass the Validation" {
    try zinq.validation.checkInvalidInput(valid);
    try zinq.validation.checkInvalidInput(molecular);

    var opt = valid;

    opt.thermostat = .{ .langevin = .{ .gamma = 0, .temperature = 0 } };

    opt.initial_conditions.distribution = .{ .wigner = .{ .gamma = &.{1} } };

    try zinq.validation.checkInvalidInput(opt);

    for ([_]zinq.classical_dynamics.Options{ valid, molecular }) |base| {
        opt = base;

        opt.nonadiabatic = .{ .ehrenfest = ehrenfest };

        opt.write.state_coefficient = "c.mat";

        try zinq.validation.checkInvalidInput(opt);

        opt.nonadiabatic = .{ .surface_hopping = .{ .fewest_switches = .{
            .coupling = .{ .nacv = .{} },
            .alpha = 0.1,
            .reflect_frustrated = true,
        } } };

        try zinq.validation.checkInvalidInput(opt);
    }

    opt = valid;

    opt.adiabatic, opt.nonadiabatic = .{ false, .{ .surface_hopping = .{ .landau_zener = .{} } } };

    try zinq.validation.checkInvalidInput(opt);
}

// Rejects time steps, counts, and masses that do not define trajectories, and vectors that do not have one value for every coordinate. The number of coordinates and states of the potential is known only when it is created, so inputs that do not fit to it are reported at the start of the run.
test "Invalid Steps, Counts, Masses, and Initial Vectors Are Rejected" {
    for ([_]f64{ 0, -1, std.math.nan(f64), std.math.inf(f64) }) |step| {
        try expectFieldRejected("time_step", step, "TIME STEP MUST BE GREATER THAN 0");
    }

    try expectFieldRejected("trajectories", 0, "NUMBER OF TRAJECTORIES MUST BE GREATER THAN 0");

    try expectFieldRejected("log_interval", 0, "LOG INTERVAL MUST BE GREATER THAN 0");

    try expectFieldRejected("mass", null, "MASS VECTOR MUST BE PROVIDED FOR MODEL POTENTIALS");

    try expectFieldRejected("mass", &.{0}, "MASS MUST BE GREATER THAN 0");

    try expectFieldRejected("mass", &.{ 1, 1 }, "MASS VECTOR MUST HAVE THE SAME LENGTH AS POSITION VECTOR");

    const missing, const lengths = .{
        "INITIAL POSITION VECTOR MUST BE PROVIDED FOR MODEL POTENTIALS",

        "INITIAL MOMENTUM AND POSITION VECTORS MUST HAVE THE SAME LENGTH",
    };

    try expectFieldRejected("initial_conditions", .{}, missing);

    try expectFieldRejected("initial_conditions", .{ .position = &.{1}, .momentum = &.{ 1, 1 } }, lengths);

    var opt = valid;

    opt.mass, opt.initial_conditions.position = .{ &.{}, &.{} };

    try expectRejected(opt, "INITIAL POSITION VECTOR MUST NOT BE EMPTY");

    opt = valid;

    opt.potential = .{ .henon_heiles = .{} };

    try expectFailure(opt, "INPUT VECTOR OF LENGTH 1 DOES NOT MATCH THE 2 DIMENSIONS OF THE POTENTIAL");

    opt = valid;

    opt.initial_conditions.state = 2;

    try expectFailure(opt, "REQUESTED ELECTRONIC STATE EXCEEDS NUMBER OF AVAILABLE STATES");
}

// Rejects distributions with a negative temperature or with widths that are missing, not positive, or given in two ways. The widths of a Gaussian packet have no temperature, and a model potential has no molecule whose vibrations could be calculated.
test "Invalid Thermal and Wigner Distributions in Model Potentials Are Rejected" {
    const method = zinq.potential.MethodOptions{ .hartree_fock = hartree_fock };

    const distributions = [_]zinq.initial_conditions.DistributionOptions{
        .{ .maxwell_boltzmann = .{ .temperature = -1 } },

        .{ .wigner = .{ .gamma = &.{1}, .method = method } },

        .{ .wigner = .{} },

        .{ .wigner = .{ .gamma = &.{1}, .temperature = 300 } },

        .{ .wigner = .{ .method = method, .temperature = -1 } },

        .{ .wigner = .{ .gamma = &.{} } },

        .{ .wigner = .{ .gamma = &.{0} } },

        .{ .wigner = .{ .gamma = &.{ 1, 1 } } },
    };

    const messages = [_][]const u8{
        "MAXWELL-BOLTZMANN TEMPERATURE MUST BE NON-NEGATIVE",

        "GAMMA AND METHOD MUST NOT BE SPECIFIED SIMULTANEOUSLY FOR WIGNER SAMPLING",

        "EITHER GAMMA OR METHOD MUST BE SPECIFIED FOR WIGNER SAMPLING",

        "TEMPERATURE IS NOT SUPPORTED FOR WIGNER SAMPLING WITH GAMMA",

        "WIGNER TEMPERATURE MUST BE NON-NEGATIVE",

        "WIGNER GAMMA VECTOR MUST NOT BE EMPTY",

        "WIGNER GAMMA VALUES MUST BE GREATER THAN 0",

        "WIGNER GAMMA VECTOR MUST HAVE THE SAME LENGTH AS POSITION VECTOR",
    };

    for (distributions, messages) |distribution, message| {
        var opt = valid;

        opt.initial_conditions.distribution = distribution;

        try expectRejected(opt, message);
    }

    const msg = "AB INITIO METHOD FOR WIGNER SAMPLING IS NOT SUPPORTED FOR MODEL POTENTIALS";

    try expectFieldRejected("initial_conditions", .{ .distribution = .{ .wigner = .{ .method = method } } }, msg);
}

// Rejects Wigner sampling of molecules with given positions, momenta, or widths, because all of them follow from the vibrations. A separate method for the sampling must calculate the Hessian of exactly one state and nothing else, and its molecule must be the one of the dynamics, which is checked at the start of the run.
test "Invalid Wigner Distributions of Molecules Are Rejected" {
    var opt = molecular;

    opt.initial_conditions.distribution = .{ .wigner = .{ .gamma = &.{1} } };

    try expectRejected(opt, "GAMMA VECTOR IS NOT SUPPORTED FOR AB INITIO POTENTIAL");

    opt.initial_conditions = .{ .distribution = .{ .wigner = .{} }, .position = &.{ 0, 0, 0, 0, 0, 1 } };

    try expectRejected(opt, "INITIAL POSITION MUST NOT BE SPECIFIED FOR AB INITIO WIGNER SAMPLING");

    opt.initial_conditions = .{ .distribution = .{ .wigner = .{} }, .momentum = &.{ 0, 0, 0, 0, 0, 1 } };

    try expectRejected(opt, "INITIAL MOMENTUM MUST NOT BE SPECIFIED FOR AB INITIO WIGNER SAMPLING");

    try expectWignerRejected("hessian", .{ .numeric = .{} }, null);

    try expectWignerRejected("hessian", null, "HESSIAN MUST BE CONFIGURED IN ELECTRONIC STRUCTURE METHOD FOR WIGNER SAMPLING");

    const gradient_message = "GRADIENT MUST NOT BE SPECIFIED IN ELECTRONIC STRUCTURE FOR WIGNER SAMPLING";

    try expectWignerRejected("gradient", .{ .analytic = .{} }, gradient_message);

    try expectWignerRejected("nacv", .{ .numeric = .{} }, "NACV MUST NOT BE SPECIFIED IN CONFIGURATION INTERACTION FOR WIGNER SAMPLING");

    try expectWignerRejected("hartree_fock", hartree_fock_gradient, "GRADIENT MUST NOT BE SPECIFIED IN HARTREE-FOCK FOR WIGNER SAMPLING");

    const states_message = "WIGNER SAMPLING REQUIRES EXACTLY ONE AVAILABLE HESSIAN STATE";

    try expectWignerRejected("hessian", .{ .numeric = .{ .states = &.{ 0, 1 } } }, states_message);

    var helium = hartree_fock;

    helium.system, helium.hessian = .{ .{ .atoms = &.{.{ .element = "He", .coordinates = .{ 0, 0, 0 } }} }, .{ .numeric = .{} } };

    opt.initial_conditions = .{ .distribution = .{ .wigner = .{ .method = .{ .hartree_fock = helium } } } };

    try expectFailure(opt, "WIGNER REFERENCE ATOMS MUST MATCH THE DYNAMICS POTENTIAL IN NUMBER, ELEMENT, AND ORDER");
}

// Rejects ab initio potentials without gradients, with calculations that make no sense in every step of a trajectory, and with derivatives restricted to some states, because the dynamics chooses the states itself. The masses are the ones of the atoms, only adiabatic states exist, and the methods with a single state have no excited surface.
test "Ab Initio Potentials with Missing Gradients or Unsupported Calculations Are Rejected" {
    var opt = molecular;

    opt.mass = &.{1};

    try expectRejected(opt, "MASS VECTOR MUST NOT BE PROVIDED FOR AB INITIO POTENTIAL");

    opt = molecular;

    opt.adiabatic = false;

    try expectRejected(opt, "DIABATIC SIMULATION IS NOT SUPPORTED FOR AB INITIO POTENTIAL");

    try expectMethodRejected("optimize", .{ .bfgs = .{} }, "GEOMETRY OPTIMIZATION IS NOT SUPPORTED FOR AB INITIO POTENTIAL");

    try expectMethodRejected("frequency", .{}, "FREQUENCY CALCULATION IS NOT SUPPORTED FOR AB INITIO POTENTIAL");

    try expectMethodRejected("hessian", .{ .numeric = .{} }, "HESSIAN CALCULATION IS NOT SUPPORTED FOR AB INITIO POTENTIAL");

    try expectMethodRejected("gradient", null, "GRADIENT CALCULATION IS MANDATORY FOR AB INITIO POTENTIAL");

    const state_message = "GRADIENT STATE MUST NOT BE SPECIFIED FOR AB INITIO POTENTIAL";

    try expectMethodRejected("gradient", .{ .analytic = .{ .states = &.{0} } }, state_message);

    const pairs_message = "NACV PAIRS MUST NOT BE SPECIFIED FOR AB INITIO POTENTIAL";

    try expectMethodRejected("nacv", .{ .numeric = .{ .pairs = &.{.{ 0, 1 }} } }, pairs_message);

    try expectMethodRejected("nstate", 1, "AT LEAST 2 STATES ARE REQUIRED FOR NACV CALCULATION");

    const surfaces = [_]zinq.potential.MethodOptions{
        .{ .configuration_interaction = ci },

        .{ .hartree_fock = hartree_fock_gradient },

        .{ .moller_plesset = .{ .hartree_fock = hartree_fock, .order = 2, .gradient = .{ .analytic = .{} } } },
    };

    const state_messages = [_][]const u8{
        "REQUESTED ELECTRONIC STATE EXCEEDS NUMBER OF ELECTRONIC STATES",

        "REQUESTED ELECTRONIC STATE IS NOT SUPPORTED FOR HARTREE-FOCK POTENTIAL",

        "REQUESTED ELECTRONIC STATE IS NOT SUPPORTED FOR MOLLER-PLESSET POTENTIAL",
    };

    for (surfaces, state_messages) |surface, message| {
        opt = molecular;

        opt.potential, opt.initial_conditions.state = .{ .{ .ab_initio = surface }, 2 };

        try expectRejected(opt, message);
    }
}

// Rejects nonadiabatic dynamics on ab initio surfaces that lack several states of one spin or the coupling vectors. States of different spin would cross the ones of interest and exchange their order, so a spin penalty is required, and its target exists only for singlets and triplets.
test "Nonadiabatic Dynamics Without Several Ab Initio States of One Spin or Their Couplings Is Rejected" {
    const Space = @FieldType(Method, "space");

    const quintet = Space{ .cas = .{ .active_electrons = 2, .active_orbitals = 2, .multiplicity = 5, .spin_penalty = 1 } };

    const unpenalized = Space{ .cas = .{ .active_electrons = 2, .active_orbitals = 2 } };

    const truncated_message = "TRUNCATED CI IS NOT SUPPORTED FOR NONADIABATIC DYNAMICS";

    try expectCoupledRejected("space", .{ .excitations = .{ .levels = &.{ 1, 2 } } }, truncated_message);

    try expectCoupledRejected("space", quintet, "ONLY SINGLET AND TRIPLET MULTIPLICITIES ARE SUPPORTED FOR AB INITIO NAMD");

    try expectCoupledRejected("space", unpenalized, "FINITE POSITIVE SPIN PENALTY IS MANDATORY FOR AB INITIO NAMD");

    try expectCoupledRejected("nstate", 1, "AT LEAST 2 STATES ARE REQUIRED FOR AB INITIO NONADIABATIC DYNAMICS");

    try expectCoupledRejected("nacv", null, "NACV MUST BE CONFIGURED FOR AB INITIO EHRENFEST AND FSSH");

    var opt = molecular;

    opt.nonadiabatic = .{ .ehrenfest = .{ .coupling = .{ .hst = .{} } } };

    try expectRejected(opt, "ONLY NACV COUPLING IS SUPPORTED FOR AB INITIO EHRENFEST AND FSSH");

    opt.potential = .{ .ab_initio = .{ .hartree_fock = hartree_fock_gradient } };

    try expectRejected(opt, "AB INITIO NONADIABATIC DYNAMICS IS ONLY SUPPORTED WITH CASSCF OR CONFIGURATION INTERACTION");
}

// Rejects surface hopping and Ehrenfest options that contradict the representation or cannot be used. The adiabatic representation needs a scheme for the coupling, which the diabatic one does not have, coupling vectors miss the explicit change of a potential with time, and the momentum can only be reflected along a coupling vector.
test "Invalid Surface Hopping and Ehrenfest Options Are Rejected" {
    const hops = [_]FewestSwitches{
        .{ .coupling = .{ .nacv = .{} }, .alpha = 0 },

        .{ .coupling = null },

        .{ .coupling = .{ .hst = .{} }, .reflect_frustrated = true },

        .{ .coupling = .{ .nacv = .{} }, .nstep = 0 },

        .{ .coupling = .{ .nacv = .{} }, .norm_tolerance = 0 },
    };

    const substeps, const norm = .{ "ELECTRONIC SUBSTEP COUNT MUST BE GREATER THAN 0", "NORM TOLERANCE MUST BE POSITIVE" };

    const hop_messages = [_][]const u8{
        "DECOHERENCE PARAMETER ALPHA MUST BE POSITIVE",

        "TIME-DERIVATIVE COUPLING MUST BE EXPLICITLY PROVIDED FOR ADIABATIC FSSH",

        "FRUSTRATED HOP REFLECTION REQUIRES NACV TIME-DERIVATIVE COUPLING",

        substeps,

        norm,
    };

    for (hops, hop_messages) |options, message| {
        try expectFieldRejected("nonadiabatic", .{ .surface_hopping = .{ .fewest_switches = options } }, message);
    }

    const fields = [_]zinq.ehrenfest_dynamics.Options{
        .{ .coupling = null },

        .{ .coupling = .{ .nacv = .{} }, .nstep = 0 },

        .{ .coupling = .{ .nacv = .{} }, .norm_tolerance = 0 },
    };

    const field_messages = [_][]const u8{ "TIME-DERIVATIVE COUPLING MUST BE EXPLICITLY PROVIDED FOR ADIABATIC EHRENFEST", substeps, norm };

    for (fields, field_messages) |options, message| try expectFieldRejected("nonadiabatic", .{ .ehrenfest = options }, message);

    var opt = valid;

    opt.potential = .{ .time_linear = .{} };

    const methods = [_]Nonadiabatic{
        .{ .ehrenfest = ehrenfest },

        .{ .surface_hopping = .{ .fewest_switches = hopping } },
    };

    for (methods) |method| {
        opt.adiabatic, opt.nonadiabatic = .{ true, method };

        try expectRejected(opt, "NACV TDC MISSES THE EXPLICIT TIME DEPENDENCE OF THE POTENTIAL, USE 'hst' OR 'npi' COUPLING");

        opt.adiabatic = false;

        try expectRejected(opt, "TIME-DERIVATIVE COUPLING IS NOT SUPPORTED FOR DIABATIC SIMULATIONS");
    }

    opt.nonadiabatic = .{ .surface_hopping = .{ .fewest_switches = .{ .alpha = 0.1 } } };

    try expectRejected(opt, "DECOHERENCE CORRECTION IS ONLY SUPPORTED FOR ADIABATIC SIMULATIONS");

    opt.nonadiabatic = .{ .surface_hopping = .{ .landau_zener = .{ .multi_state = .nearest } } };

    try expectRejected(opt, "MULTI-STATE LANDAU-ZENER SELECTION 'NEAREST' AND 'MAXDIFF' ONLY SUPPORT ADIABATIC BASIS");
}

// Rejects thermostats with a negative temperature or an impossible coupling to the bath, and thermostats in nonadiabatic dynamics, where the energy must be conserved over the hops. The electronic coefficients can be written only by methods that propagate them, which the Landau-Zener algorithm does not.
test "Invalid Thermostats and Missing Electronic Coefficients Are Rejected" {
    const thermostats = [_]zinq.thermostat.Options{
        .{ .berendsen = .{ .tau = 1, .temperature = -1 } },

        .{ .berendsen = .{ .tau = 0, .temperature = 300 } },

        .{ .langevin = .{ .gamma = 1, .temperature = -1 } },

        .{ .langevin = .{ .gamma = -1, .temperature = 300 } },
    };

    const messages = [_][]const u8{
        "TEMPERATURE MUST BE NON-NEGATIVE",

        "COUPLING CONSTANT TAU MUST BE POSITIVE",

        "TEMPERATURE MUST BE NON-NEGATIVE",

        "FRICTION COEFFICIENT MUST BE NON-NEGATIVE",
    };

    for (thermostats, messages) |thermostat, message| try expectFieldRejected("thermostat", thermostat, message);

    var opt = valid;

    opt.nonadiabatic, opt.thermostat = .{ .{ .ehrenfest = ehrenfest }, .{ .langevin = .{ .gamma = 1, .temperature = 300 } } };

    try expectRejected(opt, "THERMOSTATS ARE NOT SUPPORTED FOR NONADIABATIC DYNAMICS");

    const message = "STATE COEFFICIENT OUTPUT IS ONLY SUPPORTED WITH FEWEST SWITCHES OR EHRENFEST";

    try expectFieldRejected("write", .{ .state_coefficient = "c.mat" }, message);

    opt = valid;

    opt.nonadiabatic, opt.stream = .{ .{ .surface_hopping = .{ .landau_zener = .{} } }, .{ .state_coefficient = "c.mat" } };

    try expectRejected(opt, message);
}

/// Expects the run of an input that passes the validation to fail with the message.
fn expectFailure(opt: zinq.classical_dynamics.Options, message: []const u8) !void {
    try zinq.validation.checkInvalidInput(opt);

    var buffer: [512]u8 = undefined;

    var writer = std.Io.Writer.fixed(&buffer);

    zinq.read_write.log_capture = &writer;
    defer zinq.read_write.log_capture = null;

    var res = zinq.classical_dynamics.run(f64, std.testing.io, opt, false, gpa) catch {
        return try std.testing.expectEqualStrings(message, writer.buffered());
    };

    res.deinit(gpa);

    return error.TestUnexpectedResult;
}

/// Expects the valid input to be rejected with the message after one of its options is replaced.
fn expectFieldRejected(comptime field: []const u8, value: @FieldType(zinq.classical_dynamics.Options, field), message: []const u8) !void {
    var opt = valid;

    @field(opt, field) = value;

    try expectRejected(opt, message);
}

/// Expects the validation to reject the input with exactly the given message.
fn expectRejected(opt: zinq.classical_dynamics.Options, message: []const u8) !void {
    var buffer: [512]u8 = undefined;

    var writer = std.Io.Writer.fixed(&buffer);

    zinq.read_write.log_capture = &writer;
    defer zinq.read_write.log_capture = null;

    try std.testing.expectError(error.InvalidInput, zinq.validation.checkInvalidInput(opt));

    try std.testing.expectEqualStrings(message, writer.buffered());
}

/// Expects nonadiabatic dynamics on ab initio surfaces to be rejected after one option of the electronic structure is replaced.
fn expectCoupledRejected(comptime field: []const u8, value: @FieldType(Method, field), message: []const u8) !void {
    var opt = molecular;

    opt.nonadiabatic = .{ .ehrenfest = ehrenfest };

    @field(opt.potential.ab_initio.configuration_interaction, field) = value;

    try expectRejected(opt, message);
}

/// Expects dynamics on a single ab initio surface to be rejected after one option of the electronic structure is replaced.
fn expectMethodRejected(comptime field: []const u8, value: @FieldType(Method, field), message: []const u8) !void {
    var opt = molecular;

    @field(opt.potential.ab_initio.configuration_interaction, field) = value;

    try expectRejected(opt, message);
}

/// Expects a Wigner sampling method with one option replaced to be rejected with the message or to be accepted without one.
fn expectWignerRejected(comptime field: []const u8, value: @FieldType(Method, field), message: ?[]const u8) !void {
    var method = ci;

    method.gradient, method.nacv, method.hessian = .{ null, null, .{ .numeric = .{} } };

    @field(method, field) = value;

    var opt = molecular;

    opt.initial_conditions = .{ .distribution = .{ .wigner = .{ .method = .{ .configuration_interaction = method } } } };

    if (message) |text| try expectRejected(opt, text) else try zinq.validation.checkInvalidInput(opt);
}
