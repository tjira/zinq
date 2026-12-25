//! Tests that inconsistent CI inputs are rejected with the message naming their cause and that valid ones are accepted.

const std = @import("std");
const zinq = @import("zinq");

const gpa = std.testing.allocator;

/// Hydrogen molecule close to its equilibrium geometry in angstrom.
const h2 = [_]zinq.molecular_system.Atom{
    // zig fmt: off
    .{ .element = "H", .coordinates = .{ 0.00, 0.00, 0.00 } },
    .{ .element = "H", .coordinates = .{ 0.00, 0.00, 0.74 } },
    // zig fmt: on
};

/// Valid input from which every rejected input differs in the tested options only.
const valid = zinq.configuration_interaction.Options{ .hartree_fock = .{ .system = .{ .atoms = &h2 }, .basis = "builtin:sto-3g" } };

// Validates an input with the required options only, one that combines several states, their derivatives and couplings, an optimization, frequencies, output files, and the Davidson solver, one with an active space, and one with an open shell. Everything that is written or analysed is also calculated, so all inputs must be accepted. This guards against checks that are too strict.
test "Minimal Input and Inputs with Consistent States, Spaces, Derivatives, and Output Pass the Validation" {
    try zinq.validation.checkInvalidInput(valid);

    var opt = valid;

    opt.nstate, opt.davidson, opt.frequency, opt.nacv = .{ 3, .{}, .{}, .{ .numeric = .{ .pairs = &.{.{ 1, 2 }} } } };

    opt.gradient, opt.hessian = .{ .{ .analytic = .{ .states = &.{ 0, 2 } } }, .{ .seminumeric = .{ .states = &.{1} } } };

    opt.optimize = .{ .bfgs = .{ .gradient = .{ .analytic = .{ .states = &.{2} } } } };

    opt.write = .{ .gradient = "g.mat", .hessian = "h.mat", .nacv = "d.mat" };

    opt.space.excitations.multiplicity, opt.space.excitations.spin_penalty = .{ 3, 2 };

    try zinq.validation.checkInvalidInput(opt);

    opt.space = .{ .cas = .{ .active_electrons = 2, .active_orbitals = 2, .spin_penalty = 2 } };

    try zinq.validation.checkInvalidInput(opt);

    opt = valid;

    opt.hartree_fock.multiplicity, opt.hartree_fock.generalized, opt.gradient = .{ 3, .{}, .{ .analytic = .{} } };

    try zinq.validation.checkInvalidInput(opt);
}

// Rejects lists of excitation levels that do not define a space. An empty list contains nothing to mix, the level zero is the reference, which is always included, and a repeated level would add the same determinants twice and create states that do not exist.
test "Empty, Zero, and Repeated Excitation Levels Are Rejected" {
    const levels = [_][]const u32{ &.{}, &.{ 0, 1 }, &.{ 1, 2, 1 } };

    const messages = [_][]const u8{
        "CI EXCITATION LEVELS LIST MUST NOT BE EMPTY",

        "CI EXCITATION LEVEL MUST BE GREATER THAN 0",

        "CI EXCITATION LEVELS MUST NOT BE REPEATED",
    };

    for (levels, messages) |l, message| try expectFieldRejected("space", .{ .excitations = .{ .levels = l } }, message);
}

// Rejects inconsistent requests for the spin of the states. The target must be reachable with the number of electrons of the molecule, and it is reached only by the penalty, whose strength cannot be negative because it would then favor the wrong states. The penalty is defined for determinants of alpha and beta orbitals with the same spatial part, which a generalized reference does not have.
test "Inconsistent Target Multiplicities and Spin Penalties of the Excitation Space Are Rejected" {
    const levels = &[_]u32{ 1, 2 };

    const spaces = [_]zinq.configuration_interaction.ExcitationSpaceOptions{
        .{ .levels = levels, .multiplicity = 0, .spin_penalty = 2 },
        .{ .levels = levels, .multiplicity = 2, .spin_penalty = 2 },
        .{ .levels = levels, .multiplicity = 3 },
        .{ .levels = levels, .spin_penalty = -1 },
        .{ .levels = levels, .spin_penalty = std.math.inf(f64) },
    };

    const messages = [_][]const u8{
        "CI TARGET MULTIPLICITY MUST BE GREATER THAN 0",

        "CI TARGET MULTIPLICITY IS INCOMPATIBLE WITH THE REFERENCE SPIN PARITY",

        "CI TARGET MULTIPLICITY REQUIRES A SPIN PENALTY",

        "CI SPIN PENALTY MUST BE FINITE AND NON-NEGATIVE",
        "CI SPIN PENALTY MUST BE FINITE AND NON-NEGATIVE",
    };

    for (spaces, messages) |space, message| try expectFieldRejected("space", .{ .excitations = space }, message);

    var opt = valid;

    opt.hartree_fock.generalized, opt.space = .{ .{}, .{ .excitations = .{ .levels = levels, .spin_penalty = 2 } } };

    try expectRejected(opt, "CI SPIN PENALTY REQUIRES A RESTRICTED INSTEAD OF A GENERALIZED HARTREE-FOCK REFERENCE");
}

// Rejects active spaces in which the electrons cannot be placed with the requested spin. Two electrons fit into one orbital, the number of unpaired electrons has the parity of the number of electrons, and it cannot exceed the number of electrons or of the holes left in the orbitals.
test "Active Spaces That Cannot Hold the Electrons with the Requested Spin Are Rejected" {
    const spaces = [_]zinq.configuration_interaction.CasSpaceOptions{
        .{ .active_electrons = 0, .active_orbitals = 2 },
        .{ .active_electrons = 2, .active_orbitals = 0 },

        .{ .active_electrons = 2, .active_orbitals = 2, .multiplicity = 0 },
        .{ .active_electrons = 2, .active_orbitals = 2, .multiplicity = 2 },

        .{ .active_electrons = 4, .active_orbitals = 1 },

        .{ .active_electrons = 2, .active_orbitals = 1, .multiplicity = 3 },
        .{ .active_electrons = 2, .active_orbitals = 2, .spin_penalty = -1 },
    };

    const messages = [_][]const u8{
        "CASCI ACTIVE ELECTRONS AND ACTIVE ORBITALS MUST BE GREATER THAN 0",
        "CASCI ACTIVE ELECTRONS AND ACTIVE ORBITALS MUST BE GREATER THAN 0",

        "CASCI MULTIPLICITY MUST BE GREATER THAN 0",

        "CASCI ACTIVE ELECTRONS AND MULTIPLICITY ARE INCOMPATIBLE",

        "CASCI ACTIVE ELECTRONS EXCEED TWICE THE NUMBER OF ACTIVE ORBITALS",

        "CASCI MULTIPLICITY EXCEEDS MAXIMUM SPIN OF THE ACTIVE SPACE",

        "CASCI SPIN PENALTY MUST BE FINITE AND NON-NEGATIVE",
    };

    for (spaces, messages) |space, message| try expectFieldRejected("space", .{ .cas = space }, message);
}

// Rejects sizes that can be compared only with the molecule, after its reference is solved. H2 in a minimal basis has two electrons in two orbitals and six determinants, so larger numbers of active electrons, active orbitals, or states do not exist.
test "Active Spaces and State Counts Exceeding the Orbitals, Electrons, and Determinants of H2 Are Rejected (STO-3G)" {
    var opt = valid;

    opt.space = .{ .cas = .{ .active_electrons = 4, .active_orbitals = 2 } };

    try expectFailure(opt, "ACTIVE ELECTRONS MUST BE LESS THAN OR EQUAL TO TOTAL ELECTRONS WITH CLOSED SHELL CORE");

    opt.space = .{ .cas = .{ .active_electrons = 2, .active_orbitals = 3 } };

    try expectFailure(opt, "ACTIVE PLUS CORE ORBITALS EXCEED MOLECULAR ORBITAL COUNT");

    opt = valid;

    opt.nstate = 7;

    try expectFailure(opt, "NUMBER OF REQUESTED CI STATES EXCEEDS DETERMINANT COUNT");
}

// Rejects requests for states that are not calculated and empty or ambiguous lists of states. The states are counted from zero, so the number of states itself is already out of range, a coupling needs two different states, and an optimization follows the surface of exactly one.
test "Gradients, Hessians, Couplings, and Optimizations of States That Are Not Calculated Are Rejected" {
    try expectFieldRejected("nstate", 0, "NUMBER OF CI STATES MUST BE GREATER THAN 0");

    try expectFieldRejected("gradient", .{ .analytic = .{ .states = &.{} } }, "CI GRADIENT STATES LIST MUST NOT BE EMPTY");

    try expectFieldRejected("gradient", .{ .analytic = .{ .states = &.{1} } }, "GRADIENT STATE MUST BE LESS THAN NUMBER OF STATES");

    try expectFieldRejected("hessian", .{ .numeric = .{ .states = &.{} } }, "CI HESSIAN STATES LIST MUST NOT BE EMPTY");

    try expectFieldRejected("hessian", .{ .seminumeric = .{ .states = &.{1} } }, "HESSIAN STATE MUST BE LESS THAN NUMBER OF STATES");

    try expectFieldRejected("nacv", .{ .numeric = .{} }, "AT LEAST 2 STATES ARE REQUIRED FOR NACV CALCULATION");

    const pairs = [_][]const [2]u32{ &.{}, &.{.{ 1, 1 }}, &.{.{ 0, 2 }} };

    const pair_messages = [_][]const u8{
        "CI NACV PAIRS LIST MUST NOT BE EMPTY",

        "NACV STATES MUST BE DISTINCT",

        "NACV STATES MUST BE LESS THAN NUMBER OF STATES",
    };

    var opt = valid;

    opt.nstate = 2;

    for (pairs, pair_messages) |p, message| {
        opt.nacv = .{ .numeric = .{ .pairs = p } };

        try expectRejected(opt, message);
    }

    opt.nacv = null;

    const optimized = [_][]const u32{ &.{ 0, 1 }, &.{2} };

    const optimized_messages = [_][]const u8{
        "EXACTLY ONE STATE MUST BE SPECIFIED FOR GEOMETRY OPTIMIZATION",

        "OPTIMIZATION STATE MUST BE LESS THAN NUMBER OF STATES",
    };

    for (optimized, optimized_messages) |states, message| {
        opt.optimize = .{ .bfgs = .{ .gradient = .{ .analytic = .{ .states = states } } } };

        try expectRejected(opt, message);
    }
}

// Rejects references on which the CI cannot be built. The Hamiltonian is defined with Hartree-Fock orbitals, the transformation to molecular orbitals needs the stored integrals that the integral-direct algorithm never keeps, and a fitted reference stores no four-center integrals, so the CI needs an auxiliary basis as well. The core of an active space is doubly occupied, which requires a closed-shell restricted reference, and the coupling needs one too.
test "DFT, Integral-Direct, Fitted, and Open-Shell References That CI Cannot Use Are Rejected" {
    const dft, const direct, const fitted = .{
        "CI REQUIRES A HARTREE-FOCK REFERENCE, A DFT REFERENCE IS NOT SUPPORTED",

        "INTEGRAL DIRECT CALCULATION IS NOT SUPPORTED FOR CONFIGURATION INTERACTION",

        "HARTREE-FOCK USES AUX_BASIS BUT CI AUX_BASIS IS NOT SPECIFIED",
    };

    try expectReferenceRejected("dft", .{ .exchange_correlation = "hyb_gga_xc_b3lyp" }, dft);

    try expectReferenceRejected("integral_direct", .{}, direct);

    try expectReferenceRejected("aux_basis", "builtin:def2-universal-jkfit", fitted);

    var opt = valid;

    opt.hartree_fock.generalized, opt.nstate, opt.nacv = .{ .{}, 2, .{ .numeric = .{} } };

    try expectRejected(opt, "NONADIABATIC COUPLING REQUIRES A RESTRICTED INSTEAD OF A GENERALIZED HARTREE-FOCK REFERENCE");

    opt = valid;

    opt.hartree_fock.generalized, opt.space = .{ .{}, .{ .cas = .{ .active_electrons = 2, .active_orbitals = 2 } } };

    try expectRejected(opt, "GENERALIZED HARTREE-FOCK IS NOT SUPPORTED FOR CASCI");

    opt.hartree_fock.multiplicity = 3;

    try expectRejected(opt, "CASCI HARTREE-FOCK REFERENCE MUST BE CLOSED-SHELL SINGLET (MULTIPLICITY 1)");
}

// Rejects invalid options of the reference inside a CI input. The reference is an ordinary Hartree-Fock calculation, so its rules apply here as well.
test "Invalid Options of the Hartree-Fock Reference of CI Are Rejected" {
    try expectReferenceRejected("multiplicity", 3, "OPEN SHELL IS NOT SUPPORTED UNLESS GENERALIZED HARTREE-FOCK IS ENABLED");

    try expectReferenceRejected("threshold", 0, "SCF CONVERGENCE THRESHOLD MUST BE GREATER THAN 0");

    try expectReferenceRejected("system", .{ .atoms = &.{} }, "MOLECULAR SYSTEM CONTAINS NO ATOMS");
}

// Rejects numerical settings with which a calculation could not run or finish. At least one thread and one iteration are needed, the Davidson subspace must have room for a correction besides the current vector, and no convergence threshold or finite step can be zero.
test "Nonpositive Threads and Settings of the Davidson Solver, Finite Differences, and Optimization Are Rejected" {
    try expectFieldRejected("nthreads", 0, "THREAD COUNT MUST BE GREATER THAN 0");

    try expectFieldRejected("davidson", .{ .iterations = 0 }, "DAVIDSON ITERATION COUNT MUST BE GREATER THAN 0");

    try expectFieldRejected("davidson", .{ .subspace = 1 }, "DAVIDSON SUBSPACE SIZE PER ROOT MUST BE AT LEAST 2");

    try expectFieldRejected("davidson", .{ .threshold = 0 }, "DAVIDSON THRESHOLD MUST BE FINITE AND POSITIVE");

    try expectFieldRejected("davidson", .{ .coupling = 0 }, "DAVIDSON BLOCK COUPLING MUST BE FINITE AND POSITIVE");

    try expectFieldRejected("gradient", .{ .numeric = .{ .step = 0 } }, "FINITE DIFFERENCE STEP MUST BE GREATER THAN 0");

    try expectFieldRejected("hessian", .{ .seminumeric = .{ .step = 0 } }, "FINITE DIFFERENCE STEP MUST BE GREATER THAN 0");

    try expectFieldRejected("nacv", .{ .numeric = .{ .step = 0 } }, "FINITE DIFFERENCE STEP MUST BE GREATER THAN 0");

    try expectFieldRejected("optimize", .{ .bfgs = .{ .iterations = 0 } }, "OPTIMIZATION ITERATIONS MUST BE GREATER THAN 0");
}

// Rejects the output or analysis of quantities that the calculation does not produce. The density cube is refused because only the density of the reference is available, and writing it under the name of the correlated method would be misleading.
test "Frequencies, Files, and a Density Cube That a CI Input Does Not Calculate Are Rejected" {
    try expectFieldRejected("frequency", .{}, "FREQUENCY CALCULATION REQUESTED BUT HESSIAN IS NOT CALCULATED");

    try expectFieldRejected("write", .{ .gradient = "g.mat" }, "GRADIENT WRITE REQUESTED BUT GRADIENT IS NOT CALCULATED");

    try expectFieldRejected("write", .{ .hessian = "h.mat" }, "HESSIAN WRITE REQUESTED BUT HESSIAN IS NOT CALCULATED");

    try expectFieldRejected("write", .{ .nacv = "d.mat" }, "NACV WRITE REQUESTED BUT NACV IS NOT CALCULATED");

    const density = "CI DENSITY CUBE IS NOT SUPPORTED BECAUSE ONLY THE HARTREE-FOCK REFERENCE DENSITY IS AVAILABLE";

    try expectFieldRejected("write", .{ .cube = .{ .density = "d.cube" } }, density);
}

/// Expects the calculation to fail as an invalid input with exactly the given message.
fn expectFailure(opt: zinq.configuration_interaction.Options, message: []const u8) !void {
    var buffer: [512]u8 = undefined;

    var writer = std.Io.Writer.fixed(&buffer);

    zinq.read_write.log_capture = &writer;
    defer zinq.read_write.log_capture = null;

    try std.testing.expectError(error.InvalidInput, zinq.electronic_structure.run(f64, std.testing.io, opt, false, gpa));

    try std.testing.expectEqualStrings(message, writer.buffered());
}

/// Expects the valid input to be rejected with the message after one of its options is replaced.
fn expectFieldRejected(comptime field: []const u8, value: @FieldType(zinq.configuration_interaction.Options, field), message: []const u8) !void {
    var opt = valid;

    @field(opt, field) = value;

    try expectRejected(opt, message);
}

/// Expects the valid input to be rejected with the message after one of the options of its Hartree-Fock reference is replaced.
fn expectReferenceRejected(comptime field: []const u8, value: @FieldType(zinq.hartree_fock.Options, field), message: []const u8) !void {
    var opt = valid;

    @field(opt.hartree_fock, field) = value;

    try expectRejected(opt, message);
}

/// Expects the validation to reject the input with exactly the given message.
fn expectRejected(opt: zinq.configuration_interaction.Options, message: []const u8) !void {
    var buffer: [512]u8 = undefined;

    var writer = std.Io.Writer.fixed(&buffer);

    zinq.read_write.log_capture = &writer;
    defer zinq.read_write.log_capture = null;

    try std.testing.expectError(error.InvalidInput, zinq.validation.checkInvalidInput(opt));

    try std.testing.expectEqualStrings(message, writer.buffered());
}
