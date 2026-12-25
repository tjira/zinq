//! Tests that inconsistent CASSCF inputs are rejected with the message naming their cause and that valid ones are accepted.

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
const valid = zinq.casscf.Options{
    .hartree_fock = .{ .system = .{ .atoms = &h2 }, .basis = "builtin:sto-3g" },
    .active_electrons = 2,
    .active_orbitals = 2,
};

// Validates an input with the required options only and one that combines several weighted states, selected active orbitals, derivatives and couplings, an optimization, frequencies, and output files. Everything that is written or analysed is also calculated, so both inputs must be accepted. This guards against checks that are too strict.
test "Minimal Input and an Input with Consistent States, Weights, Derivatives, and Output Pass the Validation" {
    try zinq.validation.checkInvalidInput(valid);

    var opt = valid;

    opt.nstate, opt.weights, opt.active_indices, opt.spin_penalty = .{ 3, &.{ 2, 1, 0 }, &.{ 2, 1 }, 2 };

    opt.gradient, opt.hessian = .{ .{ .analytic = .{ .states = &.{ 0, 2 } } }, .{ .seminumeric = .{ .states = &.{1} } } };

    opt.optimize = .{ .bfgs = .{ .gradient = .{ .analytic = .{ .states = &.{2} } } } };

    opt.nacv, opt.frequency = .{ .{ .numeric = .{ .pairs = &.{.{ 1, 2 }} } }, .{} };

    opt.write = .{ .gradient = "g.mat", .hessian = "h.mat", .nacv = "d.mat", .orbitals = "c.mat" };

    try zinq.validation.checkInvalidInput(opt);
}

// Rejects active spaces in which the electrons cannot be placed with the requested spin. Two electrons fit into one orbital, the number of unpaired electrons has the parity of the number of electrons, and it cannot exceed the number of electrons or of the holes left in the orbitals.
test "CASSCF Active Spaces That Cannot Hold the Electrons with the Requested Spin Are Rejected" {
    const spaces = [_][3]u32{ .{ 0, 2, 1 }, .{ 2, 0, 1 }, .{ 2, 2, 0 }, .{ 2, 2, 2 }, .{ 4, 1, 1 }, .{ 2, 1, 3 } };

    const messages = [_][]const u8{
        "CASSCF ACTIVE ELECTRONS AND ACTIVE ORBITALS MUST BE GREATER THAN 0",
        "CASSCF ACTIVE ELECTRONS AND ACTIVE ORBITALS MUST BE GREATER THAN 0",

        "CASSCF MULTIPLICITY MUST BE GREATER THAN 0",

        "CASSCF ACTIVE ELECTRONS AND MULTIPLICITY ARE INCOMPATIBLE",

        "CASSCF ACTIVE ELECTRONS EXCEED TWICE THE NUMBER OF ACTIVE ORBITALS",

        "CASSCF MULTIPLICITY EXCEEDS MAXIMUM SPIN OF THE ACTIVE SPACE",
    };

    for (spaces, messages) |space, message| {
        var opt = valid;

        opt.active_electrons, opt.active_orbitals, opt.multiplicity = space;

        try expectRejected(opt, message);
    }

    try expectFieldRejected("spin_penalty", -1, "CASSCF SPIN PENALTY MUST BE FINITE AND NON-NEGATIVE");
}

// Rejects selections of active orbitals that do not fit the active space. The orbitals are counted from one, each can be active only once, and their number is given by the active space. Which of them are occupied is known only after the reference is solved, so an orbital that does not exist and a selection with a wrong number of occupied orbitals are reported then.
test "Active Orbital Selections with Wrong Counts, Numbers, or Occupations Are Rejected (STO-3G)" {
    try expectFieldRejected("active_indices", &.{1}, "CASSCF ACTIVE INDICES COUNT MUST MATCH ACTIVE ORBITALS");

    try expectFieldRejected("active_indices", &.{ 0, 1 }, "CASSCF ACTIVE INDICES MUST BE 1-BASED");

    try expectFieldRejected("active_indices", &.{ 1, 1 }, "CASSCF ACTIVE INDICES MUST BE UNIQUE");

    var opt = valid;

    opt.active_indices = &.{ 1, 3 };

    try expectFailure(opt, "CASSCF ACTIVE ORBITAL INDEX 3 EXCEEDS THE 2 MOLECULAR ORBITALS");

    opt.active_orbitals, opt.active_indices = .{ 1, &.{2} };

    try expectFailure(opt, "CASSCF ACTIVE INDICES MUST SELECT 1 OCCUPIED AND 0 VIRTUAL HARTREE-FOCK ORBITALS, NOT 0 AND 1");
}

// Rejects weights from which no average can be formed. Every state needs one weight, a negative weight would maximize the energy of its state, and weights that are all zero cannot be normalized.
test "Missing, Negative, Undefined, and Vanishing State Weights Are Rejected" {
    const weights = [_][]const f64{ &.{1}, &.{ 1, -1 }, &.{ 1, std.math.nan(f64) }, &.{ 0, 0 } };

    const messages = [_][]const u8{
        "CASSCF WEIGHTS COUNT MUST MATCH NUMBER OF STATES",

        "CASSCF STATE WEIGHTS MUST BE NON-NEGATIVE",
        "CASSCF STATE WEIGHTS MUST BE NON-NEGATIVE",

        "CASSCF STATE WEIGHTS SUM MUST BE GREATER THAN ZERO",
    };

    for (weights, messages) |w, message| {
        var opt = valid;

        opt.nstate, opt.weights = .{ 2, w };

        try expectRejected(opt, message);
    }
}

// Rejects sizes that can be compared only with the molecule, after its reference is solved. H2 in a minimal basis has two electrons in two orbitals and four determinants with zero spin projection, so larger numbers of active electrons, active orbitals, or states do not exist.
test "CASSCF Spaces and State Counts Exceeding the Electrons, Orbitals, and Determinants of H2 Are Rejected (STO-3G)" {
    var opt = valid;

    opt.active_electrons = 4;

    try expectFailure(opt, "ACTIVE ELECTRONS MUST BE LESS THAN OR EQUAL TO TOTAL ELECTRONS WITH CLOSED SHELL CORE");

    opt.active_electrons, opt.active_orbitals = .{ 2, 3 };

    try expectFailure(opt, "ACTIVE PLUS CORE ORBITALS EXCEED MOLECULAR ORBITAL COUNT");

    opt = valid;

    opt.nstate = 5;

    try expectFailure(opt, "NUMBER OF REQUESTED CASSCF STATES EXCEEDS DETERMINANT COUNT");
}

// Limits the optimization of the orbitals to a single iteration, which cannot be enough because the change of the energy is known only from the second one. The unconverged energy must not be returned as a result, so the calculation has to end with an error that names the number of iterations.
test "CASSCF That Does Not Converge Within the Allowed Iterations Fails with a Message (6-31G)" {
    var buffer: [512]u8 = undefined;

    var writer = std.Io.Writer.fixed(&buffer);

    zinq.read_write.log_capture = &writer;
    defer zinq.read_write.log_capture = null;

    var opt = valid;

    opt.hartree_fock.basis, opt.iterations = .{ "builtin:6-31g", 1 };

    try std.testing.expectError(error.CasscfDidNotConverge, zinq.electronic_structure.run(f64, std.testing.io, opt, false, gpa));

    try std.testing.expectEqualStrings("CASSCF DID NOT CONVERGE WITHIN 1 ITERATIONS", writer.buffered());
}

// Rejects requests for states that are not calculated and empty or ambiguous lists of states. The states are counted from zero, so the number of states itself is already out of range, a coupling needs two different states, and an optimization follows the surface of exactly one.
test "Gradients, Hessians, Couplings, and Optimizations of States That Are Not Calculated Are Rejected" {
    try expectFieldRejected("gradient", .{ .analytic = .{ .states = &.{} } }, "CASSCF GRADIENT STATES LIST MUST NOT BE EMPTY");

    try expectFieldRejected("gradient", .{ .analytic = .{ .states = &.{1} } }, "GRADIENT STATE MUST BE LESS THAN NUMBER OF STATES");

    try expectFieldRejected("hessian", .{ .numeric = .{ .states = &.{} } }, "CASSCF HESSIAN STATES LIST MUST NOT BE EMPTY");

    try expectFieldRejected("hessian", .{ .seminumeric = .{ .states = &.{1} } }, "HESSIAN STATE MUST BE LESS THAN NUMBER OF STATES");

    try expectFieldRejected("nacv", .{ .numeric = .{} }, "AT LEAST 2 STATES ARE REQUIRED FOR NACV CALCULATION");

    const pairs = [_][]const [2]u32{ &.{}, &.{.{ 1, 1 }}, &.{.{ 0, 2 }} };

    const pair_messages = [_][]const u8{
        "CASSCF NACV PAIRS LIST MUST NOT BE EMPTY",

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

// Rejects references on which the active space cannot be built. The core is doubly occupied, which requires a closed-shell restricted reference, the transformation to molecular orbitals needs the stored integrals that the integral-direct algorithm never keeps, and a fitted reference stores no four-center integrals, so CASSCF needs an auxiliary basis as well. One option of the reference itself shows that its own rules apply here too.
test "Open-Shell, Generalized, DFT, Integral-Direct, Fitted, and Invalid References Are Rejected for CASSCF" {
    const dft, const direct, const fitted = .{
        "CASSCF REQUIRES A HARTREE-FOCK REFERENCE, A DFT REFERENCE IS NOT SUPPORTED",

        "INTEGRAL DIRECT CALCULATION IS NOT SUPPORTED FOR CASSCF",

        "HARTREE-FOCK USES AUX_BASIS BUT CASSCF AUX_BASIS IS NOT SPECIFIED",
    };

    try expectReferenceRejected("dft", .{ .exchange_correlation = "hyb_gga_xc_b3lyp" }, dft);

    try expectReferenceRejected("integral_direct", .{}, direct);

    try expectReferenceRejected("aux_basis", "builtin:def2-universal-jkfit", fitted);

    try expectReferenceRejected("generalized", .{}, "GENERALIZED HARTREE-FOCK IS NOT SUPPORTED FOR CASSCF");

    try expectReferenceRejected("threshold", 0, "SCF CONVERGENCE THRESHOLD MUST BE GREATER THAN 0");

    var opt = valid;

    opt.hartree_fock.generalized, opt.hartree_fock.multiplicity = .{ .{}, 3 };

    try expectRejected(opt, "CASSCF HARTREE-FOCK REFERENCE MUST BE CLOSED-SHELL SINGLET (MULTIPLICITY 1)");
}

// Rejects numerical settings with which a calculation could not run or finish. At least one thread, iteration, and state are needed, and no convergence threshold or finite step can be zero.
test "Nonpositive Threads, Iterations, States, Thresholds, and Finite-Difference Steps Are Rejected for CASSCF" {
    const message, const step = .{
        "INVALID THREADS, ITERATIONS, THRESHOLD, OR NSTATE",

        "FINITE DIFFERENCE STEP MUST BE GREATER THAN 0",
    };

    inline for (.{ "nthreads", "iterations", "nstate", "threshold", "orbital_threshold" }) |field| {
        try expectFieldRejected(field, 0, message);
    }

    try expectFieldRejected("gradient", .{ .numeric = .{ .step = 0 } }, step);

    try expectFieldRejected("hessian", .{ .seminumeric = .{ .step = 0 } }, step);

    try expectFieldRejected("nacv", .{ .numeric = .{ .step = 0 } }, step);

    try expectFieldRejected("optimize", .{ .bfgs = .{ .iterations = 0 } }, "OPTIMIZATION ITERATIONS MUST BE GREATER THAN 0");
}

// Rejects the output or analysis of quantities that the calculation does not produce. The density cube is refused because only the density of the reference is available, and writing it under the name of the correlated method would be misleading.
test "Frequencies, Files, and a Density Cube That a CASSCF Input Does Not Calculate Are Rejected" {
    try expectFieldRejected("frequency", .{}, "FREQUENCY CALCULATION REQUESTED BUT HESSIAN IS NOT CALCULATED");

    try expectFieldRejected("write", .{ .gradient = "g.mat" }, "GRADIENT WRITE REQUESTED BUT GRADIENT IS NOT CALCULATED");

    try expectFieldRejected("write", .{ .hessian = "h.mat" }, "HESSIAN WRITE REQUESTED BUT HESSIAN IS NOT CALCULATED");

    try expectFieldRejected("write", .{ .nacv = "d.mat" }, "NACV WRITE REQUESTED BUT NACV IS NOT CALCULATED");

    const density = "CASSCF DENSITY CUBE IS NOT SUPPORTED BECAUSE ONLY THE HARTREE-FOCK REFERENCE DENSITY IS AVAILABLE";

    try expectFieldRejected("write", .{ .cube = .{ .density = "d.cube" } }, density);
}

/// Expects the calculation to fail as an invalid input with exactly the given message.
fn expectFailure(opt: zinq.casscf.Options, message: []const u8) !void {
    var buffer: [512]u8 = undefined;

    var writer = std.Io.Writer.fixed(&buffer);

    zinq.read_write.log_capture = &writer;
    defer zinq.read_write.log_capture = null;

    try std.testing.expectError(error.InvalidInput, zinq.electronic_structure.run(f64, std.testing.io, opt, false, gpa));

    try std.testing.expectEqualStrings(message, writer.buffered());
}

/// Expects the valid input to be rejected with the message after one of its options is replaced.
fn expectFieldRejected(comptime field: []const u8, value: @FieldType(zinq.casscf.Options, field), message: []const u8) !void {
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
fn expectRejected(opt: zinq.casscf.Options, message: []const u8) !void {
    var buffer: [512]u8 = undefined;

    var writer = std.Io.Writer.fixed(&buffer);

    zinq.read_write.log_capture = &writer;
    defer zinq.read_write.log_capture = null;

    try std.testing.expectError(error.InvalidInput, zinq.validation.checkInvalidInput(opt));

    try std.testing.expectEqualStrings(message, writer.buffered());
}
