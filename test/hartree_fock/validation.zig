//! Tests that inconsistent Hartree-Fock inputs are rejected with the message naming their cause and that valid ones are accepted.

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
const valid = zinq.hartree_fock.Options{ .system = .{ .atoms = &h2 }, .basis = "builtin:sto-3g" };

test "Minimal Input and Input with Consistent Derivative, Optimization, and Write Options Pass the Validation" {
    try zinq.validation.checkInvalidInput(valid);

    var opt = valid;

    opt.multiplicity, opt.generalized = .{ 3, .{ .fix_spin = false } };

    opt.gradient, opt.hessian, opt.frequency, opt.response = .{ .{ .analytic = .{} }, .{ .seminumeric = .{} }, .{}, .{} };

    opt.optimize = .{ .bfgs = .{} };

    opt.write = .{ .gradient = "g.mat", .hessian = "h.mat", .integrals = .{ .overlap_d1 = "dS.mat" } };

    try zinq.validation.checkInvalidInput(opt);
}

test "Zero Iterations, Nonpositive or NaN SCF Threshold, and Zero Threads Are Rejected" {
    try expectFieldRejected("iterations", 0, "SCF ITERATIONS MUST BE GREATER THAN 0");

    for ([_]f64{ 0, -1e-8, std.math.nan(f64) }) |threshold| {
        try expectFieldRejected("threshold", threshold, "SCF CONVERGENCE THRESHOLD MUST BE GREATER THAN 0");
    }

    try expectFieldRejected("nthreads", 0, "THREAD COUNT MUST BE GREATER THAN 0");
}

test "Zero Multiplicity and an Open Shell in Restricted Hartree-Fock Are Rejected" {
    try expectFieldRejected("multiplicity", 0, "MULTIPLICITY MUST BE GREATER THAN 0");

    try expectFieldRejected("multiplicity", 3, "OPEN SHELL IS NOT SUPPORTED UNLESS GENERALIZED HARTREE-FOCK IS ENABLED");
}

test "Empty XYZ Path, Empty Atom List, Unknown Element, and Empty Basis Path Are Rejected" {
    try expectFieldRejected("system", .{ .path = "" }, "MOLECULAR SYSTEM XYZ PATH IS EMPTY");

    try expectFieldRejected("system", .{ .atoms = &.{} }, "MOLECULAR SYSTEM CONTAINS NO ATOMS");

    const unknown = [_]zinq.molecular_system.Atom{.{ .element = "Xx", .coordinates = .{ 0, 0, 0 } }};

    try expectFieldRejected("system", .{ .atoms = &unknown }, "UNKNOWN ELEMENT 'Xx' IN MOLECULAR SYSTEM");

    try expectFieldRejected("basis", "", "BASIS SET G94 PATH IS EMPTY");
}

test "Conflicting Integral-Direct and RI Options, Zero Screening, and Invalid COSX Grids Are Rejected" {
    var opt = valid;

    opt.integral_direct, opt.aux_basis = .{ .{}, "builtin:def2-universal-jkfit" };

    try expectRejected(opt, "INTEGRAL DIRECT AND DENSITY FITTING (RI) ARE MUTUALLY EXCLUSIVE");

    opt.integral_direct, opt.aux_basis = .{ .{ .screening = 0 }, null };

    try expectRejected(opt, "INTEGRAL DIRECT SCREENING THRESHOLD MUST BE GREATER THAN 0");

    opt.integral_direct, opt.response = .{ .{}, .{} };

    try expectRejected(opt, "CPHF RESPONSE PROPERTIES ARE NOT SUPPORTED FOR INTEGRAL DIRECT HARTREE-FOCK");

    opt.response, opt.write.integrals.coulomb = .{ null, "J.mat" };

    try expectRejected(opt, "COULOMB INTEGRALS WRITE REQUESTED BUT INTEGRAL DIRECT HARTREE-FOCK IS ENABLED");

    const message = "COSX GRID REQUIRES RADIAL POINTS > 0 AND ANGULAR SIZE 50, 74, 110, 302, 590, OR 974";

    try expectFieldRejected("cosx", .{ .grid = .{ .radial = 0 } }, message);

    try expectFieldRejected("cosx", .{ .grid = .{ .angular = 100 } }, message);
}

test "Zero Iterations and Zero Threshold of the CPHF Response Are Rejected" {
    try expectFieldRejected("response", .{ .iterations = 0 }, "CPHF RESPONSE ITERATIONS MUST BE GREATER THAN 0");

    try expectFieldRejected("response", .{ .threshold = 0 }, "CPHF RESPONSE THRESHOLD MUST BE GREATER THAN 0");
}

test "Nonpositive Finite-Difference Steps and Thresholds of Gradients and Hessians Are Rejected" {
    const step, const threshold = .{
        "FINITE DIFFERENCE STEP MUST BE GREATER THAN 0",

        "FINITE DIFFERENCE CONVERGENCE THRESHOLD MUST BE GREATER THAN 0",
    };

    try expectFieldRejected("gradient", .{ .numeric = .{ .step = 0 } }, step);

    try expectFieldRejected("gradient", .{ .numeric = .{ .threshold = 0 } }, threshold);

    try expectFieldRejected("hessian", .{ .numeric = .{ .step = -1 } }, step);

    try expectFieldRejected("hessian", .{ .numeric = .{ .threshold = -1 } }, threshold);

    try expectFieldRejected("hessian", .{ .seminumeric = .{ .step = 0 } }, step);

    try expectFieldRejected("hessian", .{ .seminumeric = .{ .threshold = 0 } }, threshold);

    try expectFieldRejected("optimize", .{ .bfgs = .{ .gradient = .{ .numeric = .{ .step = 0 } } } }, step);
}

test "Zero Iterations, Step, Trust Radius, and Convergence Limits of the Geometry Optimization Are Rejected" {
    const iterations, const limits = .{
        "OPTIMIZATION ITERATIONS MUST BE GREATER THAN 0",

        "OPTIMIZATION CONVERGENCE LIMITS MUST BE GREATER THAN 0",
    };

    try expectFieldRejected("optimize", .{ .bfgs = .{ .iterations = 0 } }, iterations);

    try expectFieldRejected("optimize", .{ .steepest_descent = .{ .iterations = 0 } }, iterations);

    try expectFieldRejected("optimize", .{ .bfgs = .{ .trust_radius = 0 } }, "BFGS TRUST RADIUS MUST BE GREATER THAN 0");

    try expectFieldRejected("optimize", .{ .steepest_descent = .{ .step = 0 } }, "STEEPEST DESCENT STEP MUST BE GREATER THAN 0");

    try expectFieldRejected("optimize", .{ .bfgs = .{ .convergence = .{ .gradient_max = 0 } } }, limits);
    try expectFieldRejected("optimize", .{ .bfgs = .{ .convergence = .{ .gradient_rms = 0 } } }, limits);

    try expectFieldRejected("optimize", .{ .bfgs = .{ .convergence = .{ .step_max = 0 } } }, limits);

    try expectFieldRejected("optimize", .{ .steepest_descent = .{ .convergence = .{ .step_rms = 0 } } }, limits);
}

test "Frequencies Without a Hessian and Unphysical Temperature, Pressure, or Symmetry Number Are Rejected" {
    try expectFieldRejected("frequency", .{}, "FREQUENCY CALCULATION REQUESTED BUT HESSIAN IS NOT CALCULATED");

    var opt = valid;

    opt.hessian = .{ .seminumeric = .{} };

    for ([_]f64{ 0, -1, std.math.inf(f64), std.math.nan(f64) }) |value| {
        opt.frequency = .{ .temperature = value };

        try expectRejected(opt, "THERMOCHEMISTRY TEMPERATURE MUST BE FINITE AND GREATER THAN 0");

        opt.frequency = .{ .pressure = value };

        try expectRejected(opt, "THERMOCHEMISTRY PRESSURE MUST BE FINITE AND GREATER THAN 0");
    }

    opt.frequency = .{ .symmetry_number = 0 };

    try expectRejected(opt, "ROTATIONAL SYMMETRY NUMBER MUST BE GREATER THAN 0");
}

test "Writing a Gradient, Hessian, or Integral Derivative That Is Not Calculated Is Rejected" {
    try expectFieldRejected("write", .{ .gradient = "g.mat" }, "GRADIENT WRITE REQUESTED BUT GRADIENT IS NOT CALCULATED");

    try expectFieldRejected("write", .{ .hessian = "h.mat" }, "HESSIAN WRITE REQUESTED BUT HESSIAN IS NOT CALCULATED");

    inline for (.{ "coulomb", "hamiltonian", "kinetic", "nuclear", "overlap" }) |name| {
        var opt = valid;

        @field(opt.write.integrals, name ++ "_d1") = "d.mat";

        var buffer: [128]u8 = undefined;

        const format = "{s} DERIVATIVE WRITE REQUESTED BUT {s} DERIVATIVE IS NOT CALCULATED";

        var upper: [name.len]u8 = undefined;

        _ = std.ascii.upperString(&upper, name);

        try expectRejected(opt, try std.fmt.bufPrint(&buffer, format, .{ &upper, &upper }));
    }
}

test "Invalid Cube Spacing, Padding, Output Paths, and Orbital Indices Are Rejected" {
    try expectFieldRejected("write", .{ .cube = .{ .spacing = 0 } }, "CUBE GRID SPACING MUST BE GREATER THAN 0");

    try expectFieldRejected("write", .{ .cube = .{ .padding = -1 } }, "CUBE GRID PADDING MUST BE NON-NEGATIVE");

    try expectFieldRejected("write", .{ .cube = .{ .density = "" } }, "CUBE DENSITY OUTPUT PATH CANNOT BE EMPTY");

    try expectFieldRejected("write", .{ .cube = .{ .orbitals = .{ .path = "" } } }, "CUBE ORBITALS OUTPUT PATH CANNOT BE EMPTY");

    var opt = valid;

    opt.write.cube.orbitals = .{ .path = "o.cube", .indices = &.{} };

    try expectRejected(opt, "CUBE ORBITAL INDICES LIST CANNOT BE EMPTY");

    opt.write.cube.orbitals = .{ .path = "o.cube", .indices = &.{ 1, 0 } };

    try expectRejected(opt, "CUBE ORBITAL INDICES MUST BE 1-BASED");
}

test "Charge and Multiplicity Incompatible with the Electron Count of H2 Are Rejected" {
    var opt = valid;

    opt.charge = 2;

    try expectFailure(opt, error.InvalidInput, "NUMBER OF ELECTRONS MUST BE GREATER THAN 0");

    opt.charge = 1;

    try expectFailure(opt, error.InvalidInput, "CHARGE AND MULTIPLICITY ARE INCOMPATIBLE WITH THE NUMBER OF ELECTRONS");

    opt.charge, opt.multiplicity, opt.generalized = .{ 0, 5, .{} };

    try expectFailure(opt, error.InvalidInput, "MULTIPLICITY IS INCOMPATIBLE WITH THE NUMBER OF ELECTRONS");
}

test "Zero Multiplicity and Empty Basis Path Are Rejected by a Full Run Before the Molecule Is Built" {
    var opt = valid;

    opt.multiplicity = 0;

    try expectFailure(opt, error.InvalidInput, "MULTIPLICITY MUST BE GREATER THAN 0");

    opt = valid;

    opt.basis = "";

    try expectFailure(opt, error.InvalidInput, "BASIS SET G94 PATH IS EMPTY");
}

test "Unknown Builtin Basis Set and Missing XYZ and Basis Files Are Reported by Name" {
    var opt = valid;

    opt.basis = "builtin:nonsense";

    try expectFailure(opt, error.InvalidInput, "BUILTIN BASIS SET 'nonsense' NOT FOUND");

    opt = valid;

    opt.system = .{ .path = "nonexistent.xyz" };

    try expectFailure(opt, error.FileNotFound, "SYSTEM FILE 'nonexistent.xyz' DOES NOT EXIST");

    opt = valid;

    opt.basis = "nonexistent.g94";

    try expectFailure(opt, error.FileNotFound, "BASIS FILE 'nonexistent.g94' IS NOT ACCESSIBLE");
}

test "Basis Set with Too Few Functions or Linearly Dependent Functions Is Rejected" {
    var opt = valid;

    opt.system, opt.charge, opt.multiplicity, opt.generalized = .{ .{ .atoms = h2[0..1] }, -1, 3, .{} };

    try expectFailure(opt, error.InvalidInput, "BASIS SET 'builtin:sto-3g' WITH 1 SPATIAL FUNCTIONS CANNOT HOLD 2 ALPHA ELECTRONS");

    const fused = [_]zinq.molecular_system.Atom{ h2[0], .{ .element = "H", .coordinates = .{ 0, 0, 1e-5 } } };

    opt = valid;

    opt.system = .{ .atoms = &fused };

    try expectFailure(opt, error.InvalidInput, "BASIS SET IS LINEARLY DEPENDENT WITH SMALLEST OVERLAP EIGENVALUE ");
}

/// Expects the calculation to fail with the given error and a message starting with the given text.
fn expectFailure(opt: zinq.hartree_fock.Options, expected: anyerror, message: []const u8) !void {
    var buffer: [512]u8 = undefined;

    var writer = std.Io.Writer.fixed(&buffer);

    zinq.read_write.log_capture = &writer;
    defer zinq.read_write.log_capture = null;

    if (zinq.electronic_structure.run(f64, std.testing.io, opt, false, gpa)) |result| {
        var res = result;

        res.deinit(gpa);

        std.debug.print("INPUT WAS ACCEPTED INSTEAD OF REJECTED WITH '{s}'\n", .{message});

        return error.TestUnexpectedResult;
    } else |err| {
        try std.testing.expectStringStartsWith(writer.buffered(), message);

        try std.testing.expectEqual(expected, err);
    }
}

/// Expects the valid input to be rejected with the message after one of its options is replaced.
fn expectFieldRejected(comptime field: []const u8, value: @FieldType(zinq.hartree_fock.Options, field), message: []const u8) !void {
    var opt = valid;

    @field(opt, field) = value;

    try expectRejected(opt, message);
}

/// Expects the validation to reject the input with exactly the given message.
fn expectRejected(opt: zinq.hartree_fock.Options, message: []const u8) !void {
    var buffer: [512]u8 = undefined;

    var writer = std.Io.Writer.fixed(&buffer);

    zinq.read_write.log_capture = &writer;
    defer zinq.read_write.log_capture = null;

    try std.testing.expectError(error.InvalidInput, zinq.validation.checkInvalidInput(opt));

    try std.testing.expectEqualStrings(message, writer.buffered());
}
