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

// Validates an input with the required options only and one that combines an open shell, derivatives, an optimization, frequencies, the orbital response, and output files. All these options are consistent with each other because everything that is written or analysed is also calculated, so both inputs must be accepted. This guards against checks that are too strict, which the tests of rejected inputs cannot notice.
test "Minimal Input and Input with Consistent Derivative, Optimization, and Write Options Pass the Validation" {
    try zinq.validation.checkInvalidInput(valid);

    var opt = valid;

    opt.multiplicity, opt.generalized = .{ 3, .{ .fix_spin = false } };

    opt.gradient, opt.hessian, opt.frequency, opt.response = .{ .{ .analytic = .{} }, .{ .seminumeric = .{} }, .{}, .{} };

    opt.optimize = .{ .bfgs = .{} };

    opt.write = .{ .gradient = "g.mat", .hessian = "h.mat", .integrals = .{ .overlap_d1 = "dS.mat" } };

    try zinq.validation.checkInvalidInput(opt);
}

// Rejects settings with which the SCF could not run or finish. Zero iterations calculate nothing, the change of the energy can never fall below a threshold that is zero or negative, and at least one thread is needed to do the work. NaN is tested separately because every comparison with it is false, so a check written as threshold <= 0 would let it pass.
test "Zero Iterations, Nonpositive or NaN SCF Threshold, and Zero Threads Are Rejected" {
    try expectFieldRejected("iterations", 0, "SCF ITERATIONS MUST BE GREATER THAN 0");

    for ([_]f64{ 0, -1e-8, std.math.nan(f64) }) |threshold| {
        try expectFieldRejected("threshold", threshold, "SCF CONVERGENCE THRESHOLD MUST BE GREATER THAN 0");
    }

    try expectFieldRejected("nthreads", 0, "THREAD COUNT MUST BE GREATER THAN 0");
}

// Rejects a multiplicity of zero, which cannot exist because 2S+1 is at least 1, and a triplet without the generalized method. Restricted Hartree-Fock places two electrons of opposite spin in every orbital and can describe only closed shells, so an open shell must be refused instead of being calculated silently as a singlet.
test "Zero Multiplicity and an Open Shell in Restricted Hartree-Fock Are Rejected" {
    try expectFieldRejected("multiplicity", 0, "MULTIPLICITY MUST BE GREATER THAN 0");

    try expectFieldRejected("multiplicity", 3, "OPEN SHELL IS NOT SUPPORTED UNLESS GENERALIZED HARTREE-FOCK IS ENABLED");
}

// Rejects inputs without a molecule or a basis set and an atom with a nonexistent element symbol. The nuclear charges and the basis functions, and thus the Hamiltonian, are undefined in all these cases, and the message must name the missing part or the unknown symbol so that the user can correct it.
test "Empty XYZ Path, Empty Atom List, Unknown Element, and Empty Basis Path Are Rejected" {
    try expectFieldRejected("system", .{ .path = "" }, "MOLECULAR SYSTEM XYZ PATH IS EMPTY");

    try expectFieldRejected("system", .{ .atoms = &.{} }, "MOLECULAR SYSTEM CONTAINS NO ATOMS");

    const unknown = [_]zinq.molecular_system.Atom{.{ .element = "Xx", .coordinates = .{ 0, 0, 0 } }};

    try expectFieldRejected("system", .{ .atoms = &unknown }, "UNKNOWN ELEMENT 'Xx' IN MOLECULAR SYSTEM");

    try expectFieldRejected("basis", "", "BASIS SET G94 PATH IS EMPTY");
}

// Rejects combinations of integral algorithms that contradict each other. Integral-direct and density-fitted calculations are two alternative ways of building the Fock matrix, the orbital response and the output of integrals need stored integrals that the direct algorithm never keeps, a screening threshold must be positive to have a meaning, and the angular grids exist only for certain numbers of points.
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

// Rejects settings with which the response equations could not be solved. They are solved iteratively like the SCF, so at least one iteration is needed, and the change of the solution can never fall below a threshold of zero.
test "Zero Iterations and Zero Threshold of the CPHF Response Are Rejected" {
    try expectFieldRejected("response", .{ .iterations = 0 }, "CPHF RESPONSE ITERATIONS MUST BE GREATER THAN 0");

    try expectFieldRejected("response", .{ .threshold = 0 }, "CPHF RESPONSE THRESHOLD MUST BE GREATER THAN 0");
}

// Rejects finite differences with a step or a convergence threshold that is not positive. The difference of energies or gradients is divided by the step, so a zero step would divide by zero, and the calculations at the displaced geometries could never converge to a zero threshold. The same rules must hold for gradients, both kinds of Hessians, and gradients used inside an optimization.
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

// Rejects settings with which an optimization could not move or finish. A zero trust radius or a zero step keeps the geometry in place, no iterations do nothing, and the gradient and the displacement can never fall below limits of zero. Each of the four limits is tested because each has its own check.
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

// Rejects frequencies without the Hessian from which they are calculated and conditions without a physical meaning. The entropy contains the logarithm of the temperature and of the pressure, and the rotational partition function is divided by the symmetry number, so these must be positive, and infinite or NaN values would only produce meaningless results.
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

// Rejects the output of quantities that the calculation does not produce. Without this check the calculation would run to its end and the requested file would be missing without any explanation, so the input must be refused at the start with the name of the quantity. All integral derivatives are tested because their checks are generated from the names.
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

// Rejects settings with which no meaningful cube file can be written. The number of grid points is the size of the box divided by the spacing, so the spacing must be positive, a negative padding would cut the molecule off, a file needs a name, and orbitals are counted from 1, so an empty list or the index 0 does not select any orbital.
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

// Runs H2 with charges and multiplicities that its electrons cannot satisfy. A charge of 2 leaves no electrons, one electron always has the spin 1/2 and cannot form a singlet, and two electrons have at most the multiplicity 3 and cannot form a quintet. These errors depend on the number of electrons, so they appear only after the molecule is built and not in the validation of the options.
test "Charge and Multiplicity Incompatible with the Electron Count of H2 Are Rejected" {
    var opt = valid;

    opt.charge = 2;

    try expectFailure(opt, error.InvalidInput, "NUMBER OF ELECTRONS MUST BE GREATER THAN 0");

    opt.charge = 1;

    try expectFailure(opt, error.InvalidInput, "CHARGE AND MULTIPLICITY ARE INCOMPATIBLE WITH THE NUMBER OF ELECTRONS");

    opt.charge, opt.multiplicity, opt.generalized = .{ 0, 5, .{} };

    try expectFailure(opt, error.InvalidInput, "MULTIPLICITY IS INCOMPATIBLE WITH THE NUMBER OF ELECTRONS");
}

// Runs a full calculation with invalid options and checks the message. The construction of the molecule would also fail for these inputs, but with an error that does not explain the cause, so receiving the message of the validation proves that the options are checked first.
test "Zero Multiplicity and Empty Basis Path Are Rejected by a Full Run Before the Molecule Is Built" {
    var opt = valid;

    opt.multiplicity = 0;

    try expectFailure(opt, error.InvalidInput, "MULTIPLICITY MUST BE GREATER THAN 0");

    opt = valid;

    opt.basis = "";

    try expectFailure(opt, error.InvalidInput, "BASIS SET G94 PATH IS EMPTY");
}

// Runs calculations that refer to a basis set or files that do not exist. The validation cannot know this from the input alone, so the errors arise when the files are opened, and the messages must contain the given name so that the user can find a typing error.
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

// Runs calculations whose basis set cannot describe the state. The Pauli principle allows only one electron of each spin in a spatial orbital, so two alpha electrons do not fit into a single function, and two hydrogen atoms at nearly the same place have nearly identical functions, whose overlap matrix is almost singular and would amplify round-off errors when the orbitals are orthogonalized.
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
