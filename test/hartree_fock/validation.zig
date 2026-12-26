//! Tests that inconsistent Hartree-Fock inputs are rejected with the message naming their cause and that valid ones are accepted.

const std = @import("std");
const zinq = @import("zinq");

const changed = @import("../support.zig").changed;
const expectAccepted = @import("../support.zig").expectAccepted;
const expectDifferenceRejections = @import("../support.zig").expectDifferenceRejections;
const expectError = @import("../support.zig").expectError;
const expectFailure = @import("../support.zig").expectFailure;
const expectFailures = @import("../support.zig").expectFailures;
const expectRejections = @import("../support.zig").expectRejections;
const h2 = @import("../molecules.zig").h2;
const solve = @import("../support.zig").solve;

/// Valid input from which every rejected input differs in the tested options only.
const valid = zinq.hartree_fock.Options{ .system = .{ .atoms = &h2 }, .basis = "builtin:sto-3g" };

// Guards against checks that are too strict.
test "Minimal Input and Input with Consistent Derivative, Optimization, and Write Options Pass the Validation" {
    const changes = .{
        .{},
        .{
            .multiplicity = 3,
            .generalized = .{ .fix_spin = false },
            .gradient = .{ .analytic = .{} },
            .hessian = .{ .seminumeric = .{} },
            .frequency = .{},
            .response = .{},
            .optimize = .{ .bfgs = .{} },
            .write = .{ .gradient = "g.mat", .hessian = "h.mat", .integrals = .{ .overlap_d1 = "dS.mat" } },
        },
    };

    try expectAccepted(valid, changes);
}

// Every comparison with NaN is false, so a check written as threshold <= 0 would let it pass.
test "Zero Iterations, Nonpositive or NaN SCF Threshold, and Zero Threads Are Rejected" {
    try expectRejections(valid, .{
        .{ "SCF ITERATIONS MUST BE GREATER THAN 0", .{ .iterations = 0 } },
        .{ "SCF CONVERGENCE THRESHOLD MUST BE GREA", .{ .threshold = 0 } },
        .{ "SCF CONVERGENCE THRESHOLD MUST BE ", .{ .threshold = -1e-8 } },
        .{ "SCF CONVERGENCE THRESH", .{ .threshold = std.math.nan(f64) } },

        .{ "THREAD COUNT MUST BE GREATER THAN 0", .{ .nthreads = 0 } },
    });
}

// Restricted Hartree-Fock can describe only closed shells.
test "Zero Multiplicity and an Open Shell in Restricted Hartree-Fock Are Rejected" {
    try expectRejections(valid, .{
        .{ "MULTIPLICITY MUST BE GREATER THAN 0", .{ .multiplicity = 0 } },
        .{ "OPEN SHELL IS NOT SUPPORTED UNLESS ", .{ .multiplicity = 3 } },
    });
}

// The message must name the missing part or the unknown symbol.
test "Empty XYZ Path, Empty Atom List, Unknown Element, and Empty Basis Path Are Rejected" {
    try expectRejections(valid, .{
        .{ "MOLECULAR SYSTEM XYZ PATH IS EMPTY", .{ .system = .{ .path = "" } } },
        .{ "MOLECULAR SYSTEM CONTAINS NO AT", .{ .system = .{ .atoms = &.{} } } },

        .{ "UNKNOWN ELEMENT 'Xx' IN MOLECULAR SYSTEM", .{ .system = .{ .atoms = &.{.{ .element = "Xx", .coordinates = .{ 0, 0, 0 } }} } } },

        .{ "BASIS SET G94 PATH IS EMPTY", .{ .basis = "" } },
    });
}

// The direct algorithm never keeps the integrals that the response and the output need.
test "Conflicting Integral-Direct and RI Options, Zero Screening, and Invalid COSX Grids Are Rejected" {
    try expectRejections(changed(valid, .{ .integral_direct = .{} }), .{
        .{ "INTEGRAL DIRECT AND DENSITY FITTING (RI) ARE MUTUALLY EXCLUSIVE", .{ .aux_basis = "x" } },
        .{ "INTEGRAL DIRECT SCREENING THRESHOLD MUST ", .{ .integral_direct = .{ .screening = 0 } } },
        .{ "CPHF RESPONSE PROPERTIES ARE NOT SUPPORTED FOR INTEGRAL DIRECT H", .{ .response = .{} } },
        .{ "COULOMB INTEGRALS WRITE REQUE", .{ .write = .{ .integrals = .{ .coulomb = "J.mat" } } } },
    });

    try expectRejections(valid, .{
        .{ "COSX GRID REQUIRES RADIAL POINTS > 0 AND ANGULAR SIZE 50, 74, 110, 302, 590, OR ", .{ .cosx = .{ .grid = .{ .radial = 0 } } } },
        .{ "COSX GRID REQUIRES RADIAL POINTS > 0 AND ANGULAR SIZE 50, 74, 110, 302, 590, ", .{ .cosx = .{ .grid = .{ .angular = 100 } } } },
    });
}

// Such equations could not be solved.
test "Zero Iterations and Zero Threshold of the CPHF Response Are Rejected" {
    try expectRejections(valid, .{
        .{ "CPHF RESPONSE ITERATIONS MUST BE GREATER THAN", .{ .response = .{ .iterations = 0 } } },
        .{ "CPHF RESPONSE THRESHOLD MUST BE GREATER THAN 0", .{ .response = .{ .threshold = 0 } } },
    });
}

// The rules hold for gradients, both kinds of Hessians, and gradients inside an optimization.
test "Nonpositive Finite-Difference Steps and Thresholds of Gradients and Hessians Are Rejected" {
    try expectDifferenceRejections(valid);
}

// Each of the four limits has its own check.
test "Zero Iterations, Step, Trust Radius, and Convergence Limits of the Geometry Optimization Are Rejected" {
    try expectRejections(valid, .{
        .{ "OPTIMIZATION ITERATIONS MUST BE GREATER TH", .{ .optimize = .{ .bfgs = .{ .iterations = 0 } } } },
        .{ "OPTIMIZATION ITERATIONS MUST B", .{ .optimize = .{ .steepest_descent = .{ .iterations = 0 } } } },
        .{ "BFGS TRUST RADIUS MUST BE GREATER THAN 0", .{ .optimize = .{ .bfgs = .{ .trust_radius = 0 } } } },
        .{ "STEEPEST DESCENT STEP MUST BE GREATE", .{ .optimize = .{ .steepest_descent = .{ .step = 0 } } } },
        .{ "OPTIMIZATION CONVERG", .{ .optimize = .{ .bfgs = .{ .convergence = .{ .gradient_max = 0 } } } } },
        .{ "OPTIMIZATION CONVERG", .{ .optimize = .{ .bfgs = .{ .convergence = .{ .gradient_rms = 0 } } } } },
        .{ "OPTIMIZATION CONVERGENCE", .{ .optimize = .{ .bfgs = .{ .convergence = .{ .step_max = 0 } } } } },

        .{ "OPTIMIZATION CONVERGENCE LIMITS MUST BE GR", .{ .optimize = .{ .steepest_descent = .{ .convergence = .{ .step_rms = 0 } } } } },
    });
}

// The entropy contains the logarithm of the temperature and of the pressure and is infinite or undefined otherwise.
test "Frequencies Without a Hessian and Unphysical Temperature, Pressure, or Symmetry Number Are Rejected" {
    const nan, const inf = .{ std.math.nan(f64), std.math.inf(f64) };

    try expectRejections(valid, .{
        .{ "FREQUENCY CALCULATION REQUESTED BUT HESSIAN IS NOT CALCULATED", .{ .frequency = .{} } },
    });

    try expectRejections(changed(valid, .{ .hessian = .{ .seminumeric = .{} } }), .{
        .{ "THERMOCHEMISTRY TEMPERATURE MUST BE FINITE AND GREATE", .{ .frequency = .{ .temperature = 0 } } },
        .{ "THERMOCHEMISTRY TEMPERATURE MUST BE FINITE AND GREAT", .{ .frequency = .{ .temperature = -1 } } },
        .{ "THERMOCHEMISTRY TEMPERATURE MUST BE FINITE AND GREA", .{ .frequency = .{ .temperature = inf } } },
        .{ "THERMOCHEMISTRY TEMPERATURE MUST BE FINITE AND GREA", .{ .frequency = .{ .temperature = nan } } },
        .{ "THERMOCHEMISTRY PRESSURE MUST BE FINITE AND GREATER THAN", .{ .frequency = .{ .pressure = 0 } } },
        .{ "THERMOCHEMISTRY PRESSURE MUST BE FINITE AND GREATER THA", .{ .frequency = .{ .pressure = -1 } } },
        .{ "THERMOCHEMISTRY PRESSURE MUST BE FINITE AND GREATER TH", .{ .frequency = .{ .pressure = inf } } },
        .{ "THERMOCHEMISTRY PRESSURE MUST BE FINITE AND GREATER TH", .{ .frequency = .{ .pressure = nan } } },
        .{ "ROTATIONAL SYMMETRY NUMBER MUST BE GREATER THAN 0", .{ .frequency = .{ .symmetry_number = 0 } } },
    });
}

// The requested file would otherwise be missing without any explanation.
test "Writing a Gradient, Hessian, or Integral Derivative That Is Not Calculated Is Rejected" {
    try expectRejections(valid, .{
        .{ "GRADIENT WRITE REQUESTED BUT GRADIENT IS NOT CALCULA", .{ .write = .{ .gradient = "g.mat" } } },
        .{ "HESSIAN WRITE REQUESTED BUT HESSIAN IS NOT CALCULATED", .{ .write = .{ .hessian = "h.mat" } } },
        .{ "COULOMB DERIVATIVE WRITE REQUEST", .{ .write = .{ .integrals = .{ .coulomb_d1 = "d.mat" } } } },
        .{ "HAMILTONIAN DERIVATIVE WRITE", .{ .write = .{ .integrals = .{ .hamiltonian_d1 = "d.mat" } } } },
        .{ "KINETIC DERIVATIVE WRITE REQUEST", .{ .write = .{ .integrals = .{ .kinetic_d1 = "d.mat" } } } },
        .{ "NUCLEAR DERIVATIVE WRITE REQUEST", .{ .write = .{ .integrals = .{ .nuclear_d1 = "d.mat" } } } },
        .{ "OVERLAP DERIVATIVE WRITE REQUEST", .{ .write = .{ .integrals = .{ .overlap_d1 = "d.mat" } } } },
    });
}

// The orbitals are counted from 1.
test "Invalid Cube Spacing, Padding, Output Paths, and Orbital Indices Are Rejected" {
    try expectRejections(valid, .{
        .{ "CUBE GRID SPACING MUST BE GREATER THAN ", .{ .write = .{ .cube = .{ .spacing = 0 } } } },
        .{ "CUBE GRID PADDING MUST BE NON-NEGATIVE", .{ .write = .{ .cube = .{ .padding = -1 } } } },
        .{ "CUBE DENSITY OUTPUT PATH CANNOT BE EMP", .{ .write = .{ .cube = .{ .density = "" } } } },
        .{ "CUBE ORBITALS OUTPUT PAT", .{ .write = .{ .cube = .{ .orbitals = .{ .path = "" } } } } },

        .{ "CUBE ORBITAL INDICES LIST CANNOT BE EMPT", .{ .write = .{ .cube = .{ .orbitals = .{ .path = "o.cube", .indices = &.{} } } } } },
        .{ "CUBE ORBITAL INDICES MUST BE 1-BAS", .{ .write = .{ .cube = .{ .orbitals = .{ .path = "o.cube", .indices = &.{ 1, 0 } } } } } },
    });
}

// These errors depend on the number of electrons and appear only after the molecule is built.
test "Charge and Multiplicity Incompatible with the Electron Count of H2 Are Rejected" {
    try expectFailures(valid, .{
        .{ "NUMBER OF ELECTRONS MUST BE GREATER THAN 0", .{ .charge = 2 } },
        .{ "CHARGE AND MULTIPLICITY ARE INCOMPATIBLE W", .{ .charge = 1 } },

        .{ "MULTIPLICITY IS INCOMPATIBLE WITH THE NUMBER OF ELECTRONS", .{ .multiplicity = 5, .generalized = .{} } },
    });
}

// Receiving the message of the validation proves that the options are checked first.
test "Zero Multiplicity and Empty Basis Path Are Rejected by a Full Run Before the Molecule Is Built" {
    try expectFailures(valid, .{
        .{ "MULTIPLICITY MUST BE ", .{ .multiplicity = 0 } },
        .{ "BASIS SET G94 PATH IS EMPTY", .{ .basis = "" } },
    });
}

// The messages must contain the given name so that a typing error can be found.
test "Unknown Builtin Basis Set and Missing XYZ and Basis Files Are Reported by Name" {
    try expectFailure(changed(valid, .{ .basis = "builtin:nonsense" }), "BUILTIN BASIS SET 'nonsense' NOT FOUND");

    var opt = changed(valid, .{ .system = .{ .path = "nonexistent.xyz" } });

    try expectError(error.FileNotFound, "SYSTEM FILE 'nonexistent.xyz' DOES NOT EXIST", solve, .{opt});

    opt = changed(valid, .{ .basis = "nonexistent.g94" });

    try expectError(error.FileNotFound, "BASIS FILE 'nonexistent.g94' IS NOT ACCESSIBLE", solve, .{opt});
}

// Two alpha electrons do not fit into one function, and atoms at the same place have nearly identical functions.
test "Basis Set with Too Few Functions or Linearly Dependent Functions Is Rejected" {
    const close = [_]@TypeOf(h2[0]){ h2[0], .{ .element = "H", .coordinates = .{ 0, 0, 1e-5 } } };

    try expectFailures(valid, .{
        .{ "BASIS SET 'builtin:sto-3g' WITH ", .{ .system = .{ .atoms = h2[0..1] }, .charge = -1, .multiplicity = 3, .generalized = .{} } },

        .{ "BASIS SET IS LINEARLY DEPENDENT WITH SMALLEST OVERLAP EIGENVALUE ", .{ .system = .{ .atoms = &close } } },
    });
}
