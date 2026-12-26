//! Tests that inconsistent CASSCF inputs are rejected with the message naming their cause and that valid ones are accepted.

const std = @import("std");
const zinq = @import("zinq");

const changed = @import("../support.zig").changed;
const expectAccepted = @import("../support.zig").expectAccepted;
const expectDifferenceRejections = @import("../support.zig").expectDifferenceRejections;
const expectError = @import("../support.zig").expectError;
const expectFailures = @import("../support.zig").expectFailures;
const expectOutputRejections = @import("../support.zig").expectOutputRejections;
const expectReferenceRejections = @import("../support.zig").expectReferenceRejections;
const expectRejections = @import("../support.zig").expectRejections;
const expectStateRejections = @import("../support.zig").expectStateRejections;
const h2 = @import("../molecules.zig").h2;
const solve = @import("../support.zig").solve;

/// Valid input from which every rejected input differs in the tested options only.
const valid = zinq.casscf.Options{
    .hartree_fock = .{ .system = .{ .atoms = &h2 }, .basis = "builtin:sto-3g" },
    .active_electrons = 2,
    .active_orbitals = 2,
};

// Guards against checks that are too strict.
test "Minimal Input and an Input with Consistent States, Weights, Derivatives, and Output Pass the Validation" {
    const changes = .{
        .{},
        .{
            .nstate = 3,
            .weights = &.{ 2, 1, 0 },
            .active_indices = &.{ 2, 1 },
            .spin_penalty = 2,
            .gradient = .{ .analytic = .{ .states = &.{ 0, 2 } } },
            .hessian = .{ .seminumeric = .{ .states = &.{1} } },
            .optimize = .{ .bfgs = .{ .gradient = .{ .analytic = .{ .states = &.{2} } } } },
            .nacv = .{ .numeric = .{ .pairs = &.{.{ 1, 2 }} } },
            .frequency = .{},
            .write = .{ .gradient = "g.mat", .hessian = "h.mat", .nacv = "d.mat", .orbitals = "c.mat" },
        },
    };

    try expectAccepted(valid, changes);
}

// The unpaired electrons must have the parity of the active electrons and fit into the active orbitals.
test "CASSCF Active Spaces That Cannot Hold the Electrons with the Requested Spin Are Rejected" {
    try expectRejections(valid, .{
        .{ "CASSCF ACTIVE ELECTRONS AND ACTIVE ORB", .{ .active_electrons = 0 } },
        .{ "CASSCF ACTIVE ELECTRONS AND ACTIVE ORBI", .{ .active_orbitals = 0 } },
        .{ "CASSCF MULTIPLICITY MUST BE GREATER THAN 0", .{ .multiplicity = 0 } },
        .{ "CASSCF ACTIVE ELECTRONS AND MULTIPLICITY A", .{ .multiplicity = 2 } },
        .{ "CASSCF SPIN PENALTY MUST BE FINITE AND NO", .{ .spin_penalty = -1 } },

        .{ "CASSCF ACTIVE ELECTRONS EXCEED TWICE THE NUMBER OF ACTIV", .{ .active_electrons = 4, .active_orbitals = 1 } },
        .{ "CASSCF MULTIPLICITY EXCEEDS MAXIMUM SPIN OF THE ACTIVE SPACE", .{ .active_orbitals = 1, .multiplicity = 3 } },
    });
}

// The orbitals are counted from one, and which of them are occupied is known only after the reference is solved.
test "Active Orbital Selections with Wrong Counts, Numbers, or Occupations Are Rejected (STO-3G)" {
    try expectRejections(valid, .{
        .{ "CASSCF ACTIVE INDICES COUNT MUST MATCH AC", .{ .active_indices = &.{1} } },
        .{ "CASSCF ACTIVE INDICES MUST BE 1-BASE", .{ .active_indices = &.{ 0, 1 } } },
        .{ "CASSCF ACTIVE INDICES MUST BE UNIQUE", .{ .active_indices = &.{ 1, 1 } } },
    });

    try expectFailures(valid, .{
        .{ "CASSCF ACTIVE ORBITAL INDEX 3 EXCEEDS THE 2 MOLECULAR ORBITALS", .{ .active_indices = &.{ 1, 3 } } },
        .{ "CASSCF ACTIVE INDICES MUST SELECT 1 OCCUPIED ", .{ .active_orbitals = 1, .active_indices = &.{2} } },
    });
}

// A negative weight would maximize the energy of its state, and vanishing weights cannot be normalized.
test "Missing, Negative, Undefined, and Vanishing State Weights Are Rejected" {
    try expectRejections(changed(valid, .{ .nstate = 2 }), .{
        .{ "CASSCF WEIGHTS COUNT MUST MATCH NUMBER OF STATE", .{ .weights = &.{1} } },
        .{ "CASSCF STATE WEIGHTS MUST BE NON-NEGATIVE", .{ .weights = &.{ 1, -1 } } },
        .{ "CASSCF STATE WEIGHTS MUST ", .{ .weights = &.{ 1, std.math.nan(f64) } } },
        .{ "CASSCF STATE WEIGHTS SUM MUST BE GREATER T", .{ .weights = &.{ 0, 0 } } },
    });
}

// These sizes can be compared only with the solved reference, which has two electrons, two orbitals, and four determinants.
test "CASSCF Spaces and State Counts Exceeding the Electrons, Orbitals, and Determinants of H2 Are Rejected (STO-3G)" {
    try expectFailures(valid, .{
        .{ "ACTIVE ELECTRONS MUST BE LESS THAN OR EQUAL TO TO", .{ .active_electrons = 4 } },
        .{ "ACTIVE PLUS CORE ORBITALS EXCEED MOLECULAR ORBITAL", .{ .active_orbitals = 3 } },
        .{ "NUMBER OF REQUESTED CASSCF STATES EXCEEDS DETERMINANT COUNT", .{ .nstate = 5 } },
    });
}

// The change of the energy is known only from the second iteration.
test "CASSCF That Does Not Converge Within the Allowed Iterations Fails with a Message (6-31G)" {
    const opt = changed(valid, .{ .hartree_fock = .{ .basis = "builtin:6-31g" }, .iterations = 1 });

    try expectError(error.CasscfDidNotConverge, "CASSCF DID NOT CONVERGE WITHIN 1 ITERATIONS", solve, .{opt});
}

// The states are counted from zero, a coupling needs two different states, and an optimization follows exactly one.
test "Gradients, Hessians, Couplings, and Optimizations of States That Are Not Calculated Are Rejected" {
    try expectStateRejections(valid, "CASSCF");
}

// The core is doubly occupied, and the transformation to molecular orbitals needs stored integrals.
test "Open-Shell, Generalized, DFT, Integral-Direct, Fitted, and Invalid References Are Rejected for CASSCF" {
    try expectReferenceRejections(valid, "CASSCF", "CASSCF");

    try expectRejections(valid, .{
        .{ "HARTREE-FOCK USES AUX_BASIS BUT CASSCF AUX_BASIS IS NO", .{ .hartree_fock = .{ .aux_basis = "x" } } },
        .{ "GENERALIZED HARTREE-FOCK IS NOT SUPPORTED FOR CASSCF", .{ .hartree_fock = .{ .generalized = .{} } } },
        .{ "CASSCF HARTREE-FOCK REFERENCE MUS", .{ .hartree_fock = .{ .generalized = .{}, .multiplicity = 3 } } },

        .{ "SCF CONVERGENCE THRESHOLD MUST BE GREATER THAN 0", .{ .hartree_fock = .{ .threshold = 0 } } },
    });
}

// Such calculations could not run or finish.
test "Nonpositive Threads, Iterations, States, Thresholds, and Finite-Difference Steps Are Rejected for CASSCF" {
    try expectRejections(valid, .{
        .{ "INVALID THREADS, ITERATIONS, THRESHOLD, OR NSTA", .{ .nthreads = 0 } },
        .{ "INVALID THREADS, ITERATIONS, THRESHOLD, OR NS", .{ .iterations = 0 } },
        .{ "INVALID THREADS, ITERATIONS, THRESHOLD, OR NSTATE", .{ .nstate = 0 } },
        .{ "INVALID THREADS, ITERATIONS, THRESHOLD, OR NST", .{ .threshold = 0 } },
        .{ "INVALID THREADS, ITERATIONS, THRESHOLD", .{ .orbital_threshold = 0 } },
    });

    try expectDifferenceRejections(valid);
}

// Only the density of the reference is available for the cube.
test "Frequencies, Files, and a Density Cube That a CASSCF Input Does Not Calculate Are Rejected" {
    try expectOutputRejections(valid, "CASSCF");
}
