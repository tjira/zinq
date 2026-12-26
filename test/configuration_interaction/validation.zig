//! Tests that inconsistent CI inputs are rejected with the message naming their cause and that valid ones are accepted.

const std = @import("std");
const zinq = @import("zinq");

const changed = @import("../support.zig").changed;
const expectAccepted = @import("../support.zig").expectAccepted;
const expectDifferenceRejections = @import("../support.zig").expectDifferenceRejections;
const expectFailures = @import("../support.zig").expectFailures;
const expectOutputRejections = @import("../support.zig").expectOutputRejections;
const expectReferenceRejections = @import("../support.zig").expectReferenceRejections;
const expectRejections = @import("../support.zig").expectRejections;
const expectStateRejections = @import("../support.zig").expectStateRejections;
const h2 = @import("../molecules.zig").h2;

/// Valid input from which every rejected input differs in the tested options only.
const valid = zinq.configuration_interaction.Options{ .hartree_fock = .{ .system = .{ .atoms = &h2 }, .basis = "builtin:sto-3g" } };

/// Valid input with both electrons in both orbitals.
const active = changed(valid, .{ .space = .{ .cas = .{ .active_electrons = 2, .active_orbitals = 2 } } });

// Guards against checks that are too strict.
test "Minimal Input and Inputs with Consistent States, Spaces, Derivatives, and Output Pass the Validation" {
    const changes = .{
        .{},
        .{
            .hartree_fock = .{ .multiplicity = 3, .generalized = .{} },
            .gradient = .{ .analytic = .{} },
        },
    };

    try expectAccepted(valid, changes);

    const change = .{
        .nstate = 3,
        .davidson = .{},
        .gradient = .{ .analytic = .{ .states = &.{ 0, 2 } } },
        .hessian = .{ .seminumeric = .{ .states = &.{1} } },
        .optimize = .{ .bfgs = .{ .gradient = .{ .analytic = .{ .states = &.{2} } } } },
        .nacv = .{ .numeric = .{ .pairs = &.{.{ 1, 2 }} } },
        .frequency = .{},
        .write = .{ .gradient = "g.mat", .hessian = "h.mat", .nacv = "d.mat" },
    };

    const complete = comptime changed(valid, change);

    const spaces = .{
        .{ .space = .{ .excitations = .{ .multiplicity = 3, .spin_penalty = 2 } } },
        .{ .space = .{ .cas = .{ .active_electrons = 2, .active_orbitals = 2, .spin_penalty = 2 } } },
    };

    try expectAccepted(complete, spaces);
}

// The level zero is the reference, which is always included, and a repeated level would duplicate determinants.
test "Empty, Zero, and Repeated Excitation Levels Are Rejected" {
    try expectRejections(valid, .{
        .{ "CI EXCITATION LEVELS LIST MUST NOT BE EMPTY", .{ .space = .{ .excitations = .{ .levels = &.{} } } } },
        .{ "CI EXCITATION LEVEL MUST BE GREATER T", .{ .space = .{ .excitations = .{ .levels = &.{ 0, 1 } } } } },
        .{ "CI EXCITATION LEVELS MUST NOT BE R", .{ .space = .{ .excitations = .{ .levels = &.{ 1, 2, 1 } } } } },
    });
}

// The spin is reached only by the penalty, and a negative one would favor the other spins.
test "Inconsistent Target Multiplicities and Spin Penalties of the Excitation Space Are Rejected" {
    try expectRejections(valid, .{
        .{ "CI TARGET MULTIPLICITY MUST", .{ .space = .{ .excitations = .{ .multiplicity = 0, .spin_penalty = 2 } } } },
        .{ "CI TARGET MULTIPLICITY IS I", .{ .space = .{ .excitations = .{ .multiplicity = 2, .spin_penalty = 2 } } } },
        .{ "CI TARGET MULTIPLICITY REQUIRES A SPIN PENALTY", .{ .space = .{ .excitations = .{ .multiplicity = 3 } } } },
        .{ "CI SPIN PENALTY MUST BE FINITE AND NON-NEGATI", .{ .space = .{ .excitations = .{ .spin_penalty = -1 } } } },
        .{ "CI SPIN PENALTY MUST BE FINITE", .{ .space = .{ .excitations = .{ .spin_penalty = std.math.inf(f64) } } } },

        .{ "CI SPIN PENALTY REQUIRES ", .{ .hartree_fock = .{ .generalized = .{} }, .space = .{ .excitations = .{ .spin_penalty = 2 } } } },
    });
}

// The unpaired electrons must have the parity of the active electrons and fit into the active orbitals.
test "Active Spaces That Cannot Hold the Electrons with the Requested Spin Are Rejected" {
    try expectRejections(active, .{
        .{ "CASCI ACTIVE ELECTRONS AND ACTIVE ORB", .{ .space = .{ .cas = .{ .active_electrons = 0 } } } },
        .{ "CASCI ACTIVE ELECTRONS AND ACTIVE ORBI", .{ .space = .{ .cas = .{ .active_orbitals = 0 } } } },
        .{ "CASCI MULTIPLICITY MUST BE GREATER THAN 0", .{ .space = .{ .cas = .{ .multiplicity = 0 } } } },
        .{ "CASCI ACTIVE ELECTRONS AND MULTIPLICITY A", .{ .space = .{ .cas = .{ .multiplicity = 2 } } } },
        .{ "CASCI SPIN PENALTY MUST BE FINITE AND NO", .{ .space = .{ .cas = .{ .spin_penalty = -1 } } } },

        .{ "CASCI ACTIVE ELECTRONS EXCEED TWICE THE NUMBER O", .{ .space = .{ .cas = .{ .active_electrons = 4, .active_orbitals = 1 } } } },
        .{ "CASCI MULTIPLICITY EXCEEDS MAXIMUM SPIN OF THE ACTIV", .{ .space = .{ .cas = .{ .active_orbitals = 1, .multiplicity = 3 } } } },
    });
}

// These sizes can be compared only with the solved reference, which has two electrons, two orbitals, and six determinants.
test "Active Spaces and State Counts Exceeding the Orbitals, Electrons, and Determinants of H2 Are Rejected (STO-3G)" {
    try expectFailures(active, .{
        .{ "ACTIVE ELECTRONS MUST BE LESS THAN OR EQUAL TO TOTAL EL", .{ .space = .{ .cas = .{ .active_electrons = 4 } } } },
        .{ "ACTIVE PLUS CORE ORBITALS EXCEED MOLECULAR ORBITAL COUNT", .{ .space = .{ .cas = .{ .active_orbitals = 3 } } } },
    });

    try expectFailures(valid, .{
        .{ "NUMBER OF REQUESTED CI STATES EXCEEDS DETERMINANT COUNT", .{ .nstate = 7 } },
    });
}

// The states are counted from zero, a coupling needs two different states, and an optimization follows exactly one.
test "Gradients, Hessians, Couplings, and Optimizations of States That Are Not Calculated Are Rejected" {
    try expectRejections(valid, .{
        .{ "NUMBER OF CI STATES MUST BE GREATER THAN 0", .{ .nstate = 0 } },
    });

    try expectStateRejections(valid, "CI");
}

// The Hamiltonian is defined with Hartree-Fock orbitals and needs stored integrals.
test "DFT, Integral-Direct, Fitted, and Open-Shell References That CI Cannot Use Are Rejected" {
    try expectReferenceRejections(valid, "CI", "CONFIGURATION INTERACTION");

    try expectRejections(valid, .{
        .{ "HARTREE-FOCK USES AUX_BASIS BUT CI AUX_BASIS IS NOT SPECIFIED", .{ .hartree_fock = .{ .aux_basis = "x" } } },

        .{ "NONADIABATIC COUPLING REQUIRES A RES", .{ .hartree_fock = .{ .generalized = .{} }, .nstate = 2, .nacv = .{ .numeric = .{} } } },
    });

    try expectRejections(active, .{
        .{ "GENERALIZED HARTREE-FOCK IS NOT SUPPORTED FOR CASCI", .{ .hartree_fock = .{ .generalized = .{} } } },
        .{ "CASCI HARTREE-FOCK REFERENCE MUS", .{ .hartree_fock = .{ .generalized = .{}, .multiplicity = 3 } } },
    });
}

// The rules of a Hartree-Fock calculation apply to the reference as well.
test "Invalid Options of the Hartree-Fock Reference of CI Are Rejected" {
    try expectRejections(valid, .{
        .{ "OPEN SHELL IS NOT SUPPORTED UNLESS GENERALIZE", .{ .hartree_fock = .{ .multiplicity = 3 } } },
        .{ "SCF CONVERGENCE THRESHOLD MUST BE GREATER THAN 0", .{ .hartree_fock = .{ .threshold = 0 } } },
        .{ "MOLECULAR SYSTEM CONTAINS NO ATOMS", .{ .hartree_fock = .{ .system = .{ .atoms = &.{} } } } },
    });
}

// Such calculations could not run or finish, and the Davidson subspace needs room for a correction vector.
test "Nonpositive Threads and Settings of the Davidson Solver, Finite Differences, and Optimization Are Rejected" {
    try expectRejections(valid, .{
        .{ "THREAD COUNT MUST BE GREATER THAN 0", .{ .nthreads = 0 } },

        .{ "DAVIDSON ITERATION COUNT MUST BE GREATER THAN", .{ .davidson = .{ .iterations = 0 } } },
        .{ "DAVIDSON SUBSPACE SIZE PER ROOT MUST BE AT LEAS", .{ .davidson = .{ .subspace = 1 } } },
        .{ "DAVIDSON THRESHOLD MUST BE FINITE AND POSITIVE", .{ .davidson = .{ .threshold = 0 } } },
        .{ "DAVIDSON BLOCK COUPLING MUST BE FINITE AND POSI", .{ .davidson = .{ .coupling = 0 } } },
    });

    try expectDifferenceRejections(valid);
}

// Only the density of the reference is available for the cube.
test "Frequencies, Files, and a Density Cube That a CI Input Does Not Calculate Are Rejected" {
    try expectOutputRejections(valid, "CI");
}
