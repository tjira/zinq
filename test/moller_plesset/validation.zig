//! Tests that inconsistent Møller-Plesset inputs are rejected with the message naming their cause and that valid ones are accepted.

const std = @import("std");
const zinq = @import("zinq");

const gpa = std.testing.allocator;

const changed = @import("../support.zig").changed;
const expectAccepted = @import("../support.zig").expectAccepted;
const expectDifferenceRejections = @import("../support.zig").expectDifferenceRejections;
const expectError = @import("../support.zig").expectError;
const expectFailures = @import("../support.zig").expectFailures;
const expectOutputRejections = @import("../support.zig").expectOutputRejections;
const expectReferenceRejections = @import("../support.zig").expectReferenceRejections;
const expectRejections = @import("../support.zig").expectRejections;
const h2 = @import("../molecules.zig").h2;
const nitrogen = @import("../molecules.zig").nitrogen;
const solve = @import("../support.zig").solve;

/// Valid input from which every rejected input differs in the tested options only.
const valid = zinq.moller_plesset.Options{ .hartree_fock = .{ .system = .{ .atoms = &h2 }, .basis = "builtin:sto-3g" } };

// Guards against checks that are too strict.
test "Minimal Input and Inputs with Consistent Derivatives, Output, and Integral Algorithms Pass the Validation" {
    const rifit, const jkfit = .{ "builtin:cc-pvdz-rifit", "builtin:def2-universal-jkfit" };

    const changes = .{
        .{},
        .{
            .hartree_fock = .{ .multiplicity = 3, .generalized = .{} },
            .order = 5,
            .gradient = .{ .analytic = .{} },
            .hessian = .{ .seminumeric = .{} },
            .frequency = .{},
            .optimize = .{ .bfgs = .{} },
            .write = .{ .gradient = "g.mat", .hessian = "h.mat" },
        },
        .{
            .hartree_fock = .{ .cosx = .{} },
            .aux_basis = rifit,
        },
        .{
            .hartree_fock = .{ .aux_basis = jkfit },
            .aux_basis = rifit,
        },
        .{
            .hartree_fock = .{ .aux_basis = jkfit },
            .aux_basis = jkfit,
            .order = 3,
        },
    };

    try expectAccepted(valid, changes);
}

// The zeroth and the first order together give the energy of the reference.
test "Perturbation Orders 0 and 1 Are Rejected" {
    try expectRejections(valid, .{
        .{ "MØLLER-PLESSET PERTURBATION ORDER MUST BE AT LEAST 2 (MP2)", .{ .order = 0 } },
        .{ "MØLLER-PLESSET PERTURBATION ORDER MUST BE AT LEAST 2 (MP2)", .{ .order = 1 } },
    });
}

// The perturbation theory and its reference have their own numbers of threads.
test "Zero Threads of the Perturbation Theory and of Its Reference Are Rejected" {
    try expectRejections(valid, .{
        .{ "THREAD COUNT MUST BE GREATER THAN 0", .{ .nthreads = 0 } },

        .{ "THREAD COUNT MUST BE GREATER THAN 0", .{ .hartree_fock = .{ .nthreads = 0 } } },
    });
}

// The partitioning uses the Fock operator, and the transformation to molecular orbitals needs stored integrals.
test "DFT and Integral-Direct References Are Rejected" {
    try expectReferenceRejections(valid, "MPPT", "MOLLER-PLESSET PERTURBATION THEORY");
}

// Above second order the reference must be the mean-field solution of the same Hamiltonian, so both must use the same integrals.
test "Missing or Different Auxiliary Basis Sets and COSX Above Second Order Are Rejected" {
    try expectRejections(valid, .{
        .{ "HARTREE-FOCK USES AUX_BASIS BUT MPPT AUX_BASIS IS NOT SPECIFIE", .{ .hartree_fock = .{ .aux_basis = "x" } } },
        .{ "MØLLER-PLESSET ORDER ABOVE 2 REQUIRES THE SAME AUXILIARY BASIS AS HARTR", .{ .order = 3, .aux_basis = "x" } },
        .{ "MØLLER-PLESSET ORDER ABOVE 2 REQ", .{ .order = 3, .aux_basis = "x", .hartree_fock = .{ .aux_basis = "y" } } },
        .{ "MØLLER-PLESSET ORDER ABOVE 2 IS NOT SUPPORTED WITH COSX", .{ .order = 3, .hartree_fock = .{ .cosx = .{} } } },
    });
}

// The rules of a Hartree-Fock calculation apply to the reference as well.
test "Invalid Options of the Hartree-Fock Reference Are Rejected" {
    try expectRejections(valid, .{
        .{ "OPEN SHELL IS NOT SUPPORTED UNLESS GENERALIZE", .{ .hartree_fock = .{ .multiplicity = 3 } } },
        .{ "SCF CONVERGENCE THRESHOLD MUST BE GREATER THAN 0", .{ .hartree_fock = .{ .threshold = 0 } } },
        .{ "MOLECULAR SYSTEM CONTAINS NO ATOMS", .{ .hartree_fock = .{ .system = .{ .atoms = &.{} } } } },

        .{ "BASIS SET G94 PATH IS EMPTY", .{ .hartree_fock = .{ .basis = "" } } },

        .{ "CPHF RESPONSE THRESHOLD MUST BE", .{ .hartree_fock = .{ .response = .{ .threshold = 0 } }, .gradient = .{ .analytic = .{} } } },
    });
}

// The perturbation theory has its own derivatives and optimization, to which the rules must be applied separately.
test "Nonpositive Finite-Difference and Optimization Settings of the Møller-Plesset Input Are Rejected" {
    try expectDifferenceRejections(valid);
}

// Only the density of the reference is available for the cube.
test "Frequencies, Files, and a Density Cube That Are Not Calculated Are Rejected" {
    try expectOutputRejections(valid, "MPPT");
}

// The orbital energies are changed by hand because a converged reference is hardly ever exactly degenerate.
test "Degenerate Occupied and Empty Orbitals with Vanishing Energy Denominators Are Rejected (STO-3G)" {
    for ([_]u32{ 2, 3 }, [_][]const u8{ "MP2 ENERGY DENOMINATOR ", "RSPT ENERGY DENOMINATOR " }) |order, message| {
        const opt = changed(valid, .{ .order = order });

        const hf = try solve(opt.hartree_fock);

        hf.e_mo.data[1] = hf.e_mo.data[0];

        const args = .{ f64, std.testing.io, opt, hf, false, gpa };

        try expectError(error.InvalidInput, message, zinq.moller_plesset.solve, args);
    }
}

// The determinants must be counted before they are generated. Their number is the square of the binomial coefficient of 28 over 7.
test "Determinant Space of N2 at Order 14 Is Rejected with Its Exact Size (cc-pVDZ)" {
    const valid_nitrogen = comptime changed(valid, .{ .hartree_fock = .{ .system = .{ .atoms = &nitrogen }, .basis = "builtin:cc-pvdz" } });

    try expectFailures(valid_nitrogen, .{
        .{ "RSPT SPACE OF 1401950721600 DETERMINANTS EXCEEDS THE 4294967295 DETERMINANT INDEX LIMIT", .{ .order = 14 } },
    });
}
