//! Tests that inconsistent Møller-Plesset inputs are rejected with the message naming their cause and that valid ones are accepted.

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
const valid = zinq.moller_plesset.Options{ .hartree_fock = .{ .system = .{ .atoms = &h2 }, .basis = "builtin:sto-3g" } };

// Validates an input with the required options only, one that combines an open shell, derivatives, an optimization, frequencies, and output files, and the combinations of auxiliary basis sets and COSX that are allowed. Everything that is written or analysed is also calculated and every algorithm supports the requested order, so all inputs must be accepted. This guards against checks that are too strict, which the tests of rejected inputs cannot notice.
test "Minimal Input and Inputs with Consistent Derivatives, Output, and Integral Algorithms Pass the Validation" {
    try zinq.validation.checkInvalidInput(valid);

    var opt = valid;

    opt.order, opt.hartree_fock.multiplicity, opt.hartree_fock.generalized = .{ 5, 3, .{} };

    opt.gradient, opt.hessian, opt.frequency = .{ .{ .analytic = .{} }, .{ .seminumeric = .{} }, .{} };

    opt.optimize, opt.write = .{ .{ .bfgs = .{} }, .{ .gradient = "g.mat", .hessian = "h.mat" } };

    try zinq.validation.checkInvalidInput(opt);

    opt = valid;

    opt.aux_basis, opt.hartree_fock.cosx = .{ "builtin:cc-pvdz-rifit", .{} };

    try zinq.validation.checkInvalidInput(opt);

    opt.hartree_fock.cosx, opt.hartree_fock.aux_basis = .{ null, "builtin:def2-universal-jkfit" };

    try zinq.validation.checkInvalidInput(opt);

    opt.order, opt.aux_basis = .{ 3, opt.hartree_fock.aux_basis };

    try zinq.validation.checkInvalidInput(opt);
}

// Rejects orders below two. The zeroth order is the sum of the orbital energies and the first order completes it to the energy of the reference, so the correlation begins at second order and a lower order contains none of it.
test "Perturbation Orders 0 and 1 Are Rejected" {
    for ([_]u32{ 0, 1 }) |order| try expectFieldRejected("order", order, "MØLLER-PLESSET PERTURBATION ORDER MUST BE AT LEAST 2 (MP2)");
}

// Rejects zero threads for the perturbation theory and for its reference. Each of them has its own number of threads, and at least one is needed to do the work.
test "Zero Threads of the Perturbation Theory and of Its Reference Are Rejected" {
    try expectFieldRejected("nthreads", 0, "THREAD COUNT MUST BE GREATER THAN 0");

    try expectReferenceRejected("nthreads", 0, "THREAD COUNT MUST BE GREATER THAN 0");
}

// Rejects references on which the perturbation theory cannot be built. The partitioning of the Hamiltonian uses the Fock operator, whose place a Kohn-Sham operator cannot take, and the transformation to molecular orbitals needs the stored integrals that the integral-direct algorithm never keeps.
test "DFT and Integral-Direct References Are Rejected" {
    const dft, const direct = .{
        "MPPT REQUIRES A HARTREE-FOCK REFERENCE, A DFT REFERENCE IS NOT SUPPORTED",

        "INTEGRAL DIRECT CALCULATION IS NOT SUPPORTED FOR MOLLER-PLESSET PERTURBATION THEORY",
    };

    try expectReferenceRejected("dft", .{ .exchange_correlation = "hyb_gga_xc_b3lyp" }, dft);

    try expectReferenceRejected("integral_direct", .{}, direct);
}

// Rejects combinations of integral approximations that the requested order cannot use. A fitted reference stores no four-center integrals, so the correlation energy needs an auxiliary basis as well. Above second order the Hamiltonian must be the one of which the reference is the mean-field solution, so both must use the same integrals, which excludes different auxiliary basis sets and numerically integrated exchange.
test "Missing or Different Auxiliary Basis Sets and COSX Above Second Order Are Rejected" {
    const missing, const different = .{
        "HARTREE-FOCK USES AUX_BASIS BUT MPPT AUX_BASIS IS NOT SPECIFIED",

        "MØLLER-PLESSET ORDER ABOVE 2 REQUIRES THE SAME AUXILIARY BASIS AS HARTREE-FOCK",
    };

    try expectReferenceRejected("aux_basis", "builtin:def2-universal-jkfit", missing);

    var opt = valid;

    opt.order, opt.aux_basis = .{ 3, "builtin:cc-pvdz-rifit" };

    try expectRejected(opt, different);

    opt.hartree_fock.aux_basis = "builtin:def2-universal-jkfit";

    try expectRejected(opt, different);

    opt.aux_basis, opt.hartree_fock.aux_basis, opt.hartree_fock.cosx = .{ null, null, .{} };

    try expectRejected(opt, "MØLLER-PLESSET ORDER ABOVE 2 IS NOT SUPPORTED WITH COSX");
}

// Rejects invalid options of the reference inside a Møller-Plesset input. The reference is an ordinary Hartree-Fock calculation, so all its rules apply, and one option from each group shows that they are checked also here.
test "Invalid Options of the Hartree-Fock Reference Are Rejected" {
    try expectReferenceRejected("multiplicity", 3, "OPEN SHELL IS NOT SUPPORTED UNLESS GENERALIZED HARTREE-FOCK IS ENABLED");

    try expectReferenceRejected("threshold", 0, "SCF CONVERGENCE THRESHOLD MUST BE GREATER THAN 0");

    try expectReferenceRejected("system", .{ .atoms = &.{} }, "MOLECULAR SYSTEM CONTAINS NO ATOMS");

    try expectReferenceRejected("basis", "", "BASIS SET G94 PATH IS EMPTY");

    var opt = valid;

    opt.gradient, opt.hartree_fock.response = .{ .{ .analytic = .{} }, .{ .threshold = 0 } };

    try expectRejected(opt, "CPHF RESPONSE THRESHOLD MUST BE GREATER THAN 0");
}

// Rejects finite differences and optimizations that could not run or finish. The Møller-Plesset options have their own derivatives and optimization besides those of the reference, so the rules must be applied to them separately.
test "Nonpositive Finite-Difference and Optimization Settings of the Møller-Plesset Input Are Rejected" {
    const step, const threshold = .{
        "FINITE DIFFERENCE STEP MUST BE GREATER THAN 0",

        "FINITE DIFFERENCE CONVERGENCE THRESHOLD MUST BE GREATER THAN 0",
    };

    try expectFieldRejected("gradient", .{ .numeric = .{ .step = 0 } }, step);

    try expectFieldRejected("gradient", .{ .numeric = .{ .threshold = 0 } }, threshold);

    try expectFieldRejected("hessian", .{ .numeric = .{ .step = 0 } }, step);

    try expectFieldRejected("hessian", .{ .seminumeric = .{ .threshold = 0 } }, threshold);

    try expectFieldRejected("optimize", .{ .bfgs = .{ .iterations = 0 } }, "OPTIMIZATION ITERATIONS MUST BE GREATER THAN 0");

    try expectFieldRejected("optimize", .{ .bfgs = .{ .gradient = .{ .numeric = .{ .step = 0 } } } }, step);
}

// Rejects the output or analysis of quantities that the calculation does not produce. The density cube is refused because only the density of the reference is available, and writing it under the name of the correlated method would be misleading.
test "Frequencies, Files, and a Density Cube That Are Not Calculated Are Rejected" {
    try expectFieldRejected("frequency", .{}, "FREQUENCY CALCULATION REQUESTED BUT HESSIAN IS NOT CALCULATED");

    try expectFieldRejected("write", .{ .gradient = "g.mat" }, "GRADIENT WRITE REQUESTED BUT GRADIENT IS NOT CALCULATED");

    try expectFieldRejected("write", .{ .hessian = "h.mat" }, "HESSIAN WRITE REQUESTED BUT HESSIAN IS NOT CALCULATED");

    const density = "MPPT DENSITY CUBE IS NOT SUPPORTED BECAUSE ONLY THE HARTREE-FOCK REFERENCE DENSITY IS AVAILABLE";

    try expectFieldRejected("write", .{ .cube = .{ .density = "d.cube" } }, density);
}

// Sets the energy of the empty orbital of converged H2 to that of the occupied one before the second and third order are calculated. The energy denominators then vanish and perturbation theory of a single reference is not defined, so it must stop with an explanation instead of dividing by zero. The energies are changed by hand because a converged reference is hardly ever exactly degenerate.
test "Degenerate Occupied and Empty Orbitals with Vanishing Energy Denominators Are Rejected (STO-3G)" {
    for ([_]u32{ 2, 3 }, [_][]const u8{ "MP2 ENERGY DENOMINATOR ", "RSPT ENERGY DENOMINATOR " }) |order, message| {
        var buffer: [512]u8 = undefined;

        var writer = std.Io.Writer.fixed(&buffer);

        zinq.read_write.log_capture = &writer;
        defer zinq.read_write.log_capture = null;

        var opt = valid;

        opt.order = order;

        const hf = try zinq.electronic_structure.run(f64, std.testing.io, opt.hartree_fock, false, gpa);

        hf.e_mo.data[1] = hf.e_mo.data[0];

        try std.testing.expectError(error.InvalidInput, zinq.moller_plesset.solve(f64, std.testing.io, opt, hf, false, gpa));

        try std.testing.expectStringStartsWith(writer.buffered(), message);
    }
}

// Requests an order of N2 that needs all excitations of its 14 electrons. The determinants place 7 electrons of each spin into 28 orbitals, so their number is the square of the binomial coefficient of 28 over 7, which is far beyond the limit. The space must be counted before it is generated, so that the calculation ends at once with the exact number instead of exhausting the memory.
test "Determinant Space of N2 at Order 14 Is Rejected with Its Exact Size (cc-pVDZ)" {
    const nitrogen = [_]zinq.molecular_system.Atom{
        // zig fmt: off
        .{ .element = "N", .coordinates = .{ 0.00, 0.00, 0.00 } },
        .{ .element = "N", .coordinates = .{ 0.00, 0.00, 1.10 } },
        // zig fmt: on
    };

    var opt = valid;

    opt.hartree_fock.system, opt.hartree_fock.basis, opt.order = .{ .{ .atoms = &nitrogen }, "builtin:cc-pvdz", 14 };

    try expectFailure(opt, "RSPT SPACE OF 1401950721600 DETERMINANTS EXCEEDS THE 4294967295 DETERMINANT INDEX LIMIT");
}

/// Expects the calculation to fail as an invalid input with a message starting with the given text.
fn expectFailure(opt: zinq.moller_plesset.Options, message: []const u8) !void {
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

        try std.testing.expectEqual(error.InvalidInput, err);
    }
}

/// Expects the valid input to be rejected with the message after one of its options is replaced.
fn expectFieldRejected(comptime field: []const u8, value: @FieldType(zinq.moller_plesset.Options, field), message: []const u8) !void {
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
fn expectRejected(opt: zinq.moller_plesset.Options, message: []const u8) !void {
    var buffer: [512]u8 = undefined;

    var writer = std.Io.Writer.fixed(&buffer);

    zinq.read_write.log_capture = &writer;
    defer zinq.read_write.log_capture = null;

    try std.testing.expectError(error.InvalidInput, zinq.validation.checkInvalidInput(opt));

    try std.testing.expectEqualStrings(message, writer.buffered());
}
