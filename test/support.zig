//! Helpers shared by the tests: running calculations, comparing their energies, derivatives, and minima, and expecting failures.

const std = @import("std");
const zinq = @import("zinq");

const Matrix = zinq.tensor.Matrix(f64);

const gpa = std.testing.allocator;

const formaldehyde = @import("molecules.zig").formaldehyde;
const hydrogen = @import("molecules.zig").hydrogen;
const rotate = @import("molecules.zig").rotate;
const rotated = @import("molecules.zig").rotated;

/// Both kinds of the reference, restricted and generalized Hartree-Fock.
pub const references = [_]@FieldType(zinq.hartree_fock.Options, "generalized"){ null, .{} };

/// Auxiliary basis that fits the Coulomb and exchange integrals of every orbital basis.
const AUX_BASIS = "builtin:def2-universal-jkfit";

/// Energy in Eh, largest gradient component in Eh/Bohr, and distances in Bohr of up to two atoms from the first one.
pub const Minimum = struct { energy: f64, gradient: f64, bonds: [2]f64 };

/// Temporary directory together with the memory of the paths and contents of its files.
pub const Files = struct {
    arena: std.heap.ArenaAllocator,

    tmp: std.testing.TmpDir,

    /// Creates an empty directory.
    pub fn init() Files {
        return .{ .arena = .init(gpa), .tmp = std.testing.tmpDir(.{}) };
    }

    /// Deletes the directory and frees everything returned by the other functions.
    pub fn deinit(self: *Files) void {
        self.arena.deinit();

        self.tmp.cleanup();
    }

    /// Creates a file with the text and returns its path.
    pub fn create(self: *Files, name: []const u8, text: []const u8) ![]const u8 {
        try self.tmp.dir.writeFile(std.testing.io, .{ .sub_path = name, .data = text });

        return try self.path(name);
    }

    /// Expects a file to hold a tensor with the same shape and with equal elements within the tolerance.
    pub fn expectTensor(self: *Files, expected: anytype, file: []const u8, tolerance: f64) !void {
        const actual = try zinq.read_write.readTensor(f64, expected.shape.len, std.testing.io, file, self.arena.allocator());

        try std.testing.expectEqual(expected.shape, actual.shape);

        try expectClose(expected.data, actual.data, tolerance);
    }

    /// Returns the path of a file, which does not have to exist.
    pub fn path(self: *Files, name: []const u8) ![]const u8 {
        return try std.fmt.allocPrint(self.arena.allocator(), ".zig-cache/tmp/{s}/{s}", .{ self.tmp.sub_path, name });
    }

    /// Reads a matrix from a file.
    pub fn read(self: *Files, file: []const u8) !Matrix {
        return try zinq.read_write.readMatrix(f64, std.testing.io, file, self.arena.allocator());
    }
};

/// Runs the calculation of the input, whose type selects the target.
pub fn solve(opt: anytype) !Result(@TypeOf(opt)) {
    const target = Target(@TypeOf(opt));

    if (target == zinq.prime_numbers) return try target.run(std.testing.io, opt, false, gpa);

    const runner = if (@hasDecl(target, "run")) target else zinq.electronic_structure;

    return try runner.run(f64, std.testing.io, opt, false, gpa);
}

/// Runs a tensor operation in the given precision.
pub fn solveTensor(comptime T: type, operation: zinq.tensor.Operation) !zinq.tensor.Result(T) {
    return try zinq.tensor.run(T, std.testing.io, .{ .operation = operation }, false, gpa);
}

/// Returns the ground state energy in Eh of an electronic structure method.
pub fn energyOf(opt: anytype) !f64 {
    var res = try solve(opt);
    defer res.deinit(gpa);

    return res.energy[0];
}

/// Returns the total Møller-Plesset energy of the order in Eh on the Hartree-Fock reference, with the same auxiliary basis for both.
pub fn energyOfOrder(hf: zinq.hartree_fock.Options, order: u32) !f64 {
    return try energyOf(zinq.moller_plesset.Options{ .hartree_fock = hf, .aux_basis = hf.aux_basis, .order = order });
}

/// Optimizes the geometry if requested and returns the properties of the final one for the first state with a gradient.
pub fn optimize(opt: anytype) !Minimum {
    var res = try solve(opt);
    defer res.deinit(gpa);

    const states: ?[]const u32 = if (comptime isMultistate(@TypeOf(opt))) opt.gradient.?.analytic.states else null;

    const x = coordinatesOf(res);

    var bonds = [2]f64{ 0, 0 };

    for (bonds[0..@min(2, x.len / 3 - 1)], 1..) |*bond, A| {
        bond.* = zinq.rigid_body.distance(f64, x[0..3].*, x[3 * A ..][0..3].*);
    }

    return .{ .energy = res.energy[if (states) |selected| selected[0] else 0], .gradient = res.grad[0].maxAbs(), .bonds = bonds };
}

/// Returns the input with density fitting of all integrals, also in the reference of a correlated method.
pub fn withFitting(opt: anytype) @TypeOf(opt) {
    var fitted = opt;

    fitted.aux_basis, referenceOf(&fitted).aux_basis = .{ AUX_BASIS, AUX_BASIS };

    return fitted;
}

/// Returns the input after a change that is written like a part of it, in which options that are not mentioned keep their values.
pub fn changed(opt: anytype, change: anytype) @TypeOf(opt) {
    @setEvalBranchQuota(100000);

    var result = opt;

    merge(&result, change);

    return result;
}

/// Rotates two orbitals, the columns of the coefficients, into each other by the angle.
pub fn rotateOrbitals(C: *Matrix, pair: [2]usize, angle: f64) void {
    for (0..C.nrow()) |mu| {
        const a, const b = .{ C.at(mu, pair[0]), C.at(mu, pair[1]) };

        C.ptr(mu, pair[0]).*, C.ptr(mu, pair[1]).* = .{ @cos(angle) * a - @sin(angle) * b, @sin(angle) * a + @cos(angle) * b };
    }
}

/// Rotates the spins of all orbitals of a generalized reference, whose alpha functions are followed by the beta ones.
pub fn rotateSpins(C: *Matrix) void {
    const n = C.nrow() / 2;

    for (0..n) |mu| for (0..C.ncol()) |p| {
        const a, const b = .{ C.at(mu, p), C.at(n + mu, p) };

        C.ptr(mu, p).*, C.ptr(n + mu, p).* = .{ @cos(0.4) * a - @sin(0.4) * b, @sin(0.4) * a + @cos(0.4) * b };
    };
}

/// Returns the input with the gradients from central differences of tightly converged energies instead of the analytic ones.
pub fn withNumericGradient(opt: anytype) @TypeOf(opt) {
    if (comptime !isMultistate(@TypeOf(opt))) return changed(opt, .{ .gradient = .{ .numeric = .{ .threshold = 1e-12 } } });

    // the round-off of the fitted energies divided by the step outweighs its other error, so they need a larger step
    const step: f64 = if (opt.aux_basis == null) 5e-5 else 1e-4;

    return changed(opt, .{ .gradient = .{ .numeric = .{ .states = opt.gradient.?.analytic.states, .step = step, .threshold = 1e-12 } } });
}

/// Returns the input with an optimization by steepest descent to the same convergence limits instead of the BFGS algorithm.
pub fn withSteepestDescent(opt: anytype) @TypeOf(opt) {
    const convergence = opt.optimize.?.bfgs.convergence;

    return changed(opt, .{ .optimize = .{ .steepest_descent = .{ .convergence = convergence, .iterations = 1000, .step = 0.5 } } });
}

/// Expects two arrays to have the same length and equal elements within the tolerance.
pub fn expectClose(expected: []const f64, actual: []const f64, tolerance: f64) !void {
    try std.testing.expectEqual(expected.len, actual.len);

    for (expected, actual) |e, a| try std.testing.expectApproxEqAbs(e, a, tolerance);
}

/// Expects two nonempty lists of matrices, such as the gradients or Hessians of several states, to be equal element-wise.
pub fn expectSameMatrices(expected: []const Matrix, actual: []const Matrix, tolerance: f64) !void {
    try std.testing.expect(expected.len > 0);

    try std.testing.expectEqual(expected.len, actual.len);

    for (expected, actual) |A, B| try expectClose(A.data, B.data, tolerance);
}

/// Expects two inputs to give the same ground state energy within the tolerance in Eh.
pub fn expectSameEnergy(expected: anytype, actual: @TypeOf(expected), tolerance: f64) !void {
    try std.testing.expectApproxEqAbs(try energyOf(expected), try energyOf(actual), tolerance);
}

/// Expects two inputs to give the same gradients of all requested states.
pub fn expectSameGradients(expected: anytype, actual: @TypeOf(expected), tolerance: f64) !void {
    var res_expected = try solve(expected);
    defer res_expected.deinit(gpa);

    var res_actual = try solve(actual);
    defer res_actual.deinit(gpa);

    try expectSameMatrices(res_expected.grad, res_actual.grad, tolerance);
}

/// Expects the gradients of two states in the requested order, also when only the second one is requested.
pub fn expectOrderedGradients(opt: anytype, tolerance: f64) !void {
    var res = try solve(opt);
    defer res.deinit(gpa);

    for ([_][]const u32{ &.{ 1, 0 }, &.{1} }) |states| {
        var selected = try solve(changed(opt, .{ .gradient = .{ .analytic = .{ .states = states } } }));
        defer selected.deinit(gpa);

        try std.testing.expectEqual(states.len, selected.grad.len);

        for (states, selected.grad) |state, grad| try expectClose(res.grad[state].data, grad.data, tolerance);
    }
}

/// Expects the net force and torque of the gradients of all requested states to vanish.
pub fn expectNoNetForce(opt: anytype, tolerance: f64) !void {
    var res = try solve(opt);
    defer res.deinit(gpa);

    try std.testing.expect(res.grad.len > 0);

    for (res.grad) |grad| try expectNoRigidMotion(coordinatesOf(res), grad.data, tolerance);
}

/// Expects the gradient of a wavefunction that consists of the reference only to be the Hartree-Fock gradient.
pub fn expectReferenceGradient(opt: anytype, tolerance: f64) !void {
    var res = try solve(changed(opt, .{ .hartree_fock = .{ .gradient = .{ .analytic = .{} } } }));
    defer res.deinit(gpa);

    try std.testing.expect(res.grad[0].maxAbs() > 0.01);

    try expectClose(res.hartree_fock.grad[0].data, res.grad[0].data, tolerance);
}

/// Expects the analytic gradients of all requested states to match finite differences of their energies.
pub fn expectNumericGradients(opt: anytype, tolerance: f64) !void {
    try expectSameGradients(withNumericGradient(opt), opt, tolerance);
}

/// Expects the analytic gradients on the restricted and the generalized reference to match finite differences of the restricted energy.
pub fn expectNumericGradientsOfBoth(opt: anytype, tolerance: f64) !void {
    var numeric = try solve(withNumericGradient(opt));
    defer numeric.deinit(gpa);

    for (references) |generalized| {
        var variant = opt;

        referenceOf(&variant).generalized = generalized;

        var analytic = try solve(variant);
        defer analytic.deinit(gpa);

        try expectSameMatrices(numeric.grad, analytic.grad, tolerance);
    }
}

/// Expects the gradients of all requested states to turn together with the molecule, because the energies do not depend on its orientation.
pub fn expectRotatedGradients(opt: anytype, atoms: anytype, tolerance: f64) !void {
    const turned = rotated(atoms);

    var res = try solve(withAtoms(opt, &atoms));
    defer res.deinit(gpa);

    var res_rotated = try solve(withAtoms(opt, &turned));
    defer res_rotated.deinit(gpa);

    try std.testing.expect(res.grad.len > 0);

    try std.testing.expectEqual(res.grad.len, res_rotated.grad.len);

    for (res.grad, res_rotated.grad) |g, g_rotated| for (0..atoms.len) |A| {
        const expected = rotate(g.rowSlice(A)[0..3].*);

        try expectClose(&expected, g_rotated.rowSlice(A), tolerance);
    };
}

/// Expects the first coupling vector to turn together with the molecule up to a common sign, because the signs of the states are arbitrary.
pub fn expectRotatedCoupling(opt: anytype, atoms: anytype, tolerance: f64) !void {
    const turned = rotated(atoms);

    var res = try solve(withAtoms(opt, &atoms));
    defer res.deinit(gpa);

    var res_rotated = try solve(withAtoms(opt, &turned));
    defer res_rotated.deinit(gpa);

    var expected: [3 * atoms.len]f64 = undefined;

    for (0..atoms.len) |A| expected[3 * A ..][0..3].* = rotate(res.nacv[0].rowSlice(A)[0..3].*);

    var product: f64 = 0;

    for (expected, res_rotated.nacv[0].data) |e, a| product += e * a;

    for (&expected) |*e| e.* *= std.math.sign(product);

    try expectClose(&expected, res_rotated.nacv[0].data, tolerance);
}

/// Expects the coupling of the two lowest states to be nonzero and to change only its sign when the states are exchanged.
pub fn expectAntisymmetricCoupling(opt: anytype, tolerance: f64) !void {
    var res = try solve(changed(opt, .{ .nacv = .{ .numeric = .{ .pairs = &.{ .{ 0, 1 }, .{ 1, 0 } } } } }));
    defer res.deinit(gpa);

    try std.testing.expectEqual(2, res.nacv.len);

    try std.testing.expect(res.nacv[0].maxAbs() > 0.1);

    for (res.nacv[0].data, res.nacv[1].data) |forward, backward| try std.testing.expectApproxEqAbs(-forward, backward, tolerance);
}

/// Expects the coupling of two singlets of H2 to be the derivative of the angle that mixes their two closed-shell determinants.
pub fn expectMixingCoupling(opt: anytype, tolerance: f64) !void {
    const step, const atoms = .{ 1e-3, hydrogen(2) };

    var res = try solve(changed(withAtoms(opt, &atoms), .{ .nacv = .{ .numeric = .{ .pairs = &.{.{ 0, 2 }} } } }));
    defer res.deinit(gpa);

    const derivative = (try mixingAngle(opt, 2 + step) - try mixingAngle(opt, 2 - step)) / (2 * step);

    const d = res.nacv[0];

    try std.testing.expect(@abs(derivative) > 0.05);

    try std.testing.expectApproxEqAbs(@abs(derivative), @abs(d.at(0, 2)), tolerance);

    try std.testing.expectApproxEqAbs(-d.at(0, 2), d.at(1, 2), tolerance);

    for (0..2) |A| for (0..2) |axis| try std.testing.expectApproxEqAbs(0, d.at(A, axis), tolerance);
}

/// Expects correlation to lower the wavenumber of H2 in cm^-1 and half of its quantum in Eh to be the zero-point energy.
pub fn expectLoweredWavenumber(opt: anytype, tolerance: f64) !void {
    const atoms, const options = .{ hydrogen(1.4), opt.hessian.?.seminumeric };

    var input = changed(withAtoms(opt, &atoms), .{ .frequency = .{}, .hartree_fock = .{ .frequency = .{} } });

    input.hartree_fock.hessian = .{ .seminumeric = .{ .step = options.step, .threshold = options.threshold } };

    var correlated = try solve(input);
    defer correlated.deinit(gpa);

    var uncorrelated = try solve(input.hartree_fock);
    defer uncorrelated.deinit(gpa);

    const wavenumber = zinq.constants.AU2CM * correlated.freqs[0].at(5);

    try std.testing.expect(wavenumber > 4000 and wavenumber < zinq.constants.AU2CM * uncorrelated.freqs[0].at(5) - 50);

    try std.testing.expectApproxEqAbs(0.5 * wavenumber * zinq.constants.CM2AU, correlated.thermo[0].E_zpve, tolerance);
}

/// Expects two inputs to give the same Hessians of all requested states.
pub fn expectSameHessians(expected: anytype, actual: @TypeOf(expected), tolerance: f64) !void {
    var res_expected = try solve(expected);
    defer res_expected.deinit(gpa);

    var res_actual = try solve(actual);
    defer res_actual.deinit(gpa);

    try expectSameMatrices(res_expected.hess, res_actual.hess, tolerance);
}

/// Expects the rows of the Hessians of all states to sum to zero over the atoms, because a translation does not change the gradient.
pub fn expectTranslationInvariance(opt: anytype, nstate: usize, tolerance: f64) !void {
    var res = try solve(opt);
    defer res.deinit(gpa);

    const n = coordinatesOf(res).len;

    try std.testing.expectEqual(nstate, res.hess.len);

    for (res.hess) |H| {
        try std.testing.expectEqual([2]usize{ n, n }, H.shape);

        for (0..n) |r| for (0..3) |axis| {
            var sum: f64 = 0;

            for (0..n / 3) |B| sum += H.at(r, 3 * B + axis);

            try std.testing.expectApproxEqAbs(0, sum, tolerance);
        };
    }
}

/// Expects the Hessian of H2 along its bond to equal the curvature of the energy curve from a five-point formula of fourth order.
pub fn expectBondCurvature(opt: anytype, tolerance: f64) !void {
    const length, const step = .{ 1.4, 1e-2 };

    var energies: [5]f64 = undefined;

    for (&energies, 0..) |*energy, i| {
        const atoms = hydrogen(length + step * (@as(f64, @floatFromInt(i)) - 2));

        energy.* = try energyOf(changed(withAtoms(opt, &atoms), .{ .hessian = null }));
    }

    const equilibrium = hydrogen(length);

    var res = try solve(withAtoms(opt, &equilibrium));
    defer res.deinit(gpa);

    const curvature = (16 * (energies[1] + energies[3]) - energies[0] - energies[4] - 30 * energies[2]) / (12 * step * step);

    try std.testing.expectApproxEqAbs(curvature, res.hess[0].at(5, 5), tolerance);

    try std.testing.expectApproxEqAbs(-curvature, res.hess[0].at(2, 5), tolerance);
}

/// Expects vectors on the atoms, such as momenta or forces, and their cross products with the positions to sum to zero.
pub fn expectNoRigidMotion(r: []const f64, p: []const f64, tolerance: f64) !void {
    for (0..3) |i| {
        const j, const k = .{ (i + 1) % 3, (i + 2) % 3 };

        var linear: f64, var angular: f64 = .{ 0, 0 };

        for (0..r.len / 3) |A| {
            linear += p[3 * A + i];

            angular += r[3 * A + j] * p[3 * A + k] - r[3 * A + k] * p[3 * A + j];
        }

        try std.testing.expectApproxEqAbs(0, linear, tolerance);

        try std.testing.expectApproxEqAbs(0, angular, tolerance);
    }
}

/// Expects the optimized water to have a vanishing gradient and two equal bonds and returns its properties.
pub fn expectSymmetricMinimum(opt: anytype, tolerance: f64) !Minimum {
    const minimum = try optimize(opt);

    try std.testing.expectApproxEqAbs(0, minimum.gradient, tolerance);

    try std.testing.expectApproxEqAbs(minimum.bonds[0], minimum.bonds[1], tolerance);

    return minimum;
}

/// Expects both bonds of a minimum with electron correlation to be longer than those optimized with the Hartree-Fock reference.
pub fn expectLongerBonds(hf: zinq.hartree_fock.Options, minimum: Minimum) !void {
    const uncorrelated = try optimize(changed(hf, .{ .gradient = .{ .analytic = .{} }, .optimize = .{ .bfgs = .{} } }));

    for (minimum.bonds, uncorrelated.bonds) |longer, shorter| try std.testing.expect(longer > shorter + 0.01);
}

/// Expects the C-O bond of formaldehyde to be longer at the minimum of the first excited state than at that of the ground state.
pub fn expectLongerExcitedBond(opt: anytype, tolerance: f64) !void {
    var minima: [2]Minimum = undefined;

    for (&minima, [_][]const u32{ &.{0}, &.{1} }) |*minimum, states| {
        var input = changed(withAtoms(opt, &formaldehyde), .{ .nstate = 2 });

        input.gradient = .{ .analytic = .{ .states = states } };

        input.optimize.?.bfgs.gradient = .{ .analytic = .{ .states = states } };

        minimum.* = try optimize(input);

        try std.testing.expectApproxEqAbs(0, minimum.gradient, tolerance);
    }

    try std.testing.expect(minima[1].bonds[0] > minima[0].bonds[0] + 0.1);
}

/// Expects the optimizations of all variants to end in the minimum of the reference within the tolerances in Eh and in Bohr.
pub fn expectSameMinimum(reference: anytype, variants: []const @TypeOf(reference), energy_tolerance: f64, bond_tolerance: f64) !void {
    const expected = try optimize(reference);

    for (variants) |variant| {
        const actual = try optimize(variant);

        try std.testing.expectApproxEqAbs(expected.energy, actual.energy, energy_tolerance);

        try expectClose(&expected.bonds, &actual.bonds, bond_tolerance);
    }
}

/// Expects the gradient to vanish at the minimum with density fitting, whose bonds must be close to the exact ones.
pub fn expectFittedMinimum(opt: anytype, tolerance: f64, fitting_tolerance: f64) !void {
    const exact, const fitted = .{ try optimize(opt), try optimize(withFitting(opt)) };

    try std.testing.expectApproxEqAbs(0, fitted.gradient, tolerance);

    try expectClose(&exact.bonds, &fitted.bonds, fitting_tolerance);
}

/// Expects a call to fail with the error, or any if null, and with a message that starts with the given text.
pub fn expectError(expected: ?anyerror, message: []const u8, comptime function: anytype, args: anytype) !void {
    var buffer: [512]u8 = undefined;

    var writer = std.Io.Writer.fixed(&buffer);

    zinq.read_write.log_capture = &writer;
    defer zinq.read_write.log_capture = null;

    if (@call(.auto, function, args)) |result| {
        var res = result;

        if (@TypeOf(res) != void) res.deinit(gpa);

        std.debug.print("INPUT WAS ACCEPTED INSTEAD OF REJECTED WITH '{s}'\n", .{message});

        return error.TestUnexpectedResult;
    } else |err| {
        const text = writer.buffered();

        if (!std.mem.startsWith(u8, text, message)) try std.testing.expectEqualStrings(message, text);

        if (expected) |e| try std.testing.expectEqual(e, err);
    }
}

/// Expects the calculation to fail as an invalid input with the message.
pub fn expectFailure(opt: anytype, message: []const u8) !void {
    try expectError(error.InvalidInput, message, solve, .{opt});
}

/// Expects the validation to reject the input with the message before anything is calculated.
pub fn expectRejected(opt: anytype, message: []const u8) !void {
    try expectError(error.InvalidInput, message, zinq.validation.checkInvalidInput, .{opt});
}

/// Expects the valid input to pass the validation with each of the changes, which are written like a part of the input.
pub fn expectAccepted(comptime valid: anytype, comptime changes: anytype) !void {
    inline for (changes) |change| try zinq.validation.checkInvalidInput(comptime changed(valid, change));
}

/// Expects the validation to reject the valid input after each change, where a row has the message and one or more changes.
pub fn expectRejections(comptime valid: anytype, comptime rows: anytype) !void {
    inline for (rows) |row| inline for (1..row.len) |i| try expectRejected(comptime changed(valid, row[i]), row[0]);
}

/// Expects the calculation of the valid input to fail after each change, where a row has the message and one or more changes.
pub fn expectFailures(comptime valid: anytype, comptime rows: anytype) !void {
    inline for (rows) |row| inline for (1..row.len) |i| try expectFailure(comptime changed(valid, row[i]), row[0]);
}

/// Expects changed inputs that pass the validation to fail when they are calculated, where a row has the message and the changes.
pub fn expectRunFailures(comptime valid: anytype, comptime rows: anytype) !void {
    inline for (rows) |row| inline for (1..row.len) |i| {
        const opt = comptime changed(valid, row[i]);

        try zinq.validation.checkInvalidInput(opt);

        try expectFailure(opt, row[0]);
    };
}

/// Expects a function to reject files, where a row has the message with '{s}' for the path, the text, and the other arguments.
pub fn expectFileRejections(comptime function: anytype, comptime rows: anytype) !void {
    var files = Files.init();
    defer files.deinit();

    inline for (rows) |row| {
        const path = try files.create("A.mat", row[1]);

        const message = try std.mem.replaceOwned(u8, files.arena.allocator(), row[0], "{s}", path);

        try expectError(null, message, function, .{ path, row[2] });
    }
}

/// Expects nonpositive steps and thresholds of finite differences and zero iterations of an optimization to be rejected.
pub fn expectDifferenceRejections(comptime valid: anytype) !void {
    try expectRejections(valid, .{
        .{ "FINITE DIFFERENCE STEP MUST BE GREATER THAN 0", .{ .gradient = .{ .numeric = .{ .step = 0 } } } },
        .{ "FINITE DIFFERENCE STEP MUST BE GREATER THAN 0", .{ .hessian = .{ .numeric = .{ .step = -1 } } } },
        .{ "FINITE DIFFERENCE STEP MUST BE GREATER THA", .{ .hessian = .{ .seminumeric = .{ .step = 0 } } } },
        .{ "FINITE DIFFERENCE CONVERGENCE THRESHOLD ", .{ .gradient = .{ .numeric = .{ .threshold = 0 } } } },
        .{ "FINITE DIFFERENCE CONVERGENCE THRESHOLD ", .{ .hessian = .{ .numeric = .{ .threshold = -1 } } } },
        .{ "FINITE DIFFERENCE CONVERGENCE THRESHO", .{ .hessian = .{ .seminumeric = .{ .threshold = 0 } } } },
        .{ "OPTIMIZATION ITERATIONS MUST BE GREATER TH", .{ .optimize = .{ .bfgs = .{ .iterations = 0 } } } },

        .{ "FINITE DIFFERENCE STEP MUST BE GREATER THAN 0", .{ .optimize = .{ .bfgs = .{ .gradient = .{ .numeric = .{ .step = 0 } } } } } },
    });

    if (comptime isMultistate(@TypeOf(valid))) try expectRejections(valid, .{
        .{ "FINITE DIFFERENCE STEP MUST BE GREATER THAN 0", .{ .nacv = .{ .numeric = .{ .step = 0 } } } },
    });
}

/// Expects frequencies, files, and the density cube of a correlated method that are not calculated to be rejected.
pub fn expectOutputRejections(comptime valid: anytype, comptime label: []const u8) !void {
    try expectRejections(valid, .{
        .{ "FREQUENCY CALCULATION REQUESTED BUT HESSIAN IS NOT CALCULATED", .{ .frequency = .{} } },
        .{ "GRADIENT WRITE REQUESTED BUT GRADIENT IS NOT", .{ .write = .{ .gradient = "g.mat" } } },
        .{ "HESSIAN WRITE REQUESTED BUT HESSIAN IS NOT CA", .{ .write = .{ .hessian = "h.mat" } } },
        .{ label ++ " DENSITY CUBE IS NOT S", .{ .write = .{ .cube = .{ .density = "d.cube" } } } },
    });

    if (comptime isMultistate(@TypeOf(valid))) try expectRejections(valid, .{
        .{ "NACV WRITE REQUESTED BUT NACV IS NOT CALCULATED", .{ .write = .{ .nacv = "d.mat" } } },
    });
}

/// Expects DFT and integral-direct references of a correlated method to be rejected.
pub fn expectReferenceRejections(comptime valid: anytype, comptime label: []const u8, comptime method: []const u8) !void {
    try expectRejections(valid, .{
        .{ label ++ " REQUIRES A HARTREE-FOCK REFERENC", .{ .hartree_fock = .{ .dft = .{ .exchange_correlation = "hyb_gga_xc_b3lyp" } } } },

        .{ "INTEGRAL DIRECT CALCULATION IS NOT SUPPORTED FOR " ++ method, .{ .hartree_fock = .{ .integral_direct = .{} } } },
    });
}

/// Expects derivatives, couplings, and optimizations of states that a valid input with one state does not calculate to be rejected.
pub fn expectStateRejections(comptime valid: anytype, comptime label: []const u8) !void {
    try expectRejections(valid, .{
        .{ label ++ " GRADIENT STATES LIST", .{ .gradient = .{ .analytic = .{ .states = &.{} } } } },
        .{ "GRADIENT STATE MUST BE LESS T", .{ .gradient = .{ .analytic = .{ .states = &.{1} } } } },
        .{ label ++ " HESSIAN STATES LIST MU", .{ .hessian = .{ .numeric = .{ .states = &.{} } } } },
        .{ "HESSIAN STATE MUST BE LESS ", .{ .hessian = .{ .seminumeric = .{ .states = &.{1} } } } },
        .{ "AT LEAST 2 STATES ARE REQUIRED FOR NACV CALCULATION", .{ .nacv = .{ .numeric = .{} } } },
    });

    try expectRejections(changed(valid, .{ .nstate = 2 }), .{
        .{ label ++ " NACV PAIRS LIST MUST NOT BE", .{ .nacv = .{ .numeric = .{ .pairs = &.{} } } } },
        .{ "NACV STATES MUST BE DISTINCT", .{ .nacv = .{ .numeric = .{ .pairs = &.{.{ 1, 1 }} } } } },
        .{ "NACV STATES MUST BE LESS THA", .{ .nacv = .{ .numeric = .{ .pairs = &.{.{ 0, 2 }} } } } },

        .{ "EXACTLY ONE STATE MUST BE SPECIFI", .{ .optimize = .{ .bfgs = .{ .gradient = .{ .analytic = .{ .states = &.{ 0, 1 } } } } } } },
        .{ "OPTIMIZATION STATE MUST BE LESS THAN N", .{ .optimize = .{ .bfgs = .{ .gradient = .{ .analytic = .{ .states = &.{2} } } } } } },
    });
}

/// Returns the coordinates in Bohr of the molecule of an electronic structure result.
fn coordinatesOf(res: anytype) []const f64 {
    return if (@hasField(@TypeOf(res), "hartree_fock")) res.hartree_fock.ints.sys.coors else res.ints.sys.coors;
}

/// Returns the angle that mixes the doubly excited determinant of H2 with the bond length in Bohr into its ground state.
fn mixingAngle(opt: anytype, length: f64) !f64 {
    const atoms = hydrogen(length);

    var res = try solve(changed(withAtoms(opt, &atoms), .{ .nacv = null }));
    defer res.deinit(gpa);

    try std.testing.expectEqualSlices(usize, &.{ 0, 1 }, res.dets.items[0]);
    try std.testing.expectEqualSlices(usize, &.{ 2, 3 }, res.dets.items[3]);

    return std.math.atan(res.C_ci.at(3, 0) / res.C_ci.at(0, 0));
}

/// Returns the value into which a literal of the type V is merged, with the defaults of all options that the literal does not mention.
fn initial(comptime T: type, comptime V: type) T {
    if (V == T or V == @TypeOf(null)) return undefined;

    if (@typeInfo(V) == .optional) return initial(T, @typeInfo(V).optional.child);

    switch (@typeInfo(T)) {
        .optional => |optional| return initial(optional.child, V),
        .@"struct" => |info| {
            var result: T = undefined;

            inline for (info.field_names, info.field_types, info.field_attrs) |name, Field, attributes| {
                if (comptime attributes.defaultValue(Field)) |value| {
                    @field(result, name) = value;
                } else if (@hasField(V, name)) {
                    @field(result, name) = initial(Field, @FieldType(V, name));
                } else @panic("OPTION '" ++ name ++ "' OF '" ++ @typeName(T) ++ "' MUST BE SPECIFIED");
            }

            return result;
        },
        .@"union" => {
            if (@typeInfo(V) != .@"struct") return undefined;

            const name = @typeInfo(V).@"struct".field_names[0];

            return @unionInit(T, name, initial(@FieldType(T, name), @FieldType(V, name)));
        },
        else => return undefined,
    }
}

/// Merges a literal into the target, where only the options that the literal mentions are changed.
fn merge(target: anytype, value: anytype) void {
    const T, const V = .{ @TypeOf(target.*), @TypeOf(value) };

    if (V == T or V == @TypeOf(null)) {
        target.* = value;
    } else switch (@typeInfo(T)) {
        .optional => |optional| {
            if (@typeInfo(V) == .optional) {
                if (value) |literal| merge(target, literal) else target.* = null;
            } else {
                if (target.* == null) target.* = initial(optional.child, V);

                merge(&target.*.?, value);
            }
        },
        .@"struct" => inline for (@typeInfo(V).@"struct".field_names) |name| {
            if (!@hasField(T, name)) @compileError("OPTION '" ++ name ++ "' DOES NOT EXIST IN '" ++ @typeName(T) ++ "'");

            merge(&@field(target, name), @field(value, name));
        },
        .@"union" => {
            if (@typeInfo(V) != .@"struct") {
                target.* = value;
            } else {
                const name = @typeInfo(V).@"struct".field_names[0];

                if (!std.mem.eql(u8, @tagName(target.*), name)) target.* = initial(T, V);

                merge(&@field(target, name), @field(value, name));
            }
        },
        .array => inline for (0..target.len) |i| merge(&target[i], value[i]),
        .pointer => |pointer| {
            const literal = @typeInfo(V) == .pointer and @typeInfo(@typeInfo(V).pointer.child) == .@"struct";

            target.* = if (literal) sliceOf(pointer.child, @typeInfo(V).pointer.child) else value;
        },
        else => target.* = value,
    }
}

/// Converts a pointer to a tuple of literals to a slice, which must be known at compile time to outlive the function.
fn sliceOf(comptime T: type, comptime Tuple: type) []const T {
    const attributes = @typeInfo(Tuple).@"struct".field_attrs;

    const elements = comptime blk: {
        var result: [attributes.len]T = undefined;

        for (&result, attributes, @typeInfo(Tuple).@"struct".field_types) |*element, attribute, Field| {
            element.* = initial(T, Field);

            merge(element, attribute.defaultValue(Field) orelse @compileError("ELEMENTS OF SLICES MUST BE KNOWN AT COMPILE TIME"));
        }

        break :blk result;
    };

    return &elements;
}

/// Returns whether the method calculates several states, for which its derivatives are selected.
fn isMultistate(comptime Options: type) bool {
    return Options == zinq.casscf.Options or Options == zinq.configuration_interaction.Options;
}

/// Returns the Hartree-Fock options of an electronic structure method, which are its own ones or those of its reference.
fn referenceOf(opt: anytype) *zinq.hartree_fock.Options {
    return if (@hasField(@TypeOf(opt.*), "hartree_fock")) &opt.hartree_fock else opt;
}

/// Returns the type of the result of the target with the given type of options.
fn Result(comptime Options: type) type {
    const target = Target(Options);

    return if (target == zinq.prime_numbers) target.Result else target.Result(f64);
}

/// Returns the module of the target with the given type of options.
fn Target(comptime Options: type) type {
    const targets = .{
        zinq.casscf,
        zinq.classical_dynamics,
        zinq.configuration_interaction,
        zinq.fourier_transform,
        zinq.hartree_fock,
        zinq.molecular_integrals,
        zinq.moller_plesset,
        zinq.potential_plot,
        zinq.prime_numbers,
        zinq.quantum_dynamics,
        zinq.tensor,
    };

    for (targets) |target| if (Options == target.Options) return target;

    @compileError("OPTIONS TYPE '" ++ @typeName(Options) ++ "' IS NOT SUPPORTED");
}

/// Returns the input of an electronic structure method with the molecule replaced.
fn withAtoms(opt: anytype, atoms: []const zinq.molecular_system.Atom) @TypeOf(opt) {
    var result = opt;

    referenceOf(&result).system = .{ .atoms = atoms };

    return result;
}
