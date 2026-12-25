//! Helpers shared by the tests: running calculations, comparing their energies, derivatives, and minima, and expecting failures.

const std = @import("std");
const zinq = @import("zinq");

const Matrix = zinq.tensor.Matrix(f64);

const gpa = std.testing.allocator;

const hydrogen = @import("molecules.zig").hydrogen;
const rotate = @import("molecules.zig").rotate;
const rotated = @import("molecules.zig").rotated;

/// Energy in Eh, largest gradient component in Eh/Bohr, and distances in Bohr of up to two atoms from the first one.
pub const Minimum = struct {
    energy: f64,
    gradient: f64,
    bonds: [2]f64,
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

    const x = if (@hasField(@TypeOf(res), "hartree_fock")) res.hartree_fock.ints.sys.coors else res.ints.sys.coors;

    var bonds = [2]f64{ 0, 0 };

    for (bonds[0..@min(2, x.len / 3 - 1)], 1..) |*bond, A| {
        bond.* = zinq.rigid_body.distance(f64, x[0..3].*, x[3 * A ..][0..3].*);
    }

    return .{ .energy = res.energy[if (states) |selected| selected[0] else 0], .gradient = res.grad[0].maxAbs(), .bonds = bonds };
}

/// Returns the input with the gradients from central differences of tightly converged energies instead of the analytic ones.
pub fn withNumericGradient(opt: anytype) @TypeOf(opt) {
    var numeric = opt;

    numeric.gradient = .{ .numeric = .{ .threshold = 1e-12 } };

    if (comptime isMultistate(@TypeOf(opt))) {
        numeric.gradient.?.numeric.states = opt.gradient.?.analytic.states;

        // the round-off of the fitted energies divided by the step outweighs its other error, so they need a larger step
        numeric.gradient.?.numeric.step = if (opt.aux_basis == null) 5e-5 else 1e-4;
    }

    return numeric;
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
    var res_expected, var res_actual = .{ try solve(expected), try solve(actual) };

    defer {
        res_expected.deinit(gpa);

        res_actual.deinit(gpa);
    }

    try expectSameMatrices(res_expected.grad, res_actual.grad, tolerance);
}

/// Expects the analytic gradients of all requested states to match finite differences of their energies.
pub fn expectNumericGradients(opt: anytype, tolerance: f64) !void {
    try expectSameGradients(withNumericGradient(opt), opt, tolerance);
}

/// Expects the analytic gradients on the restricted and the generalized reference to match finite differences of the restricted energy.
pub fn expectNumericGradientsOfBoth(opt: anytype, tolerance: f64) !void {
    var numeric = try solve(withNumericGradient(opt));
    defer numeric.deinit(gpa);

    for ([_]bool{ false, true }) |generalized| {
        var variant = opt;

        referenceOf(&variant).generalized = if (generalized) .{} else null;

        var analytic = try solve(variant);
        defer analytic.deinit(gpa);

        try expectSameMatrices(numeric.grad, analytic.grad, tolerance);
    }
}

/// Expects the gradients of all requested states to turn together with the molecule, because the energies do not depend on its orientation.
pub fn expectRotatedGradients(opt: anytype, atoms: anytype, tolerance: f64) !void {
    const turned = rotated(atoms);

    var res, var res_rotated = .{ try solve(withAtoms(opt, &atoms)), try solve(withAtoms(opt, &turned)) };

    defer {
        res.deinit(gpa);

        res_rotated.deinit(gpa);
    }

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

    var res, var res_rotated = .{ try solve(withAtoms(opt, &atoms)), try solve(withAtoms(opt, &turned)) };

    defer {
        res.deinit(gpa);

        res_rotated.deinit(gpa);
    }

    var expected: [3 * atoms.len]f64 = undefined;

    for (0..atoms.len) |A| expected[3 * A ..][0..3].* = rotate(res.nacv[0].rowSlice(A)[0..3].*);

    var product: f64 = 0;

    for (expected, res_rotated.nacv[0].data) |e, a| product += e * a;

    for (&expected) |*e| e.* *= std.math.sign(product);

    try expectClose(&expected, res_rotated.nacv[0].data, tolerance);
}

/// Expects the coupling of the two lowest states to be nonzero and to change only its sign when the states are exchanged.
pub fn expectAntisymmetricCoupling(opt: anytype, tolerance: f64) !void {
    var exchanged = opt;

    exchanged.nacv.?.numeric.pairs = &.{ .{ 0, 1 }, .{ 1, 0 } };

    var res = try solve(exchanged);
    defer res.deinit(gpa);

    try std.testing.expectEqual(2, res.nacv.len);

    try std.testing.expect(res.nacv[0].maxAbs() > 0.1);

    for (res.nacv[0].data, res.nacv[1].data) |forward, backward| try std.testing.expectApproxEqAbs(-forward, backward, tolerance);
}

/// Expects correlation to lower the wavenumber in cm^-1 of a diatomic molecule and half of its quantum in Eh to be the zero-point energy.
pub fn expectLoweredWavenumber(opt: anytype, tolerance: f64) !void {
    const options = opt.hessian.?.seminumeric;

    var input = opt;

    input.frequency = .{};

    var correlated = try solve(input);
    defer correlated.deinit(gpa);

    input.hartree_fock.hessian = .{ .seminumeric = .{ .step = options.step, .threshold = options.threshold } };

    input.hartree_fock.frequency = .{};

    var uncorrelated = try solve(input.hartree_fock);
    defer uncorrelated.deinit(gpa);

    const wavenumber = zinq.constants.AU2CM * correlated.freqs[0].at(5);

    try std.testing.expect(wavenumber > 4000 and wavenumber < zinq.constants.AU2CM * uncorrelated.freqs[0].at(5) - 50);

    try std.testing.expectApproxEqAbs(0.5 * wavenumber * zinq.constants.CM2AU, correlated.thermo[0].E_zpve, tolerance);
}

/// Expects two inputs to give the same Hessians of all requested states.
pub fn expectSameHessians(expected: anytype, actual: @TypeOf(expected), tolerance: f64) !void {
    var res_expected, var res_actual = .{ try solve(expected), try solve(actual) };

    defer {
        res_expected.deinit(gpa);

        res_actual.deinit(gpa);
    }

    try expectSameMatrices(res_expected.hess, res_actual.hess, tolerance);
}

/// Expects the sums over the atoms in the rows of all Hessians to vanish, because a common translation does not change the gradient.
pub fn expectTranslationInvariance(hessians: []const Matrix, natom: usize, tolerance: f64) !void {
    for (hessians) |H| {
        try std.testing.expectEqual([2]usize{ 3 * natom, 3 * natom }, H.shape);

        for (0..H.nrow()) |r| for (0..3) |axis| {
            var sum: f64 = 0;

            for (0..natom) |B| sum += H.at(r, 3 * B + axis);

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

        var displaced = withAtoms(opt, &atoms);

        displaced.hessian = null;

        energy.* = try energyOf(displaced);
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

/// Expects two optimizations to end in the same minimum within the tolerances in Eh and in Bohr.
pub fn expectSameMinimum(expected: Minimum, actual: Minimum, energy_tolerance: f64, bond_tolerance: f64) !void {
    try std.testing.expectApproxEqAbs(expected.energy, actual.energy, energy_tolerance);

    try expectClose(&expected.bonds, &actual.bonds, bond_tolerance);
}

/// Expects a call to fail with the error, or any if null, and the message, of which only the start is given if it ends with a space.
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

        const prefix = std.mem.endsWith(u8, message, " ") and std.mem.startsWith(u8, text, message);

        if (!prefix) try std.testing.expectEqualStrings(message, text);

        if (expected) |e| try std.testing.expectEqual(e, err);
    }
}

/// Expects the calculation to fail as an invalid input with the message.
pub fn expectFailure(opt: anytype, message: []const u8) !void {
    try expectError(error.InvalidInput, message, solve, .{opt});
}

/// Expects an input that passes the validation to fail with the message when it is calculated.
pub fn expectRunFailure(opt: anytype, message: []const u8) !void {
    try zinq.validation.checkInvalidInput(opt);

    try expectFailure(opt, message);
}

/// Expects a function of the path and the arguments to reject a file with the text, whose path is inserted in the message.
pub fn expectFileRejected(text: []const u8, message: []const u8, comptime function: anytype, args: anytype) !void {
    var tmp = std.testing.tmpDir(.{});
    defer tmp.cleanup();

    try tmp.dir.writeFile(std.testing.io, .{ .sub_path = "A.mat", .data = text });

    const path = try tmpPath(tmp, "A.mat", gpa);
    defer gpa.free(path);

    const expected = try std.mem.replaceOwned(u8, gpa, message, "{s}", path);
    defer gpa.free(expected);

    try expectError(null, expected, function, .{path} ++ args);
}

/// Expects the validation to reject the input with the message before anything is calculated.
pub fn expectRejected(opt: anytype, message: []const u8) !void {
    try expectError(error.InvalidInput, message, zinq.validation.checkInvalidInput, .{opt});
}

/// Expects the valid input to be rejected with the message after one of its options is replaced.
pub fn expectFieldRejected(valid: anytype, comptime field: []const u8, value: @FieldType(@TypeOf(valid), field), message: []const u8) !void {
    var opt = valid;

    @field(opt, field) = value;

    try expectRejected(opt, message);
}

/// Expects the valid input to be rejected with the message after one of the options of its Hartree-Fock reference is replaced.
pub fn expectReferenceRejected(valid: anytype, comptime field: []const u8, value: @FieldType(zinq.hartree_fock.Options, field), message: []const u8) !void {
    var opt = valid;

    @field(opt.hartree_fock, field) = value;

    try expectRejected(opt, message);
}

/// Returns the path of a file in the temporary directory.
pub fn tmpPath(tmp: std.testing.TmpDir, name: []const u8, allocator: std.mem.Allocator) ![]const u8 {
    return try std.fmt.allocPrint(allocator, ".zig-cache/tmp/{s}/{s}", .{ tmp.sub_path, name });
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
