//! Tests of CI with open-shell references: reference values, one electron, dissociation, and invariance to the choice of the spin axes.

const std = @import("std");
const zinq = @import("zinq");

const gpa = std.testing.allocator;

/// Largest accepted deviation in Eh of energies that are equal in exact arithmetic.
const TOLERANCE = 1e-11;

/// Hydroxyl radical in angstrom.
const hydroxyl = [_]zinq.molecular_system.Atom{
    // zig fmt: off
    .{ .element = "O", .coordinates = .{ 0.00, 0.00, 0.00 } },
    .{ .element = "H", .coordinates = .{ 0.00, 0.00, 0.97 } },
    // zig fmt: on
};

/// Tightly converged CISD calculation of four states of the hydroxyl radical on its doublet reference.
const reference = zinq.configuration_interaction.Options{
    .hartree_fock = .{
        .system = .{ .atoms = &hydroxyl },
        .basis = "builtin:sto-3g",
        .generalized = .{},
        .multiplicity = 2,
        .threshold = 1e-12,
    },
    .nstate = 4,
};

// Compares the energies of a radical with numbers from a separate program with its own integral code and its own construction of the Hamiltonian. The alpha and beta orbitals differ in an open shell, so an exchange of the two spins cannot stay hidden as in closed-shell molecules. With triple excitations the space is complete, and the four components of the ground state, two orientations of the unpaired orbital and two of the spin, must become exactly degenerate.
test "CISD and Full CI Energies of the OH Doublet Match Independent Reference Values (STO-3G)" {
    var cisd, var full = .{ try solve(reference), try solve(withFullSpace(reference)) };

    defer {
        cisd.deinit(gpa);

        full.deinit(gpa);
    }

    const expected = [_]f64{ -74.38718443158041, -74.36491359871872, -74.36416065914716 };

    for (expected, cisd.energy[0..3]) |e, a| try std.testing.expectApproxEqAbs(e, a, TOLERANCE);

    for (full.energy[0..4]) |energy| try std.testing.expectApproxEqAbs(-74.38718477149359, energy, TOLERANCE);
}

// Calculates the states of the hydrogen atom, whose single electron has nothing to correlate with. The ground state must keep the energy of the reference, and because only one electron exists, single excitations already give the exact spectrum, in which every level appears twice for the two directions of the spin.
test "CI States of the Hydrogen Atom Are Spin-Degenerate and Start with the Hartree-Fock Energy (cc-pVDZ)" {
    var opt = reference;

    opt.hartree_fock.system = .{ .atoms = hydroxyl[1..2] };

    opt.hartree_fock.basis, opt.nstate, opt.space = .{ "builtin:cc-pvdz", 10, .{ .excitations = .{ .levels = &.{1} } } };

    var res = try solve(opt);
    defer res.deinit(gpa);

    try std.testing.expectApproxEqAbs(res.hartree_fock.energy[0], res.energy[0], TOLERANCE);

    for (0..5) |k| try std.testing.expectApproxEqAbs(res.energy[2 * k], res.energy[2 * k + 1], TOLERANCE);
}

// Stretches H2 so far that it consists of two hydrogen atoms. Each atom carries one electron with two directions of its spin, so four states, a singlet and three components of a triplet, must have the energy of two isolated atoms. The restricted reference describes the singlet with half of its weight on two ions, which only CI can remove, while the triplet reference has the right energy from the start.
test "Four Lowest Full CI States of H2 Stretched to 8 Angstrom Equal Two Hydrogen Atoms (6-31G)" {
    const h2 = [_]zinq.molecular_system.Atom{
        // zig fmt: off
        .{ .element = "H", .coordinates = .{ 0.00, 0.00, 0.00 } },
        .{ .element = "H", .coordinates = .{ 0.00, 0.00, 8.00 } },
        // zig fmt: on
    };

    var atom = reference.hartree_fock;

    atom.system, atom.basis = .{ .{ .atoms = h2[0..1] }, "builtin:6-31g" };

    var res_atom = try zinq.electronic_structure.run(f64, std.testing.io, atom, false, gpa);
    defer res_atom.deinit(gpa);

    for ([_]u32{ 1, 3 }) |multiplicity| {
        var opt = reference;

        opt.hartree_fock.system, opt.hartree_fock.basis = .{ .{ .atoms = &h2 }, "builtin:6-31g" };

        opt.hartree_fock.generalized, opt.hartree_fock.multiplicity = .{ if (multiplicity == 1) null else .{}, multiplicity };

        var res = try solve(opt);
        defer res.deinit(gpa);

        for (res.energy[0..4]) |energy| try std.testing.expectApproxEqAbs(2 * res_atom.energy[0], energy, TOLERANCE);
    }
}

// Rotates the spins of all orbitals of a converged radical by the same angle and solves the CI again. The Hamiltonian does not contain spin, so the choice of the spin axes cannot change any energy. The rotated orbitals mix alpha and beta, so all matrix elements between spins that vanish for the usual orbitals contribute here.
test "CISD Energies of the OH Doublet Do Not Change When Its Spins Are Rotated (STO-3G)" {
    var hf = try zinq.electronic_structure.run(f64, std.testing.io, reference.hartree_fock, false, gpa);

    const n, const cos, const sin = .{ hf.ints.sys.nbf, @cos(0.4), @sin(0.4) };

    for (0..n) |mu| for (0..2 * n) |p| {
        const a, const b = .{ hf.C_mo.at(mu, p), hf.C_mo.at(n + mu, p) };

        hf.C_mo.ptr(mu, p).*, hf.C_mo.ptr(n + mu, p).* = .{ cos * a - sin * b, sin * a + cos * b };
    };

    var rotated = try zinq.configuration_interaction.solve(f64, std.testing.io, reference, hf, null, false, gpa);
    defer rotated.deinit(gpa);

    var res = try solve(reference);
    defer res.deinit(gpa);

    for (res.energy[0..4], rotated.energy[0..4]) |e, a| try std.testing.expectApproxEqAbs(e, a, TOLERANCE);
}

/// Runs the CI calculation of the input.
fn solve(opt: zinq.configuration_interaction.Options) !zinq.configuration_interaction.Result(f64) {
    return try zinq.electronic_structure.run(f64, std.testing.io, opt, false, gpa);
}

/// Returns the input with all excitation levels up to the third, the number of empty spin orbitals of the hydroxyl radical.
fn withFullSpace(opt: zinq.configuration_interaction.Options) zinq.configuration_interaction.Options {
    var full = opt;

    full.space = .{ .excitations = .{ .levels = &.{ 1, 2, 3 } } };

    return full;
}
