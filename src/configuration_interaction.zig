//! Solves the Configuration Interaction equations by diagonalizing the Hamiltonian over a Slater determinant basis.

const std = @import("std");

const cblas = @import("cimport.zig").cblas;

const Allocator = std.mem.Allocator;

const CubeWrite = @import("cube.zig").CubeWrite;
const DualMatrix = @import("dual.zig").DualMatrix;
const DualTensor = @import("dual.zig").DualTensor;
const FittingDerivativeWorkspace = @import("density_fitting.zig").FittingDerivativeWorkspace;
const FrequencyOptions = @import("frequency_analysis.zig").Options;
const GradientOptions = @import("nuclear_derivative.zig").GradientOptions(true);
const HessianOptions = @import("nuclear_derivative.zig").HessianOptions(true);
const NacvOptions = @import("nuclear_derivative.zig").NacvOptions;
const HartreeFockOptions = @import("hartree_fock.zig").Options;
const HartreeFockResult = @import("hartree_fock.zig").Result;
const Matrix = @import("tensor.zig").Matrix;
const MolecularSystem = @import("molecular_system.zig").MolecularSystem;
const OptimizeOptions = @import("molecular_optimization.zig").OptimizeOptions(GradientOptions);
const PrintOptions = @import("determinant.zig").PrintOptions;
const Stopwatch = @import("read_write.zig").Stopwatch;
const Tensor = @import("tensor.zig").Tensor;
const Vector = @import("tensor.zig").Vector;

const freeMatrices = @import("tensor.zig").freeMatrices;

const applySpinPenalty = @import("slater_condon.zig").applySpinPenalty;
const b2ms = @import("integral_transform.zig").b2ms;
const buildFittingIntegrals = @import("density_fitting.zig").buildFittingIntegrals;
const buildHamiltonianMatrix = @import("slater_condon.zig").buildHamiltonianMatrix;
const gemm = @import("linear_algebra.zig").gemm;
const generateCasDets = @import("determinant.zig").generateCasDets;
const generateDets = @import("determinant.zig").generateDets;
const printDeterminants = @import("determinant.zig").printDeterminants;
const printf = @import("read_write.zig").printf;
const slater = @import("slater_condon.zig").slater;
const syevd = @import("linear_algebra.zig").syevd;
const transformInts = @import("integral_transform.zig").transformInts;

/// Configurations for CI determinant subspaces, active spaces, optimization, and derivative settings.
pub const Options = struct {
    aux_basis: ?[]const u8 = null,
    frequency: ?FrequencyOptions = null,
    gradient: ?GradientOptions = null,
    hartree_fock: HartreeFockOptions,
    hessian: ?HessianOptions = null,
    nacv: ?NacvOptions = null,
    nstate: u32 = 1,
    nthreads: u32 = 1,
    optimize: ?OptimizeOptions = null,
    space: SpaceOptions = .{ .excitations = &.{ 1, 2 } },
    write: Write = .{},
};

/// Active space dimensions specifying active electrons and active orbitals for CASCI calculations.
pub const CasSpaceOptions = struct {
    active_electrons: u32,
    active_orbitals: u32,
    multiplicity: u32 = 1,
    spin_penalty: ?f64 = null,
};

/// Tagged union specifying determinant subspace selection via CAS or excitation levels.
pub const SpaceOptions = union(enum) {
    cas: CasSpaceOptions,
    excitations: []const u32,
};

/// Output file destinations for CI geometry, gradients, Hessians, and nonadiabatic coupling vectors.
const Write = struct {
    cube: CubeWrite = .{},
    geometry: ?[]const u8 = null,
    gradient: ?[]const u8 = null,
    hessian: ?[]const u8 = null,
    nacv: ?[]const u8 = null,
};

/// Holds CI results: reference SCF results, state energies, wavefunctions, and optional nuclear derivatives.
pub fn Result(comptime T: type) type {
    return struct {
        hartree_fock: HartreeFockResult(T),

        C_ci: Matrix(T),

        energy: []T,

        grad: []Matrix(T) = &.{},
        hess: []Matrix(T) = &.{},
        nacv: []Matrix(T) = &.{},

        /// Frees all allocated memory associated with the CI results.
        pub fn deinit(self: *@This(), gpa: Allocator) void {
            self.hartree_fock.deinit(gpa);

            self.C_ci.deinit(gpa);
            gpa.free(self.energy);

            freeMatrices(T, self.grad, gpa);
            freeMatrices(T, self.hess, gpa);
            freeMatrices(T, self.nacv, gpa);
        }
    };
}

/// CI state energies and determinant coefficient vectors returned by a Hamiltonian diagonalization.
fn CiSolution(comptime T: type) type {
    return struct { Vector(T), Matrix(T) };
}

/// Aligns molecular orbital and CI state phases with a reference step to preserve wavefunction continuity.
pub fn alignPhases(comptime T: type, C_mo: *Matrix(T), C_ci: *Matrix(T), mo_prev: ?Matrix(T), ci_prev: ?Matrix(T), dets: []const []const usize, gen: bool, flipped: ?[]bool) void {
    if (mo_prev) |prev| {
        for (0..C_mo.ncol()) |p| {
            var mo_overlap: T = 0;

            for (0..C_mo.nrow()) |mu| {
                mo_overlap += C_mo.at(mu, p) * prev.at(mu, p);
            }

            if (mo_overlap < 0) {
                for (0..C_mo.nrow()) |mu| {
                    C_mo.ptr(mu, p).* = -C_mo.at(mu, p);
                }

                for (dets, 0..) |det, d| {
                    const indexOf = std.mem.indexOfScalar;

                    var flip_det = (indexOf(usize, det, 2 * p) != null) != (indexOf(usize, det, 2 * p + 1) != null);

                    if (gen) {
                        flip_det = indexOf(usize, det, p) != null;
                    }

                    if (flip_det) for (0..C_ci.ncol()) |k| {
                        C_ci.ptr(d, k).* = -C_ci.at(d, k);
                    };
                }
            }
        }
    }

    if (ci_prev) |prev| {
        for (0..C_ci.ncol()) |k| {
            var overlap: T = 0;

            for (0..C_ci.nrow()) |d| {
                overlap += C_ci.at(d, k) * prev.at(d, k);
            }

            if (overlap < 0) {
                if (flipped) |f| if (k < f.len) {
                    f[k] = true;
                };

                for (0..C_ci.nrow()) |d| {
                    C_ci.ptr(d, k).* = -C_ci.at(d, k);
                }
            }
        }
    }
}

/// Evaluates Hamiltonian matrix elements in the determinant basis and diagonalizes to get CI state energies.
pub fn computeCi(comptime T: type, io: ?std.Io, C: Matrix(T), ints: anytype, dets: anytype, VN: T, gen: bool, sp: ?f64, s2: f64, gpa: Allocator) !CiSolution(T) {
    var sw = if (io) |out| Stopwatch.init(out, true) else null;

    var h_ms: Matrix(T), var g_ms: Tensor(T, 4) = .{ undefined, undefined };

    if (ints.B) |B| {
        h_ms, g_ms = try transformInts(T, .{ C, gen }, ints.H.?, B, gpa);
    }

    if (ints.B == null) {
        h_ms, g_ms = try transformInts(T, .{ C, gen }, ints.H.?, ints.g.?, gpa);
    }

    defer {
        h_ms.deinit(gpa);
        g_ms.deinit(gpa);
    }

    if (sw) |*w| try w.lap(" ");

    if (sw) |*w| try w.begin("CI MATRIX ASSEMBLY TIME:");

    const res = try diagonalizeHamiltonian(T, dets, h_ms, g_ms, VN, sp, s2, gpa);

    if (sw) |*w| try w.lap(" ");

    return res;
}

/// Computes CAS-CI energies and coefficients from MO integrals restricted to the leading nocc core and active orbitals.
pub fn computeCasCi(comptime T: type, dets: anytype, h_mo: Matrix(T), two_e: anytype, VN: T, sp: ?f64, s2: f64, nocc: usize, gpa: Allocator) !CiSolution(T) {
    const nsp = 2 * nocc;

    var h_ms = try Matrix(T).initZero(nsp, nsp, gpa);
    defer h_ms.deinit(gpa);

    for (0..nocc) |p| for (0..nocc) |q| {
        h_ms.ptr(2 * p, 2 * q).*, h_ms.ptr(2 * p + 1, 2 * q + 1).* = .{ h_mo.at(p, q), h_mo.at(p, q) };
    };

    var g_ms = try Tensor(T, 4).initZero(.{ nsp, nsp, nsp, nsp }, gpa);
    defer g_ms.deinit(gpa);

    if (comptime two_e.shape.len == 3) try b2ms(T, &g_ms, two_e, gpa);

    if (comptime two_e.shape.len == 4) for (0..nocc) |p| for (0..nocc) |q| for (0..nocc) |r| for (0..nocc) |t| {
        const val = two_e.at(.{ p, q, r, t });

        for (0..2) |a| for (0..2) |b| g_ms.set(.{ 2 * p + a, 2 * q + b, 2 * r + a, 2 * t + b }, val);
    };

    return try diagonalizeHamiltonian(T, dets, h_ms, g_ms, VN, sp, s2, gpa);
}

/// Builds the determinant Hamiltonian, diagonalizes it with an optional S^2 penalty, and returns penalty-free state energies.
pub fn diagonalizeHamiltonian(comptime T: type, dets: anytype, h_ms: Matrix(T), g_ms: Tensor(T, 4), VN: T, penalty: ?f64, s2: f64, gpa: Allocator) !CiSolution(T) {
    var H_ci = try buildHamiltonianMatrix(T, dets, h_ms, g_ms, gpa);
    defer H_ci.deinit(gpa);

    const pen = penalty orelse return try solveEigenvalueProblem(T, H_ci, VN, gpa);

    var H_pen = try H_ci.clone(gpa);
    defer H_pen.deinit(gpa);

    applySpinPenalty(T, &H_pen, dets, pen, s2);

    var E, var C_ci = try solveEigenvalueProblem(T, H_pen, VN, gpa);

    errdefer E.deinit(gpa);

    errdefer C_ci.deinit(gpa);

    gemm(T, &H_pen, H_ci, C_ci, 1, 0, false, false);

    for (0..E.length()) |k| {
        var e_k: T = VN;

        for (0..dets.len) |i| e_k += C_ci.at(i, k) * H_pen.at(i, k);

        E.ptr(k).* = e_k;
    }

    return .{ E, C_ci };
}

/// Solves the Configuration Interaction Hamiltonian eigenvalue problem over the determinant space.
pub fn solve(comptime T: type, io: std.Io, opt: Options, sys: *MolecularSystem(T), ref: HartreeFockResult(T), log: bool, gpa: Allocator) !Result(T) {
    _ = sys;

    var hfres = ref;
    errdefer hfres.deinit(gpa);

    cblas.openblas_set_num_threads(@intCast(opt.nthreads));

    const generalized = opt.hartree_fock.generalized;

    const nel = hfres.ints.sys.nel;

    const nmo = if (generalized) hfres.C_mo.ncol() / 2 else hfres.C_mo.ncol();

    try validateSpaceOptions(opt, nel, nmo);

    var timer = std.Io.Timestamp.now(io, .real);

    if (log) {
        switch (opt.space) {
            .cas => |c| {
                const fmt = "\nCASCI SPACE: CAS({d}, {d})\n\nSLATER DETERMINANT TIME:";

                try printf(io, fmt, .{ c.active_electrons, c.active_orbitals });
            },
            .excitations => |ex| {
                try printf(io, "\nCI EXCITATIONS CONSIDERED: [", .{});

                for (0..ex.len) |i| {
                    try printf(io, "{d}{s}", .{ ex[i], if (i == ex.len - 1) "]" else ", " });
                }

                try printf(io, "\n\nSLATER DETERMINANT TIME:", .{});
            },
        }
    }

    timer = std.Io.Timestamp.now(io, .real);

    var dets = switch (opt.space) {
        .cas => |c| blk: {
            const ncore = (hfres.ints.sys.nel - c.active_electrons) / 2;

            break :blk try generateCasDets(ncore, c.active_orbitals, c.active_electrons, c.multiplicity, gpa);
        },
        .excitations => |ex| try generateDets(hfres.ints.sys.nel, 2 * hfres.ints.sys.nbf, ex, gpa),
    };

    defer {
        for (0..dets.items.len) |i| gpa.free(dets.items[i]);

        dets.deinit(gpa);
    }

    if (opt.nstate > dets.items.len) {
        std.log.err("NUMBER OF REQUESTED CI STATES EXCEEDS DETERMINANT COUNT", .{});

        return error.InvalidInput;
    }

    if (log) {
        try printf(io, " {f}\n\nNUMBER OF DETERMINANTS: {d}\n\nORBITAL TRANSFORMS TIME:", .{ timer.untilNow(io, .real), dets.items.len });
    }

    const penalty, const s2_target = switch (opt.space) {
        .cas => |c| blk: {
            const s_target = 0.5 * @as(f64, @floatFromInt(c.multiplicity - 1));

            break :blk .{ c.spin_penalty, s_target * (s_target + 1.0) };
        },
        .excitations => .{ null, 0.0 },
    };

    const nrep = try hfres.ints.sys.nrep();

    const io_ci = if (log) io else null;

    if (opt.aux_basis) |aux| {
        try buildFittingIntegrals(T, &hfres.ints, aux, if (opt.gradient) |g| g == .analytic else false, opt.nthreads, gpa);
    }

    var E: Vector(T), var C_ci: Matrix(T) = .{ undefined, undefined };

    E, C_ci = try computeCi(T, io_ci, hfres.C_mo, hfres.ints, dets.items, nrep, generalized, penalty, s2_target, gpa);

    errdefer {
        E.deinit(gpa);

        C_ci.deinit(gpa);
    }

    if (log) {
        const n_states = @min(opt.nstate, E.length());

        if (n_states == 1) {
            try printf(io, "\nFINAL CI ENERGY: {d:.14} Eh\n", .{E.at(0)});
        }

        if (n_states > 1) {
            try printf(io, "\n", .{});

            for (0..n_states) |k| {
                try printf(io, "STATE {d:2} FINAL CI ENERGY: {d:.14} Eh\n", .{ k, E.at(k) });
            }
        }

        const ncore = switch (opt.space) {
            .cas => |c| (hfres.ints.sys.nel - c.active_electrons) / 2,
            .excitations => 0,
        };

        const norbs = switch (opt.space) {
            .cas => |c| c.active_orbitals,
            .excitations => hfres.C_mo.ncol(),
        };

        const prt_opt: PrintOptions = .{ .nstates = n_states, .ncore = ncore, .norbs = norbs, .gen = generalized };

        try printDeterminants(T, io, C_ci, hfres.C_mo, hfres.ints.S.?, dets.items, prt_opt, gpa);
    }

    var grad: []Matrix(T) = &.{};

    errdefer freeMatrices(T, grad, gpa);

    if (opt.gradient) |g| switch (g) {
        .analytic => |a| {
            const states = a.states orelse &[_]u32{0};

            grad = try calculateCiGradient(T, hfres, C_ci, dets.items, states, gpa);
        },
        .numeric => {},
    };

    return .{
        .hartree_fock = hfres,

        .C_ci = C_ci,
        .grad = grad,
        .hess = &.{},
        .nacv = &.{},

        .energy = E.data,
    };
}

/// Diagonalizes the CI Hamiltonian matrix to yield state energies and coefficients.
pub fn solveEigenvalueProblem(comptime T: type, H_ci: Matrix(T), VN: T, gpa: Allocator) !CiSolution(T) {
    var E = try Vector(T).init(H_ci.shape[0], gpa);
    errdefer E.deinit(gpa);

    var C_ci = try Matrix(T).initZero(H_ci.shape[0], H_ci.shape[0], gpa);
    errdefer C_ci.deinit(gpa);

    try syevd(T, &E, &C_ci, H_ci);

    for (0..E.length()) |i| {
        E.ptr(i).* += VN;
    }

    return .{ E, C_ci };
}

/// Validates orbital space partitioning consistency for Complete Active Space calculations.
fn validateSpaceOptions(opt: Options, nel: usize, nmo: usize) !void {
    if (opt.space == .cas) {
        const c = opt.space.cas;

        const nact_el, const nact = .{ c.active_electrons, c.active_orbitals };

        if (nact_el > nel or (nel - nact_el) % 2 != 0) {
            std.log.err("ACTIVE ELECTRONS MUST BE LESS THAN OR EQUAL TO TOTAL ELECTRONS WITH CLOSED SHELL CORE", .{});

            return error.InvalidInput;
        }

        const ncore = (nel - nact_el) / 2;

        if (ncore + nact > nmo) {
            std.log.err("ACTIVE PLUS CORE ORBITALS EXCEED MOLECULAR ORBITAL COUNT", .{});

            return error.InvalidInput;
        }
    }
}

/// Computes analytic nuclear gradients of CI state energies from two-electron integrals or fitting tensors.
fn calculateCiGradient(comptime T: type, hfres: HartreeFockResult(T), C_ci: Matrix(T), dets: []const []const usize, states: []const u32, gpa: Allocator) ![]Matrix(T) {
    const generalized = hfres.ints.sys.nbf != hfres.C_mo.shape[0];

    var grads = try gpa.alloc(Matrix(T), states.len);
    errdefer gpa.free(grads);

    var grads_done: usize = 0;
    errdefer for (0..grads_done) |k| grads[k].deinit(gpa);

    for (0..states.len) |idx| {
        grads[idx] = try hfres.ints.sys.nuclearRepulsionGradient(gpa);

        grads_done += 1;
    }

    var deriv_ws: ?FittingDerivativeWorkspace(T) = null;

    if (hfres.ints.B) |B| {
        deriv_ws = try FittingDerivativeWorkspace(T).init(hfres.ints.J.?, B.shape, gpa);
    }

    defer if (deriv_ws) |*w| w.deinit(gpa);

    for (0..3 * hfres.ints.sys.atoms.len) |coord| {
        const C_d = DualMatrix(T).fromMatrices(hfres.C_mo, hfres.dC_mo.?.slice(coord).asMatrix());

        const H_d = DualMatrix(T).fromMatrices(hfres.ints.H.?, hfres.ints.dH.?.slice(coord).asMatrix());

        var h_ms_d: DualMatrix(T), var g_ms_d: DualTensor(T, 4) = .{ undefined, undefined };

        if (deriv_ws) |*w| {
            const B_d = try w.evaluateCoord(hfres.ints, coord, gpa);

            h_ms_d, g_ms_d = try transformInts(T, .{ C_d, generalized }, H_d, B_d, gpa);
        }

        if (deriv_ws == null) {
            const g_d = DualTensor(T, 4).fromTensors(hfres.ints.g.?, hfres.ints.dg.?.slice(coord));

            h_ms_d, g_ms_d = try transformInts(T, .{ C_d, generalized }, H_d, g_d, gpa);
        }

        defer {
            h_ms_d.deinit(gpa);
            g_ms_d.deinit(gpa);
        }

        for (0..dets.len) |m| for (m..dets.len) |n| {
            const factor: T = if (m == n) 1 else 2;

            const der = slater(T, dets[m], dets[n], h_ms_d.der, g_ms_d.der);

            for (states, 0..) |k, k_idx| {
                grads[k_idx].ptr(coord / 3, coord % 3).* += factor * C_ci.at(m, k) * C_ci.at(n, k) * der;
            }
        };
    }

    return grads;
}
