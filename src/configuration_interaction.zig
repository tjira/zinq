//! Solves the Configuration Interaction equations by diagonalizing the Hamiltonian over a Slater determinant basis.

const std = @import("std");

const Allocator = std.mem.Allocator;

const CasSpace = @import("casscf_orbital.zig").CasSpace;
const ChainOfSpheres = @import("chain_of_spheres.zig").ChainOfSpheres;
const CphfSolver = @import("orbital_response.zig").CphfSolver;
const CubeWrite = @import("cube.zig").CubeWrite;
const DavidsonOptions = @import("davidson.zig").Options;
const DeterminantSpace = @import("slater_condon.zig").DeterminantSpace;
const DualMatrix = @import("dual.zig").DualMatrix;
const DualCoulomb = @import("analytic_gradient.zig").DualCoulomb;
const FittingRequest = @import("density_fitting.zig").FittingRequest;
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
const ReferenceFitting = @import("density_fitting.zig").ReferenceFitting;
const ResponseOptions = @import("hartree_fock.zig").ResponseOptions;
const SigmaKernel = @import("slater_condon.zig").SigmaKernel;
const SpinPenalty = @import("slater_condon.zig").SpinPenalty;
const Stopwatch = @import("read_write.zig").Stopwatch;
const Tensor = @import("tensor.zig").Tensor;
const Vector = @import("tensor.zig").Vector;

const freeDeterminants = @import("determinant.zig").freeDeterminants;
const freeMatrices = @import("tensor.zig").freeMatrices;

const accumulateCiGradient = @import("slater_condon.zig").accumulateCiGradient;
const applySpinPenalty = @import("slater_condon.zig").applySpinPenalty;
const b2ms = @import("integral_transform.zig").b2ms;
const buildFittingIntegrals = @import("density_fitting.zig").buildFittingIntegrals;
const buildHamiltonianMatrix = @import("slater_condon.zig").buildHamiltonianMatrix;
const buildOrbitalLagrangian = @import("analytic_gradient.zig").buildOrbitalLagrangian;
const buildSpinOrbitalRdm = @import("reduced_density_matrix.zig").buildSpinOrbitalRdm;
const calculateAnalyticGradient = @import("analytic_gradient.zig").calculateAnalyticGradient;
const davidsonSolve = @import("davidson.zig").solve;
const diagonal = @import("slater_condon.zig").diagonal;
const dotSlice = @import("linear_algebra.zig").dotSlice;
const ensureDerivativeIntegrals = @import("molecular_integrals.zig").ensureDerivativeIntegrals;
const ensureFittingIntegrals = @import("density_fitting.zig").ensureFittingIntegrals;
const gemm = @import("linear_algebra.zig").gemm;
const generateDeterminants = @import("electronic_structure.zig").generateDeterminants;
const initMatrices = @import("tensor.zig").initMatrices;
const printDeterminants = @import("determinant.zig").printDeterminants;
const printf = @import("read_write.zig").printf;
const scatterSpatialToSpin = @import("integral_transform.zig").scatterSpatialToSpin;
const scatterSpatialToSpin1e = @import("integral_transform.zig").scatterSpatialToSpin1e;
const sigma = @import("slater_condon.zig").sigma;
const spinEigenvalue = @import("spin_analysis.zig").spinEigenvalue;
const syevd = @import("linear_algebra.zig").syevd;
const transformInts = @import("integral_transform.zig").transformInts;

/// Configurations for CI determinant subspaces, active spaces, optimization, and derivative settings.
pub const Options = struct {
    aux_basis: ?[]const u8 = null,
    davidson: ?DavidsonOptions = .{},
    frequency: ?FrequencyOptions = null,
    gradient: ?GradientOptions = null,
    hartree_fock: HartreeFockOptions,
    hessian: ?HessianOptions = null,
    nacv: ?NacvOptions = null,
    nstate: u32 = 1,
    nthreads: u32 = 1,
    optimize: ?OptimizeOptions = null,
    space: SpaceOptions = .{ .excitations = .{ .levels = &.{ 1, 2 } } },
    write: Write = .{},
};

/// Active space dimensions specifying active electrons and active orbitals for CASCI calculations.
pub const CasSpaceOptions = struct {
    active_electrons: u32,
    active_orbitals: u32,
    multiplicity: u32 = 1,
    spin_penalty: ?f64 = null,
};

/// Excitation levels relative to the Hartree-Fock reference with an optional S^2 penalty toward a target multiplicity.
pub const ExcitationSpaceOptions = struct {
    levels: []const u32,
    multiplicity: ?u32 = null,
    spin_penalty: ?f64 = null,
};

/// Tagged union specifying determinant subspace selection via CAS or excitation levels.
pub const SpaceOptions = union(enum) {
    cas: CasSpaceOptions,
    excitations: ExcitationSpaceOptions,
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

/// Output file destinations for CI geometry, gradients, Hessians, and nonadiabatic coupling vectors.
const Write = struct {
    cube: CubeWrite = .{},
    geometry: ?[]const u8 = null,
    gradient: ?[]const u8 = null,
    hessian: ?[]const u8 = null,
    nacv: ?[]const u8 = null,
};

/// CI state energies and determinant coefficient vectors returned by a Hamiltonian diagonalization.
fn CiSolution(comptime T: type) type {
    return struct { Vector(T), Matrix(T) };
}

/// Dual Slater-Condon contraction of CI eigenvectors with the dual spin-orbital integrals of one coordinate for the gradient engine.
fn CiContraction(comptime T: type) type {
    return struct {
        dets: []const []const usize,

        C_ci: Matrix(T),

        states: []const u32,

        generalized: bool,

        /// Adds sum_mn (2 - d_mn) c_m c_n dH_mn of every state from the dual coefficients C_d and the dual AO integrals of coord.
        pub fn accumulate(self: @This(), grads: []Matrix(T), coord: usize, C_d: DualMatrix(T), H_d: DualMatrix(T), two_d: DualCoulomb(T), gpa: Allocator) !void {
            switch (two_d) {
                inline else => |g_d| {
                    var h_ms_d, var g_ms_d = try transformInts(T, .{ C_d, self.generalized }, H_d, g_d, gpa);

                    defer {
                        h_ms_d.deinit(gpa);
                        g_ms_d.deinit(gpa);
                    }

                    var space = try DeterminantSpace.init(self.dets, gpa);
                    defer space.deinit(gpa);

                    try accumulateCiGradient(T, grads, coord, self.C_ci, self.states, space, .{ h_ms_d.der, g_ms_d.der }, gpa);
                },
            }
        }
    };
}

/// Direct action of the CI Hamiltonian, with optional S^2 penalty and shifted by the lowest diagonal element to keep residuals at full precision.
fn CiOperator(comptime T: type) type {
    return struct {
        space: DeterminantSpace,

        kernel: SigmaKernel(T, Matrix(T), Tensor(T, 4)),

        shift: T,

        /// Writes the sigma vectors S = (H + P - shift) C of the row vectors C.
        pub fn apply(self: @This(), S: []T, C: []const T, gpa: Allocator) !void {
            try sigma(S, C, self.space, self.kernel, gpa);

            for (S, C) |*s_i, c_i| s_i.* -= self.shift * c_i;
        }
    };
}

/// Root count, optional S^2 penalty, and optional Davidson settings that select how the CI Hamiltonian is diagonalized.
const CiSolver = struct {
    nstate: usize,
    penalty: ?SpinPenalty,
    davidson: ?DavidsonOptions,
};

/// Transforms the integrals to spin orbitals and solves the CI eigenproblem in the determinant basis for the CI state energies.
pub fn computeCi(comptime T: type, io: ?std.Io, C: Matrix(T), ints: anytype, dets: anytype, VN: T, gen: bool, solver: CiSolver, gpa: Allocator) !CiSolution(T) {
    var sw = if (io) |out| Stopwatch.init(out, true) else null;

    var h_ms, var g_ms = if (ints.B) |B| blk: {
        break :blk try transformInts(T, .{ C, gen }, ints.H.?, B, gpa);
    } else try transformInts(T, .{ C, gen }, ints.H.?, ints.g.?, gpa);

    defer {
        h_ms.deinit(gpa);
        g_ms.deinit(gpa);
    }

    if (sw) |*w| try w.lap(" ");

    if (sw) |*w| w.reset();

    const res = try solveHamiltonian(T, io, dets, h_ms, g_ms, VN, solver, gpa);

    if (sw) |*w| try w.lap("CI DIAGONALIZATION TIME: ");

    return res;
}

/// Computes CAS-CI energies and coefficients from MO integrals restricted to the leading nocc core and active orbitals.
pub fn diagonalizeCasHamiltonian(comptime T: type, dets: anytype, h_mo: Matrix(T), two_e: anytype, VN: T, sp: ?f64, s2: f64, nocc: usize, gpa: Allocator) !CiSolution(T) {
    const nsp = 2 * nocc;

    var h_ms = try Matrix(T).initZero(nsp, nsp, gpa);
    defer h_ms.deinit(gpa);

    scatterSpatialToSpin1e(&h_ms, h_mo, nocc);

    var g_ms = try Tensor(T, 4).initZero(.{ nsp, nsp, nsp, nsp }, gpa);
    defer g_ms.deinit(gpa);

    if (comptime two_e.shape.len == 3) try b2ms(T, &g_ms, two_e, gpa);

    if (comptime two_e.shape.len == 4) scatterSpatialToSpin(&g_ms, two_e, nocc);

    const penalty: ?SpinPenalty = if (sp) |lambda| .{ .lambda = lambda, .s2 = s2 } else null;

    return try diagonalizeHamiltonian(T, dets, h_ms, g_ms, VN, penalty, gpa);
}

/// Builds the determinant Hamiltonian, diagonalizes it with an optional S^2 penalty, and returns penalty-free state energies.
pub fn diagonalizeHamiltonian(comptime T: type, dets: anytype, h_ms: Matrix(T), g_ms: Tensor(T, 4), VN: T, penalty: ?SpinPenalty, gpa: Allocator) !CiSolution(T) {
    var H_ci = try buildHamiltonianMatrix(T, dets, h_ms, g_ms, gpa);
    defer H_ci.deinit(gpa);

    const pen = penalty orelse return try diagonalizeCiMatrix(T, H_ci, VN, gpa);

    var H_pen = try H_ci.clone(gpa);
    defer H_pen.deinit(gpa);

    applySpinPenalty(T, &H_pen, dets, pen.lambda, pen.s2);

    var E, var C_ci = try diagonalizeCiMatrix(T, H_pen, VN, gpa);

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

/// Finds the lowest CI roots by Davidson iteration on the direct sigma build, ranking guesses by the penalty-free diagonal, or densely without Davidson.
pub fn solveHamiltonian(comptime T: type, io: ?std.Io, dets: anytype, h_ms: Matrix(T), g_ms: Tensor(T, 4), VN: T, solver: CiSolver, gpa: Allocator) !CiSolution(T) {
    const dav = solver.davidson orelse return try diagonalizeHamiltonian(T, dets, h_ms, g_ms, VN, solver.penalty, gpa);

    if (solver.nstate * dav.subspace >= dets.len) return try diagonalizeHamiltonian(T, dets, h_ms, g_ms, VN, solver.penalty, gpa);

    var space = try DeterminantSpace.init(dets, gpa);
    defer space.deinit(gpa);

    var kernel = try SigmaKernel(T, Matrix(T), Tensor(T, 4)).init(h_ms, g_ms, null, gpa);
    defer kernel.deinit(gpa);

    var op: CiOperator(T) = .{ .space = space, .kernel = kernel, .shift = 0 };

    const work = try gpa.alloc(T, dets.len * @max(solver.nstate, 2));
    defer gpa.free(work);

    const diag, const rank = .{ work[0..dets.len], work[dets.len .. 2 * dets.len] };

    try diagonal(T, rank, op.space, op.kernel, gpa);

    op.kernel.penalty = solver.penalty;

    try diagonal(T, diag, op.space, op.kernel, gpa);

    op.shift = std.mem.min(T, rank);

    for (diag) |*d_i| d_i.* -= op.shift;

    var E, var X = try davidsonSolve(T, io, op, diag, rank, solver.nstate, dav, gpa);

    defer X.deinit(gpa);
    errdefer E.deinit(gpa);

    op.kernel.penalty = null;

    if (solver.penalty != null) try op.apply(work, X.data, gpa);

    for (0..E.length()) |k| {
        if (solver.penalty != null) E.ptr(k).* = dotSlice(T, X.rowSlice(k), work[k * dets.len ..][0..dets.len]);

        E.ptr(k).* += op.shift + VN;
    }

    return .{ E, try transposeRoots(T, X, gpa) };
}

/// Solves the Configuration Interaction Hamiltonian eigenvalue problem over the determinant space.
pub fn solve(comptime T: type, io: std.Io, opt: Options, sys: *MolecularSystem(T), ref: HartreeFockResult(T), log: bool, gpa: Allocator) !Result(T) {
    _ = sys;

    var hfres = ref;
    errdefer hfres.deinit(gpa);

    const generalized = opt.hartree_fock.generalized;

    const nel = hfres.ints.sys.nel;

    const nmo = if (generalized) hfres.C_mo.ncol() / 2 else hfres.C_mo.ncol();

    if (opt.space == .cas) _ = try CasSpace.init(nel, opt.space.cas.active_electrons, opt.space.cas.active_orbitals, nmo);

    if (log) {
        switch (opt.space) {
            .cas => |c| {
                const fmt = "\nCASCI SPACE: CAS({d}, {d})\n\nSLATER DETERMINANT TIME:";

                try printf(io, fmt, .{ c.active_electrons, c.active_orbitals });
            },
            .excitations => |ex| {
                try printf(io, "\nCI EXCITATIONS CONSIDERED: [", .{});

                for (ex.levels, 0..) |level, i| {
                    try printf(io, "{d}{s}", .{ level, if (i == ex.levels.len - 1) "]" else ", " });
                }

                try printf(io, "\n\nSLATER DETERMINANT TIME:", .{});
            },
        }
    }

    const timer = std.Io.Timestamp.now(io, .real);

    var dets = try generateDeterminants(nel, hfres.ints.sys.nbf, opt, gpa);

    defer freeDeterminants(&dets, gpa);

    if (opt.nstate > dets.items.len) {
        std.log.err("NUMBER OF REQUESTED CI STATES EXCEEDS DETERMINANT COUNT", .{});

        return error.InvalidInput;
    }

    if (log) {
        try printf(io, " {f}\n\nNUMBER OF DETERMINANTS: {d}\n\nORBITAL TRANSFORMS TIME:", .{ timer.untilNow(io, .real), dets.items.len });
    }

    const lambda, const s2_target = switch (opt.space) {
        .cas => |c| .{ c.spin_penalty, spinEigenvalue(c.multiplicity) },
        .excitations => |ex| .{ ex.spin_penalty, spinEigenvalue(ex.multiplicity orelse opt.hartree_fock.multiplicity) },
    };

    const penalty: ?SpinPenalty = if (lambda) |l| .{ .lambda = l, .s2 = s2_target } else null;

    const solver: CiSolver = .{ .nstate = opt.nstate, .penalty = penalty, .davidson = if (opt.space == .cas) null else opt.davidson };

    const nrep = hfres.ints.sys.nrep();

    const io_ci = if (log) io else null;

    const analytic_grad = if (opt.gradient) |g| g == .analytic else false;

    if (analytic_grad) try ensureDerivativeIntegrals(T, &hfres.ints, opt.nthreads, gpa);

    const z_vector = analytic_grad and opt.space == .excitations;

    if (z_vector) if (opt.hartree_fock.aux_basis) |ref_aux| {
        const req: FittingRequest = .{ .metric = true, .three_center = true, .metric_d1 = true, .three_center_d1 = true };

        try ensureFittingIntegrals(T, &hfres.ints, ref_aux, req, opt.nthreads, gpa);
    };

    var ref_fit: ReferenceFitting(T) = .{};
    defer ref_fit.deinit(gpa);

    if (opt.aux_basis) |aux| {
        ref_fit = try buildFittingIntegrals(T, &hfres.ints, aux, opt.hartree_fock.aux_basis, analytic_grad, opt.nthreads, gpa);
    }

    if (!z_vector) {
        ref_fit.deinit(gpa);

        ref_fit = .{};
    }

    var E, var C_ci = try computeCi(T, io_ci, hfres.C_mo, hfres.ints, dets.items, nrep, generalized, solver, gpa);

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
            .cas => |c| (nel - c.active_electrons) / 2,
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

            grad = try calculateCiGradient(T, io, .{ hfres, ref_fit }, opt, .{ C_ci, dets.items }, states, log, gpa);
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
pub fn diagonalizeCiMatrix(comptime T: type, H_ci: Matrix(T), VN: T, gpa: Allocator) !CiSolution(T) {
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

/// Computes analytic CI state gradients with the shared engine, using HF Z-vectors (in the reference fitting) or CPHF orbitals for CAS spaces.
fn calculateCiGradient(comptime T: type, io: std.Io, ref: anytype, opt: Options, ci: anytype, states: []const u32, log: bool, gpa: Allocator) ![]Matrix(T) {
    const hfres, const ref_fit = ref;

    const C_ci, const dets = ci;

    const method: CiContraction(T) = .{ .C_ci = C_ci, .dets = dets, .states = states, .generalized = hfres.isGeneralized() };

    if (opt.space == .cas) return calculateAnalyticGradient(T, hfres.ints, hfres.C_mo, .{ .cphf = hfres.dC_mo.? }, method, states.len, gpa);

    var hfres_ref = hfres;

    hfres_ref.ints = ref_fit.view(hfres.ints);

    var cosx: ?ChainOfSpheres(T) = null;

    if (opt.hartree_fock.cosx) |c| cosx = try ChainOfSpheres(T).init(hfres.ints.sys, c, hfres.isGeneralized(), opt.nthreads, gpa);

    defer if (cosx) |*w| w.deinit(gpa);

    var solver = try CphfSolver(T).init(hfres_ref, if (cosx) |*w| w else null, opt.hartree_fock.response orelse ResponseOptions{}, gpa);
    defer solver.deinit(gpa);

    const Z = try initMatrices(T, states.len, hfres.C_mo.nrow(), hfres.C_mo.nrow(), gpa);
    defer freeMatrices(T, Z, gpa);

    try solveZVectors(T, io, Z, &solver, hfres, ci, states, log, gpa);

    return calculateAnalyticGradient(T, hfres.ints, hfres.C_mo, .{ .z_vector = .{ .solver = &solver, .Z = Z } }, method, states.len, gpa);
}

/// Solves the HF Z-vector equation M Z = -L of every requested state from the orbital Lagrangian of its spin-orbital RDMs in hfres integrals.
fn solveZVectors(comptime T: type, io: std.Io, Z: []Matrix(T), solver: *CphfSolver(T), hfres: HartreeFockResult(T), ci: anytype, states: []const u32, log: bool, gpa: Allocator) !void {
    const C_ci, const dets = ci;

    const mo, const H = .{ .{ hfres.C_mo, hfres.isGeneralized() }, hfres.ints.H.? };

    var h_ms, var g_ms = if (hfres.ints.B) |B| try transformInts(T, mo, H, B, gpa) else try transformInts(T, mo, H, hfres.ints.g.?, gpa);

    defer {
        h_ms.deinit(gpa);
        g_ms.deinit(gpa);
    }

    var L = try Matrix(T).init(hfres.C_mo.nrow(), hfres.C_mo.nrow(), gpa);
    defer L.deinit(gpa);

    for (states, Z) |s, *z| {
        var gamma, var Gamma = try buildSpinOrbitalRdm(T, dets, C_ci, s, h_ms.nrow(), gpa);

        defer {
            gamma.deinit(gpa);
            Gamma.deinit(gpa);
        }

        try buildOrbitalLagrangian(T, &L, h_ms, g_ms, .{ gamma, Gamma }, solver.nocc, gpa);

        if (log) {
            try printf(io, "\nSOLVING Z-VECTOR FOR STATE {d}\n", .{s});

            try printf(io, "{s:4} {s:9} {s:9} {s:9}\n", .{ "ITER", "RMS(DZ)", "RMS(DP)", "TIME" });
        }

        try solver.solveZVector(z, L, io, log, gpa);
    }
}

/// Returns the eigenvectors stored as rows of X as the columns of a determinant by state coefficient matrix.
fn transposeRoots(comptime T: type, X: Matrix(T), gpa: Allocator) !Matrix(T) {
    var C_ci = try Matrix(T).init(X.ncol(), X.nrow(), gpa);

    for (0..X.nrow()) |k| for (0..X.ncol()) |i| C_ci.set(i, k, X.at(k, i));

    return C_ci;
}
