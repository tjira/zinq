//! Solves the Configuration Interaction equations by diagonalizing the Hamiltonian over a Slater determinant basis.

const std = @import("std");

const Allocator = std.mem.Allocator;

const CasSpace = @import("casscf_orbital.zig").CasSpace;
const ChainOfSpheres = @import("chain_of_spheres.zig").ChainOfSpheres;
const CphfSolver = @import("orbital_response.zig").CphfSolver;
const CubeWrite = @import("cube.zig").CubeWrite;
const DavidsonLog = @import("davidson.zig").Log;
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
const OptimizeOptions = @import("molecular_optimization.zig").OptimizeOptions(GradientOptions);
const PrintOptions = @import("determinant.zig").PrintOptions;
const ReferenceFitting = @import("density_fitting.zig").ReferenceFitting;
const ResponseOptions = @import("hartree_fock.zig").ResponseOptions;
const SigmaKernel = @import("slater_condon.zig").SigmaKernel;
const SpinPenalty = @import("slater_condon.zig").SpinPenalty;
const Stopwatch = @import("read_write.zig").Stopwatch;
const Tensor = @import("tensor.zig").Tensor;
const Thermochemistry = @import("frequency_analysis.zig").Thermochemistry;
const Vector = @import("tensor.zig").Vector;

const freeDeterminants = @import("determinant.zig").freeDeterminants;
const freeMatrices = @import("tensor.zig").freeMatrices;
const freeVectors = @import("tensor.zig").freeVectors;

const accumulateCiGradient = @import("slater_condon.zig").accumulateCiGradient;
const applySpinPenalty = @import("slater_condon.zig").applySpinPenalty;
const b2ms = @import("integral_transform.zig").b2ms;
const buildFittingIntegrals = @import("density_fitting.zig").buildFittingIntegrals;
const buildHamiltonianMatrix = @import("slater_condon.zig").buildHamiltonianMatrix;
const buildOrbitalLagrangian = @import("analytic_gradient.zig").buildOrbitalLagrangian;
const buildSpinOrbitalRdm = @import("reduced_density_matrix.zig").buildSpinOrbitalRdm;
const coupledBlocks = @import("slater_condon.zig").coupledBlocks;
const calculateAnalyticGradient = @import("analytic_gradient.zig").calculateAnalyticGradient;
const davidsonSolve = @import("davidson.zig").solveWithLog;
const diagonal = @import("slater_condon.zig").diagonal;
const dotSlice = @import("linear_algebra.zig").dotSlice;
const ensureDerivativeIntegrals = @import("molecular_integrals.zig").ensureDerivativeIntegrals;
const ensureFittingIntegrals = @import("density_fitting.zig").ensureFittingIntegrals;
const gemm = @import("linear_algebra.zig").gemm;
const generateDeterminants = @import("electronic_structure.zig").generateDeterminants;
const initMatrices = @import("tensor.zig").initMatrices;
const printDeterminants = @import("determinant.zig").printDeterminants;
const printf = @import("read_write.zig").printf;
const resolveThreads = @import("threading.zig").resolveThreads;
const scatterSpatialToSpin = @import("integral_transform.zig").scatterSpatialToSpin;
const scatterSpatialToSpin1e = @import("integral_transform.zig").scatterSpatialToSpin1e;
const sigma = @import("slater_condon.zig").sigma;
const spinEigenvalue = @import("spin_analysis.zig").spinEigenvalue;
const stateSpinSquared = @import("determinant.zig").stateSpinSquared;
const syevd = @import("linear_algebra.zig").syevd;
const transformInts = @import("integral_transform.zig").transformInts;

/// Norm of a guess root restricted to a block above which it seeds that block, so roots of a nearby geometry start in their own block.
const GUESS_NORM_MIN = 1e-2;

/// Configurations for CI determinant subspaces, active spaces, optimization, and derivative settings.
pub const Options = struct {
    aux_basis: ?[]const u8 = null,
    davidson: ?DavidsonOptions = null,
    frequency: ?FrequencyOptions = null,
    gradient: ?GradientOptions = null,
    hartree_fock: HartreeFockOptions,
    hessian: ?HessianOptions = null,
    nacv: ?NacvOptions = null,
    nstate: u32 = 1,
    nthreads: ?u32 = null,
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

        dets: std.ArrayList([]const usize),

        energy: []T,

        grad: []Matrix(T) = &.{},
        hess: []Matrix(T) = &.{},
        nacv: []Matrix(T) = &.{},

        freqs: []Vector(T) = &.{},

        thermo: []Thermochemistry(T) = &.{},

        /// Frees all allocated memory associated with the CI results.
        pub fn deinit(self: *@This(), gpa: Allocator) void {
            self.hartree_fock.deinit(gpa);

            self.C_ci.deinit(gpa);
            gpa.free(self.energy);

            freeMatrices(T, self.grad, gpa);
            freeMatrices(T, self.hess, gpa);
            freeMatrices(T, self.nacv, gpa);

            freeVectors(T, self.freqs, gpa);

            if (self.thermo.len > 0) gpa.free(self.thermo);

            freeDeterminants(&self.dets, gpa);
        }

        /// Returns the expectation value <S^2> of the state, which is S(S+1) for a state with the total spin S.
        pub fn spinSquared(self: @This(), state: usize) f64 {
            return stateSpinSquared(T, self.C_ci, state, self.dets.items);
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

/// Direct action of the CI Hamiltonian with an optional S^2 penalty, shifted by the lowest diagonal to keep the residuals precise.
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

/// Root count, optional S^2 penalty, Davidson settings, and optional guess roots of a nearby geometry, as determinant by state columns.
fn CiSolver(comptime T: type) type {
    return struct {
        nstate: usize,
        penalty: ?SpinPenalty,
        davidson: ?DavidsonOptions,
        guess: ?Matrix(T) = null,
    };
}

/// Lowest roots of one decoupled CI block: penalized eigenvalues theta that rank them, penalty-free energies E, and row eigenvectors X.
fn BlockRoots(comptime T: type) type {
    return struct {
        members: []const usize,

        E: Vector(T),
        X: Matrix(T),

        theta: Vector(T),

        /// Frees the eigenvalues, energies, and eigenvectors, leaving the borrowed member indices.
        pub fn deinit(self: *@This(), gpa: Allocator) void {
            self.theta.deinit(gpa);

            self.E.deinit(gpa);
            self.X.deinit(gpa);
        }
    };
}

/// Transforms the integrals to spin orbitals and solves the CI eigenproblem in the determinant basis for the CI state energies.
pub fn computeCi(comptime T: type, io: ?std.Io, C: Matrix(T), ints: anytype, dets: anytype, VN: T, gen: bool, solver: CiSolver(T), gpa: Allocator) !CiSolution(T) {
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

    if (sw) |*w| {
        if (solver.davidson != null) {
            try w.lap("\nCI DIAGONALIZATION TIME: ");
        }

        if (solver.davidson == null) {
            try w.lap("CI DIAGONALIZATION TIME: ");
        }
    }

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

/// Diagonalizes densely unless Davidson is requested, which finds the lowest roots per block, refined on the full space unless certified.
pub fn solveHamiltonian(comptime T: type, io: ?std.Io, dets: anytype, h_ms: Matrix(T), g_ms: Tensor(T, 4), VN: T, solver: CiSolver(T), gpa: Allocator) !CiSolution(T) {
    const dense = if (solver.davidson) |d| solver.nstate * d.subspace >= dets.len else true;

    if (dense) return diagonalizeHamiltonian(T, dets, h_ms, g_ms, VN, solver.penalty, gpa) catch |err| {
        const oom = "DENSE DIAGONALIZATION OF {d} DETERMINANTS EXCEEDS THE MEMORY, ENABLE DAVIDSON";

        if (err == error.OutOfMemory) std.log.err(oom, .{dets.len});

        return err;
    };

    const dav = solver.davidson.?;

    var kernel = try SigmaKernel(T, Matrix(T), Tensor(T, 4)).init(h_ms, g_ms, solver.penalty, gpa);
    defer kernel.deinit(gpa);

    const labels = try gpa.alloc(u32, dets.len);
    defer gpa.free(labels);

    const order = try gpa.alloc(usize, dets.len);
    defer gpa.free(order);

    const nblock, const delta = try groupBlocks(T, labels, order, dets, kernel, dav.coupling, gpa);

    const fmt = "\nCI HAMILTONIAN DECOUPLES INTO {d} BLOCKS WITH A {e:.2} Eh BOUND ON THE NEGLECTED COUPLINGS\n";

    if (io) |out| try printf(out, fmt, .{ nblock, delta });

    var seeded = solver;

    if (solver.guess) |G| if (G.nrow() != dets.len) {
        seeded.guess = null;
    };

    var blocks: std.ArrayList(BlockRoots(T)) = .empty;

    defer {
        for (blocks.items) |*b| b.deinit(gpa);

        blocks.deinit(gpa);
    }

    var start: usize = 0;

    while (start < order.len) {
        var end = start + 1;

        while (end < order.len and labels[order[end]] == labels[order[start]]) end += 1;

        const block_number = if (nblock == 1) null else blocks.items.len + 1;
        var block = try solveBlock(T, io, dets, order[start..end], kernel, seeded, block_number, gpa);
        errdefer block.deinit(gpa);

        try blocks.append(gpa, block);

        start = end;
    }

    var E, var C_ci = try selectRoots(T, blocks.items, dets.len, solver.nstate, VN, gpa);

    if (nblock == 1) return .{ E, C_ci };

    {
        errdefer {
            E.deinit(gpa);

            C_ci.deinit(gpa);
        }

        if (delta <= dav.threshold and try fullResidual(T, dets, kernel, C_ci, gpa) < dav.threshold) return .{ E, C_ci };
    }

    E.deinit(gpa);

    C_ci.deinit(gpa);

    if (io) |out| try printf(out, "\nREFINING CI ROOTS WITH THE FULL HAMILTONIAN\n", .{});

    const window = try keptTheta(T, blocks.items, solver.nstate, gpa) + 2 * @as(T, @floatCast(delta));

    for (blocks.items, 1..) |*b, block_number| while (b.theta.at(b.theta.length() - 1) <= window and b.theta.length() < b.members.len) {
        var G = try windowGuess(T, b[0..1], dets.len, std.math.inf(T), gpa);
        defer G.deinit(gpa);

        seeded.nstate, seeded.guess = .{ @min(2 * b.theta.length(), b.members.len), G };

        const more = try solveBlock(T, io, dets, b.members, kernel, seeded, block_number, gpa);

        b.deinit(gpa);

        b.* = more;
    };

    var G = try windowGuess(T, blocks.items, dets.len, window, gpa);
    defer G.deinit(gpa);

    seeded.nstate, seeded.guess = .{ G.ncol(), G };

    for (order, 0..) |*o, i| o.* = i;

    var full = try solveBlock(T, io, dets, order, kernel, seeded, null, gpa);
    defer full.deinit(gpa);

    return try selectRoots(T, &.{full}, dets.len, solver.nstate, VN, gpa);
}

/// Solves the Configuration Interaction Hamiltonian eigenvalue problem over the determinant space.
pub fn solve(comptime T: type, io: std.Io, opt: Options, ref: HartreeFockResult(T), guess: ?Matrix(T), log: bool, gpa: Allocator) !Result(T) {
    var hfres = ref;
    errdefer hfres.deinit(gpa);

    const generalized = opt.hartree_fock.generalized != null;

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

    errdefer freeDeterminants(&dets, gpa);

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

    const solver: CiSolver(T) = .{ .nstate = opt.nstate, .penalty = penalty, .davidson = opt.davidson, .guess = guess };

    const nrep = hfres.ints.sys.nrep();

    const io_ci = if (log) io else null;

    const analytic_grad, const nthreads = .{ if (opt.gradient) |g| g == .analytic else false, resolveThreads(opt.nthreads) };

    if (analytic_grad) try ensureDerivativeIntegrals(T, &hfres.ints, nthreads, gpa);

    const z_vector = analytic_grad and opt.space == .excitations;

    if (z_vector) if (opt.hartree_fock.aux_basis) |ref_aux| {
        const req: FittingRequest = .{ .metric = true, .three_center = true, .metric_d1 = true, .three_center_d1 = true };

        try ensureFittingIntegrals(T, &hfres.ints, ref_aux, req, nthreads, gpa);
    };

    var ref_fit: ReferenceFitting(T) = .{};
    defer ref_fit.deinit(gpa);

    if (opt.aux_basis) |aux| {
        ref_fit = try buildFittingIntegrals(T, &hfres.ints, aux, opt.hartree_fock.aux_basis, analytic_grad, nthreads, gpa);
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

        .dets = dets,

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

/// Computes analytic CI state gradients with the shared engine, using HF Z-vectors (reference fitting) or CPHF for CAS spaces.
fn calculateCiGradient(comptime T: type, io: std.Io, ref: anytype, opt: Options, ci: anytype, states: []const u32, log: bool, gpa: Allocator) ![]Matrix(T) {
    const hfres, const ref_fit = ref;

    const C_ci, const dets = ci;

    const method: CiContraction(T) = .{ .C_ci = C_ci, .dets = dets, .states = states, .generalized = hfres.isGeneralized() };

    if (opt.space == .cas) return calculateAnalyticGradient(T, hfres.ints, hfres.C_mo, .{ .cphf = hfres.dC_mo.? }, method, states.len, gpa);

    var hfres_ref = hfres;

    hfres_ref.ints = ref_fit.view(hfres.ints);

    var cosx: ?ChainOfSpheres(T) = null;

    if (opt.hartree_fock.cosx) |c| {
        cosx = try ChainOfSpheres(T).init(hfres.ints.sys, c, hfres.isGeneralized(), resolveThreads(opt.nthreads), gpa);
    }

    defer if (cosx) |*w| w.deinit(gpa);

    var solver = try CphfSolver(T).init(hfres_ref, if (cosx) |*w| w else null, opt.hartree_fock.response orelse ResponseOptions{}, gpa);
    defer solver.deinit(gpa);

    const Z = try initMatrices(T, states.len, hfres.C_mo.nrow(), hfres.C_mo.nrow(), gpa);
    defer freeMatrices(T, Z, gpa);

    try solveZVectors(T, io, Z, &solver, hfres, method, log, gpa);

    return calculateAnalyticGradient(T, hfres.ints, hfres.C_mo, .{ .z_vector = .{ .solver = &solver, .Z = Z } }, method, states.len, gpa);
}

/// Solves the HF Z-vector equations M Z = -L of the requested states from the orbital Lagrangians of their spin-orbital RDMs.
fn solveZVectors(comptime T: type, io: std.Io, Z: []Matrix(T), solver: *CphfSolver(T), hfres: HartreeFockResult(T), method: CiContraction(T), log: bool, gpa: Allocator) !void {
    const mo, const H = .{ .{ hfres.C_mo, hfres.isGeneralized() }, hfres.ints.H.? };

    var h_ms, var g_ms = if (hfres.ints.B) |B| try transformInts(T, mo, H, B, gpa) else try transformInts(T, mo, H, hfres.ints.g.?, gpa);

    defer {
        h_ms.deinit(gpa);
        g_ms.deinit(gpa);
    }

    var L = try Matrix(T).init(hfres.C_mo.nrow(), hfres.C_mo.nrow(), gpa);
    defer L.deinit(gpa);

    for (method.states, Z) |s, *z| {
        var gamma, var Gamma = try buildSpinOrbitalRdm(T, method.dets, method.C_ci, s, h_ms.nrow(), gpa);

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

/// Finds the lowest nroot penalized eigenpairs of a small block by diagonalizing its operator matrix, built from sigma on unit vectors.
fn denseRoots(comptime T: type, space: DeterminantSpace, kernel: anytype, nroot: usize, gpa: Allocator) !CiSolution(T) {
    const n = space.len();

    var I = try Matrix(T).initZero(n, n, gpa);
    defer I.deinit(gpa);

    var H = try Matrix(T).init(n, n, gpa);
    defer H.deinit(gpa);

    var U = try Matrix(T).init(n, n, gpa);
    defer U.deinit(gpa);

    var W = try Vector(T).init(n, gpa);
    defer W.deinit(gpa);

    I.addDiagonal(1);

    try sigma(H.data, I.data, space, kernel, gpa);

    try syevd(T, &W, &U, H);

    var theta = try Vector(T).init(nroot, gpa);
    errdefer theta.deinit(gpa);

    var X = try Matrix(T).init(nroot, n, gpa);

    @memcpy(theta.data, W.data[0..nroot]);

    for (0..nroot) |k| for (0..n) |i| X.set(k, i, U.at(i, k));

    return .{ theta, X };
}

/// Finds the lowest nroot penalized eigenpairs of a block by Davidson from the start vectors, shifted by the lowest penalty-free diagonal.
fn davidsonRoots(comptime T: type, log: ?DavidsonLog, space: DeterminantSpace, kernel: anytype, nroot: usize, dav: DavidsonOptions, start: []const T, gpa: Allocator) !CiSolution(T) {
    const n = space.len();

    const work = try gpa.alloc(T, 2 * n);
    defer gpa.free(work);

    const diag, const rank = .{ work[0..n], work[n..] };

    var free = kernel;

    free.penalty = null;

    try diagonal(T, rank, space, free, gpa);

    try diagonal(T, diag, space, kernel, gpa);

    const op: CiOperator(T) = .{ .space = space, .kernel = kernel, .shift = std.mem.min(T, rank) };

    for (diag) |*d_i| d_i.* -= op.shift;

    const theta, const X = try davidsonSolve(T, log, op, diag, .{ .rank = rank, .start = start }, nroot, dav, gpa);

    for (theta.data) |*t| t.* += op.shift;

    return .{ theta, X };
}

/// Returns the largest full-space residual ||(H+P)x - (x^T(H+P)x)x|| of the root columns, exposing couplings dropped between blocks.
fn fullResidual(comptime T: type, dets: anytype, kernel: anytype, C_ci: Matrix(T), gpa: Allocator) !T {
    const n, const nstate = .{ C_ci.nrow(), C_ci.ncol() };

    var space = try DeterminantSpace.init(dets, gpa);
    defer space.deinit(gpa);

    const X = try gpa.alloc(T, 2 * nstate * n);
    defer gpa.free(X);

    const S = X[nstate * n ..];

    for (0..nstate) |k| for (0..n) |i| {
        X[k * n + i] = C_ci.at(i, k);
    };

    try sigma(S, X[0 .. nstate * n], space, kernel, gpa);

    var max_res: T = 0;

    for (0..nstate) |k| {
        const x, const s = .{ X[k * n ..][0..n], S[k * n ..][0..n] };

        const theta, var r2: T = .{ dotSlice(T, x, s), 0 };

        for (x, s) |x_i, s_i| r2 += (s_i - theta * x_i) * (s_i - theta * x_i);

        max_res = @max(max_res, @sqrt(r2));
    }

    return max_res;
}

/// Labels the blocks joined by couplings above tol, sorts indices by block, and returns the block count and the dropped-coupling bound.
fn groupBlocks(comptime T: type, labels: []u32, order: []usize, dets: anytype, kernel: anytype, tol: f64, gpa: Allocator) !struct { usize, f64 } {
    var space = try DeterminantSpace.init(dets, gpa);
    defer space.deinit(gpa);

    const delta = try coupledBlocks(T, labels, space, kernel, tol, gpa);

    for (order, 0..) |*o, i| o.* = i;

    std.mem.sort(usize, order, @as([]const u32, labels), struct {
        fn lessThan(l: []const u32, a: usize, b: usize) bool {
            return l[a] < l[b];
        }
    }.lessThan);

    var count: usize = 0;

    for (labels, 0..) |l, i| count += @intFromBool(l == i);

    return .{ count, delta };
}

/// Returns the nstate-th lowest penalized eigenvalue over the roots of all blocks, the highest one kept by the root selection.
fn keptTheta(comptime T: type, blocks: []const BlockRoots(T), nstate: usize, gpa: Allocator) !T {
    var theta: std.ArrayList(T) = .empty;
    defer theta.deinit(gpa);

    for (blocks) |b| try theta.appendSlice(gpa, b.theta.data);

    std.mem.sort(T, theta.items, {}, std.sort.asc(T));

    return theta.items[nstate - 1];
}

/// Returns the penalty-free energies x^T H x of the row eigenvectors X, equal to their eigenvalues theta without a penalty.
fn penaltyFreeEnergies(comptime T: type, space: DeterminantSpace, kernel: anytype, theta: Vector(T), X: Matrix(T), gpa: Allocator) !Vector(T) {
    if (kernel.penalty == null) return try theta.clone(gpa);

    var free = kernel;

    free.penalty = null;

    const S = try gpa.alloc(T, X.data.len);
    defer gpa.free(S);

    try sigma(S, X.data, space, free, gpa);

    var E = try Vector(T).init(X.nrow(), gpa);

    for (0..X.nrow()) |k| E.ptr(k).* = dotSlice(T, X.rowSlice(k), S[k * X.ncol() ..][0..X.ncol()]);

    return E;
}

/// Writes the guess roots restricted to the block members as rows of start, keeping those whose norm there exceeds GUESS_NORM_MIN.
fn projectGuess(comptime T: type, start: []T, G: Matrix(T), members: []const usize) usize {
    const n, var count: usize = .{ members.len, 0 };

    for (0..start.len / n) |k| {
        const row = start[count * n ..][0..n];

        for (row, members) |*r, m| r.* = G.at(m, k);

        count += @intFromBool(@sqrt(dotSlice(T, row, row)) > GUESS_NORM_MIN);
    }

    return count;
}

/// Keeps the nstate roots of lowest penalized eigenvalue across all blocks as determinant by state columns with total energies.
fn selectRoots(comptime T: type, blocks: []const BlockRoots(T), ndet: usize, nstate: usize, VN: T, gpa: Allocator) !CiSolution(T) {
    const Pick = struct { theta: T, block: usize, root: usize };

    var picks: std.ArrayList(Pick) = .empty;
    defer picks.deinit(gpa);

    for (blocks, 0..) |b, i| for (0..b.theta.length()) |k| try picks.append(gpa, .{ .theta = b.theta.at(k), .block = i, .root = k });

    std.mem.sort(Pick, picks.items, {}, struct {
        fn lessThan(_: void, a: Pick, b: Pick) bool {
            return a.theta < b.theta;
        }
    }.lessThan);

    var E = try Vector(T).init(nstate, gpa);
    errdefer E.deinit(gpa);

    var C_ci = try Matrix(T).initZero(ndet, nstate, gpa);

    for (picks.items[0..nstate], 0..) |p, s| {
        const b = blocks[p.block];

        E.ptr(s).* = b.E.at(p.root) + VN;

        for (b.members, 0..) |m, i| C_ci.set(m, s, b.X.at(p.root, i));
    }

    return .{ E, C_ci };
}

/// Finds the lowest roots of the block of determinants members, by Davidson from the guess or densely if small, with penalty-free energies.
fn solveBlock(comptime T: type, io: ?std.Io, dets: anytype, members: []const usize, kernel: anytype, solver: CiSolver(T), block_number: ?usize, gpa: Allocator) !BlockRoots(T) {
    const nroot, const dav = .{ @min(solver.nstate, members.len), solver.davidson.? };

    const start = try gpa.alloc(T, if (solver.guess) |G| @min(G.ncol(), solver.nstate) * members.len else 0);
    defer gpa.free(start);

    const nstart = if (solver.guess) |G| projectGuess(T, start, G, members) else 0;

    const sub = try gpa.alloc([]const usize, members.len);
    defer gpa.free(sub);

    for (sub, members) |*s, m| s.* = dets[m];

    var space = try DeterminantSpace.init(sub, gpa);
    defer space.deinit(gpa);

    const dense, const seed = .{ nroot * dav.subspace >= sub.len, start[0 .. nstart * sub.len] };

    var label_buf: [48]u8 = undefined;
    const log: ?DavidsonLog = if (!dense and io != null) .{
        .io = io.?,
        .label = if (block_number) |b| try std.fmt.bufPrint(&label_buf, "CI BLOCK {d}", .{b}) else "FULL CI HAMILTONIAN",
    } else null;

    const roots = if (dense) denseRoots(T, space, kernel, nroot, gpa) else davidsonRoots(T, log, space, kernel, nroot, dav, seed, gpa);

    var theta, var X = try roots;

    errdefer {
        theta.deinit(gpa);
        X.deinit(gpa);
    }

    const E = try penaltyFreeEnergies(T, space, kernel, theta, X, gpa);

    return .{ .members = members, .theta = theta, .E = E, .X = X };
}

/// Collects the block roots with penalized eigenvalue at most window as columns over all determinants, spanning every competing sector.
fn windowGuess(comptime T: type, blocks: []const BlockRoots(T), ndet: usize, window: T, gpa: Allocator) !Matrix(T) {
    var count: usize = 0;

    for (blocks) |b| for (b.theta.data) |t| {
        count += @intFromBool(t <= window);
    };

    var G = try Matrix(T).initZero(ndet, count, gpa);

    var col: usize = 0;

    for (blocks) |b| for (0..b.theta.length()) |k| if (b.theta.at(k) <= window) {
        for (b.members, 0..) |m, i| G.set(m, col, b.X.at(k, i));

        col += 1;
    };

    return G;
}
