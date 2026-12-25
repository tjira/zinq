//! Solves the Hartree-Fock self-consistent field equations to approximate the electronic wavefunction of a system.

const std = @import("std");

const cblas = @import("cimport.zig").cblas;
const libint = @import("cimport.zig").libint;

const Allocator = std.mem.Allocator;

const ChainOfSpheres = @import("chain_of_spheres.zig").ChainOfSpheres;
const CosxOptions = @import("chain_of_spheres.zig").Options;
const CphfSolver = @import("orbital_response.zig").CphfSolver;
const CubeWrite = @import("cube.zig").CubeWrite;
const DftPotential = @import("density_functional_theory.zig").DftPotential;
const Diis = @import("diis.zig").Diis;
const FrequencyOptions = @import("frequency_analysis.zig").Options;
const GradientOptions = @import("nuclear_derivative.zig").GradientOptions(false);
const HessianOptions = @import("nuclear_derivative.zig").HessianOptions(false);
const Integrals = @import("molecular_integrals.zig").Result;
const Matrix = @import("tensor.zig").Matrix;
const MolecularIntegralsOptions = @import("molecular_integrals.zig").Options;
const MolecularIntegralsWrite = @import("molecular_integrals.zig").Write;
const MolecularSystem = @import("molecular_system.zig").MolecularSystem;
const OptimizeOptions = @import("molecular_optimization.zig").OptimizeOptions(GradientOptions);
const RiFlags = @import("density_fitting.zig").RiFlags;
const RiWorkspace = @import("density_fitting.zig").RiWorkspace;
const System = @import("molecular_system.zig").System;
const Tensor = @import("tensor.zig").Tensor;
const Thermochemistry = @import("frequency_analysis.zig").Thermochemistry;
const Vector = @import("tensor.zig").Vector;

const resolveThreads = @import("threading.zig").resolveThreads;
const spinSquaredFromDensity = @import("spin_analysis.zig").spinSquaredFromDensity;
const contractFock = @import("two_electron_contraction.zig").contractFock;
const contractGradient = @import("two_electron_contraction.zig").contractGradient;
const copyBlock = @import("tensor.zig").copyBlock;
const dot = @import("linear_algebra.zig").dot;
const formatElapsed = @import("read_write.zig").formatElapsed;
const freeMatrices = @import("tensor.zig").freeMatrices;
const freeVectors = @import("tensor.zig").freeVectors;
const gemm = @import("linear_algebra.zig").gemm;
const getrf = @import("linear_algebra.zig").getrf;
const getrs = @import("linear_algebra.zig").getrs;
const lowdin = @import("population_analysis.zig").lowdin;
const mayer = @import("population_analysis.zig").mayer;
const molecular_integrals_runFromSystem = @import("molecular_integrals.zig").runFromSystem;
const mulliken = @import("population_analysis.zig").mulliken;
const orbitalResponse = @import("orbital_response.zig").orbitalResponse;
const printBondOrders = @import("population_analysis.zig").printBondOrders;
const printCharges = @import("population_analysis.zig").printCharges;
const printTotalSpin = @import("spin_analysis.zig").printTotalSpin;
const printf = @import("read_write.zig").printf;
const syevd = @import("linear_algebra.zig").syevd;
const sygvd = @import("linear_algebra.zig").sygvd;
const wiberg = @import("population_analysis.zig").wiberg;
const writeMatrix = @import("read_write.zig").writeMatrix;

/// Number of incremental Fock builds from the density difference after which the Fock matrix is rebuilt to purge accumulated error.
const FOCK_REBUILD_PERIOD = 20;

/// Smallest accepted overlap eigenvalue s, below which orbitals along the near-null direction amplify integral round-off as 1/s^2.
const LINEAR_DEPENDENCE = 1e-7;

/// Smallest automatic screening threshold of integral-direct Fock builds, below which double precision round-off dominates.
const SCREENING_MIN = 1e-15;

/// Largest ratio of the screening and SCF thresholds for which the neglected integrals do not prevent the SCF from converging.
const SCREENING_RATIO = 1e-3;

/// Parameters governing the self-consistent field (SCF) calculation convergence and method options.
pub const Options = struct {
    aux_basis: ?[]const u8 = null,
    basis: []const u8,
    charge: i32 = 0,
    cosx: ?CosxOptions = null,
    dft: ?DftOptions = null,
    diis: ?u32 = 8,
    frequency: ?FrequencyOptions = null,
    generalized: ?GeneralizedOptions = null,
    gradient: ?GradientOptions = null,
    guess: Guess = .sad,
    hessian: ?HessianOptions = null,
    integral_direct: ?DirectOptions = null,
    iterations: u32 = 100,
    lowdin: bool = false,
    mayer: bool = false,
    mulliken: bool = false,
    multiplicity: u32 = 1,
    nthreads: ?u32 = null,
    optimize: ?OptimizeOptions = null,
    response: ?ResponseOptions = null,
    system: System,
    threshold: f64 = 1e-8,
    wiberg: bool = false,
    write: Write = .{},
};

/// Angular and radial grid point specifications for numerical DFT integration.
const DftGridOptions = struct {
    angular: usize = 302,
    radial: usize = 50,
};

/// Integral-direct Fock construction with the Cauchy-Schwarz screening threshold for density-weighted shell quartets.
const DirectOptions = struct {
    screening: f64 = 1e-12,
};

/// Exchange-correlation functionals and integration grid settings for DFT.
const DftOptions = struct {
    correlation: ?[]const u8 = null,
    exchange: ?[]const u8 = null,
    exchange_correlation: ?[]const u8 = null,
    grid: DftGridOptions = .{},
};

/// Generalized spin orbitals, whose numbers of alpha and beta electrons follow the multiplicity in every iteration if the spin is fixed.
const GeneralizedOptions = struct {
    fix_spin: bool = true,
};

/// Convergence and iterative accelerator settings for coupled-perturbed HF response.
pub const ResponseOptions = struct {
    diis: ?u32 = 8,
    iterations: u32 = 100,
    threshold: f64 = 1e-8,
};

/// Initial guess method for the self-consistent field density matrix.
pub const Guess = enum {
    core,
    sad,
};

/// Atomic charges, bond orders, and <S^2> of a converged density, null unless requested or, for the spin, generalized.
pub fn Properties(comptime T: type) type {
    return struct {
        lowdin: ?Vector(T) = null,
        mulliken: ?Vector(T) = null,

        mayer: ?Matrix(T) = null,
        wiberg: ?Matrix(T) = null,

        spin_squared: ?T = null,

        /// Frees the calculated charges and bond orders.
        pub fn deinit(self: *@This(), gpa: Allocator) void {
            inline for (.{ "lowdin", "mulliken", "mayer", "wiberg" }) |name| if (@field(self, name)) |*M| M.deinit(gpa);
        }
    };
}

/// Output molecular orbitals, density, Fock matrix, orbital energies, and gradients from an SCF calculation.
pub fn Result(comptime T: type) type {
    return struct {
        ints: Integrals(T),

        C_mo: Matrix(T),
        e_mo: Vector(T),

        P_ao: Matrix(T),
        F_ao: Matrix(T),

        energy: []T,

        grad: []Matrix(T) = &.{},
        hess: []Matrix(T) = &.{},

        freqs: []Vector(T) = &.{},

        thermo: []Thermochemistry(T) = &.{},

        iterations: usize = 0,

        properties: Properties(T) = .{},

        dC_mo: ?Tensor(T, 3) = null,

        de_mo: ?Matrix(T) = null,

        Q_mo: ?Tensor(T, 3) = null,

        /// Frees allocated memory associated with the Hartree-Fock or DFT result structure.
        pub fn deinit(self: *@This(), gpa: Allocator) void {
            self.ints.deinit(gpa);

            self.C_mo.deinit(gpa);
            self.e_mo.deinit(gpa);

            self.P_ao.deinit(gpa);
            self.F_ao.deinit(gpa);

            gpa.free(self.energy);

            freeMatrices(T, self.grad, gpa);
            freeMatrices(T, self.hess, gpa);

            freeVectors(T, self.freqs, gpa);

            if (self.thermo.len > 0) gpa.free(self.thermo);

            self.properties.deinit(gpa);

            if (self.dC_mo) |*dC_mo| dC_mo.deinit(gpa);
            if (self.de_mo) |*de_mo| de_mo.deinit(gpa);

            if (self.Q_mo) |*Q_mo| Q_mo.deinit(gpa);
        }

        /// Returns true when the orbitals are generalized spin orbitals spanning twice the spatial basis.
        pub fn isGeneralized(self: @This()) bool {
            return self.ints.sys.nbf != self.C_mo.shape[0];
        }
    };
}

/// File paths for exporting computed SCF matrices, molecular integrals, and geometries.
const Write = struct {
    coefficients: ?[]const u8 = null,
    cube: CubeWrite = .{},
    density: ?[]const u8 = null,
    fock: ?[]const u8 = null,
    geometry: ?[]const u8 = null,
    gradient: ?[]const u8 = null,
    hessian: ?[]const u8 = null,
    integrals: MolecularIntegralsWrite = .{},
};

/// Container for reference pointers to density, Fock, and orbital matrices updated during SCF iterations.
fn ScfWorkspace(comptime T: type) type {
    return struct {
        P: *Matrix(T),
        F: *Matrix(T),
        C: *Matrix(T),
        e: *Vector(T),

        orth: *Orthogonalizer(T),

        ri: ?*RiWorkspace(T) = null,

        cosx: ?*ChainOfSpheres(T) = null,

        direct: ?*DirectFock(T) = null,
    };
}

/// Two-electron Fock contribution G[P_prev] of the last integral-direct build, updated from density differences.
fn DirectFock(comptime T: type) type {
    return struct {
        screening: f64,

        fock_G: Matrix(T),
        P_prev: Matrix(T),
        deltaP: Matrix(T),

        builds: usize = 0,

        /// Allocates the zeroed contribution, reference density, and density difference matrices for a screening threshold.
        fn init(n: usize, screening: f64, gpa: Allocator) !@This() {
            var fock_G = try Matrix(T).initZero(n, n, gpa);
            errdefer fock_G.deinit(gpa);

            var P_prev = try Matrix(T).initZero(n, n, gpa);
            errdefer P_prev.deinit(gpa);

            return .{ .fock_G = fock_G, .P_prev = P_prev, .deltaP = try Matrix(T).initZero(n, n, gpa), .screening = screening };
        }

        /// Frees the stored matrices.
        fn deinit(self: *@This(), gpa: Allocator) void {
            self.fock_G.deinit(gpa);
            self.P_prev.deinit(gpa);
            self.deltaP.deinit(gpa);
        }

        /// Adds G[P] to the Fock matrix by contracting only P - P_prev, restarting from zero every few builds to bound the round-off.
        fn addTo(self: *@This(), F: *Matrix(T), P: Matrix(T), sys: anytype, exch_factor: T, generalized: bool, nthreads: usize) void {
            if (self.builds % FOCK_REBUILD_PERIOD == 0) {
                self.fock_G.zero();
                self.P_prev.zero();
            }

            for (self.deltaP.data, P.data, self.P_prev.data) |*d, p, r| d.* = p - r;

            if (generalized) {
                sys.fockGhf(&self.fock_G, self.deltaP, exch_factor, self.screening, nthreads);
            }

            if (!generalized) {
                sys.fockRhf(&self.fock_G, self.deltaP, exch_factor, self.screening, nthreads);
            }

            self.P_prev.copyFrom(P);

            F.addScaled(self.fock_G, 1);

            self.builds += 1;
        }
    };
}

/// Canonical orthogonalizer X = U s^{-1/2} of the overlap S = U s U^T, turning FC = SCE into the standard problem (X^T F X) C' = C' E.
fn Orthogonalizer(comptime T: type) type {
    return struct {
        X: Matrix(T),
        A: Matrix(T),
        W: Matrix(T),

        /// Diagonalizes the overlap once and scales its eigenvectors by s^{-1/2}, rejecting a numerically linearly dependent basis.
        fn init(S: Matrix(T), gpa: Allocator) !@This() {
            const n = S.nrow();

            var X = try Matrix(T).init(n, n, gpa);
            errdefer X.deinit(gpa);

            var s = try Vector(T).init(n, gpa);
            defer s.deinit(gpa);

            try syevd(T, &s, &X, S);

            const s_min = if (n > 0) s.at(0) else 1;

            if (!(s_min > LINEAR_DEPENDENCE)) {
                std.log.err("BASIS SET IS LINEARLY DEPENDENT WITH SMALLEST OVERLAP EIGENVALUE {e:.3}", .{s_min});

                return error.InvalidInput;
            }

            for (0..n) |mu| for (X.rowSlice(mu), s.data) |*x, s_k| {
                x.* /= @sqrt(s_k);
            };

            var A = try Matrix(T).init(n, n, gpa);
            errdefer A.deinit(gpa);

            return .{ .X = X, .A = A, .W = try Matrix(T).init(n, n, gpa) };
        }

        /// Frees the orthogonalizer and its two work matrices.
        fn deinit(self: *@This(), gpa: Allocator) void {
            self.X.deinit(gpa);
            self.A.deinit(gpa);
            self.W.deinit(gpa);
        }

        /// Solves the Roothaan-Hall equations FC = SCE by diagonalizing X^T F X and back-transforming the eigenvectors C = X C'.
        fn diagonalize(self: *@This(), e: *Vector(T), C: *Matrix(T), F: Matrix(T)) !void {
            self.A.copyFrom(F);

            self.transform(&self.A);

            try syevd(T, e, &self.W, self.A);

            gemm(T, C, self.X, self.W, 1, 0, false, false);
        }

        /// Transforms the AO matrix M in place to the orthonormal basis, M <- X^T M X.
        fn transform(self: *@This(), M: *Matrix(T)) void {
            gemm(T, &self.W, M.*, self.X, 1, 0, false, false);

            gemm(T, M, self.X, self.W, 1, 0, true, false);
        }
    };
}

/// Evaluates the nuclear gradient of the total molecular energy from Hellmann-Feynman, two-electron, and Pulay forces.
pub fn calculateNuclearGradient(comptime T: type, ints: Integrals(T), ws: ScfWorkspace(T), generalized: bool, dft: ?*DftPotential(T), nthreads: usize, gpa: Allocator) !Matrix(T) {
    const dS = ints.dS orelse return error.MissingIntegrals;
    const dH = ints.dH orelse return error.MissingIntegrals;

    const nocc = occupiedCount(generalized, ints.sys.nel);

    var G = try ints.sys.nuclearRepulsionGradient(gpa);
    errdefer G.deinit(gpa);

    const exch_factor = fockExchangeFactor(T, generalized, dft);

    const exch_2e: T = if (ws.cosx != null) 0 else exch_factor;

    var W = try Matrix(T).init(ws.P.shape[0], ws.P.shape[0], gpa);
    defer W.deinit(gpa);

    buildEnergyWeightedDensity(T, &W, ws.C.*, ws.e.*, nocc, generalized);

    for (0..ints.sys.atoms.len) |A| for (0..3) |alpha| {
        const coord = 3 * A + alpha;

        const h_G = dot(T, ws.P.asVector(), dH.slice(coord).asVector());

        const s_G = dot(T, W.asVector(), dS.slice(coord).asVector());

        var g_G: T = 0;

        if (ints.dg) |dg| {
            g_G += contractGradient(T, dg, coord, ws.P.*, exch_2e);
        }

        G.ptr(A, alpha).* += h_G + g_G - s_G;
    };

    if (ints.dJ != null and ints.dI != null) {
        try ws.ri.?.contractGradient(&G, ints, ws.C.*, ws.P.*, exch_2e, gpa);
    }

    if (ints.dg == null and ints.dI == null) {
        if (generalized) {
            ints.sys.coulombGradientGhf(&G, ws.P.*, exch_2e, nthreads);
        }

        if (!generalized) {
            ints.sys.coulombGradientRhf(&G, ws.P.*, exch_2e, nthreads);
        }
    }

    if (ws.cosx) |cosx| try cosx.addGradient(&G, ws.P.*, ints.sys, exch_factor, gpa);

    return G;
}

/// Returns the Hartree-Fock exchange scaling K of the Fock build: 1 for spin orbitals and 1/2 for a restricted total density.
pub fn hfExchangeFactor(comptime T: type, generalized: bool) T {
    return if (generalized) 1 else 0.5;
}

/// Returns the occupation number of an occupied orbital: 1 for spin orbitals and 2 for restricted closed-shell spatial orbitals.
pub fn occupationNumber(comptime T: type, generalized: bool) T {
    return if (generalized) 1 else 2;
}

/// Returns the number of occupied spin orbitals (generalized) or doubly occupied spatial orbitals (restricted closed shell).
pub fn occupiedCount(generalized: bool, nel: usize) usize {
    std.debug.assert(generalized or nel % 2 == 0);

    return if (generalized) nel else nel / 2;
}

/// Computes the self-consistent field molecular orbitals, density matrix, and ground-state electronic energy.
pub fn solve(comptime T: type, io: std.Io, opt: Options, sys: *MolecularSystem(T), guess: ?Matrix(T), log: bool, gpa: Allocator) !Result(T) {
    const nalpha = spinOccupations(sys.nel, opt.multiplicity)[0];

    if (nalpha > sys.nbf) {
        std.log.err("BASIS SET '{s}' WITH {d} SPATIAL FUNCTIONS CANNOT HOLD {d} ALPHA ELECTRONS", .{ opt.basis, sys.nbf, nalpha });

        return error.InvalidInput;
    }

    const analytic_grad = if (opt.gradient) |g| g == .analytic else false;

    const needs_derivs = analytic_grad or opt.response != null;

    const in_core = opt.integral_direct == null and opt.aux_basis == null;

    const molopts = MolecularIntegralsOptions{
        .system = opt.system,
        .basis = opt.basis,
        .aux_basis = opt.aux_basis,
        .generalized = opt.generalized != null,
        .charge = opt.charge,
        .multiplicity = opt.multiplicity,
        .nthreads = opt.nthreads,
        .calculate = .{
            .coulomb = in_core,
            .coulomb_d1 = in_core and (opt.response != null or opt.write.integrals.coulomb_d1 != null),
            .coulomb_ri = opt.aux_basis != null,
            .coulomb_2c_d1 = opt.aux_basis != null and needs_derivs,
            .coulomb_3c = opt.aux_basis != null and needs_derivs,
            .coulomb_3c_d1 = opt.aux_basis != null and needs_derivs,
            .coulomb_ri_d1 = opt.aux_basis != null and needs_derivs and opt.write.integrals.coulomb_ri_d1 != null,
            .hamiltonian_d1 = needs_derivs,
            .kinetic_d1 = needs_derivs,
            .nuclear_d1 = needs_derivs,
            .overlap_d1 = needs_derivs,
        },
        .write = opt.write.integrals,
    };

    var ints = try molecular_integrals_runFromSystem(T, io, molopts, sys.*, log, gpa);
    errdefer ints.deinit(gpa);

    var energy = try gpa.alloc(T, 1);
    errdefer gpa.free(energy);

    var grad: []Matrix(T) = &.{};

    errdefer freeMatrices(T, grad, gpa);

    const VN = sys.nrep();

    const nocc = occupiedCount(opt.generalized != null, sys.nel);

    const nbf = if (opt.generalized != null) 2 * sys.nbf else sys.nbf;

    if (log) {
        try printf(io, "\nNUMBER OF BASIS FUNCTIONS: {d}, NUMBER OF OCCUPIED ORBITALS: {d}\n", .{ nbf, nocc });
    }

    var C = try Matrix(T).init(nbf, nbf, gpa);
    errdefer C.deinit(gpa);

    var P = try Matrix(T).initZero(nbf, nbf, gpa);
    errdefer P.deinit(gpa);

    var F = try Matrix(T).init(nbf, nbf, gpa);
    errdefer F.deinit(gpa);

    var e = try Vector(T).init(nbf, gpa);
    errdefer e.deinit(gpa);

    var orth = try Orthogonalizer(T).init(ints.S.?, gpa);
    defer orth.deinit(gpa);

    var dft: ?DftPotential(T) = null;

    if (opt.dft) |dft_opt| {
        const n_rad, const n_leb = .{ dft_opt.grid.radial, dft_opt.grid.angular };

        const funcs = .{ dft_opt.exchange, dft_opt.correlation, dft_opt.exchange_correlation };

        dft = try DftPotential(T).init(sys.*, funcs, n_rad, n_leb, opt.generalized != null, gpa);
    }

    defer if (dft) |*pot| {
        pot.deinit(gpa);
    };

    if (guess) |p| {
        P.copyFrom(p);

        if (ints.B != null) {
            try extractOrbitalsFromDensity(T, &C, &e, p, ints.S.?, &orth);
        }
    }

    if (guess == null) {
        switch (opt.guess) {
            .core => try buildCoreGuess(T, &P, &C, &e, ints, &orth, opt, gpa),
            .sad => try buildSadGuess(T, io, &P, &C, &e, ints, &orth, opt, gpa),
        }
    }

    const exch_factor = fockExchangeFactor(T, opt.generalized != null, if (dft) |*d| d else null);

    var cosx_ws: ?ChainOfSpheres(T) = null;

    if (opt.cosx) |c_opt| {
        cosx_ws = try ChainOfSpheres(T).init(sys.*, c_opt, opt.generalized != null, resolveThreads(opt.nthreads), gpa);
    }

    defer if (cosx_ws) |*w| w.deinit(gpa);

    const ri_flags = RiFlags{
        .exchange = exch_factor > 0 and opt.cosx == null,
        .generalized = opt.generalized != null,
    };

    var ri_ws = if (ints.B != null) try RiWorkspace(T).init(ints.sys.nbf, ints.B.?.shape[2], nocc, ri_flags, gpa) else null;
    defer if (ri_ws) |*w| w.deinit(gpa);

    const ws: ScfWorkspace(T) = .{
        .P = &P,
        .F = &F,
        .C = &C,
        .e = &e,

        .orth = &orth,

        .ri = if (ri_ws) |*w| w else null,

        .cosx = if (cosx_ws) |*w| w else null,
    };

    energy[0], const iterations = try scf(T, io, opt, ints, ws, if (dft) |*d| d else null, log, gpa);

    var properties = try computeElectronicProperties(T, io, opt, sys.*, P, ints.S.?, log, gpa);
    errdefer properties.deinit(gpa);

    if (log) {
        try printf(io, "\nNUCLEAR REPULSION ENERGY: {d:.14} Eh\n", .{VN});
    }

    if (log) if (dft) |*pot| {
        const names = try pot.getFunctionalNames(gpa);
        defer gpa.free(names);

        try printf(io, "\nFINAL DFT ENERGY ({s}): {d:.14} Eh\n", .{ names, energy[0] });
    };

    if (log and dft == null) {
        try printf(io, "\nFINAL HARTREE-FOCK ENERGY: {d:.14} Eh\n", .{energy[0]});
    }

    try exportMatrices(T, io, opt.write, C, P, F);

    if (analytic_grad) {
        var g0 = try calculateNuclearGradient(T, ints, ws, opt.generalized != null, if (dft) |*d| d else null, resolveThreads(opt.nthreads), gpa);
        errdefer g0.deinit(gpa);

        grad = try gpa.alloc(Matrix(T), 1);

        grad[0] = g0;
    }

    var result: Result(T) = .{
        .ints = ints,

        .P_ao = P,
        .F_ao = F,
        .e_mo = e,

        .energy = energy,

        .grad = grad,
        .hess = &.{},

        .iterations = iterations,
        .properties = properties,

        .C_mo = C,
    };

    if (opt.response) |response| {
        var solver = try CphfSolver(T).init(result, ws.cosx, response, gpa);
        defer solver.deinit(gpa);

        result.dC_mo, result.de_mo, result.Q_mo = try orbitalResponse(T, io, &solver, log, gpa);
    }

    return result;
}

/// Constructs the initial density and orbitals from the core Hamiltonian, for GHF filling N_a alpha and N_b beta spatial orbitals.
fn buildCoreGuess(comptime T: type, P: *Matrix(T), C: *Matrix(T), e: *Vector(T), ints: Integrals(T), orth: *Orthogonalizer(T), opt: Options, gpa: Allocator) !void {
    var core = opt;

    if (core.generalized) |*g| g.fix_spin = true;

    try diagonalizeFock(T, e, C, ints.H.?, ints, orth, core, gpa);

    buildDensityMatrix(T, P, C.*, occupiedCount(opt.generalized != null, ints.sys.nel), opt.generalized != null);
}

/// Constructs the one-particle reduced density matrix in the atomic basis from molecular orbital coefficients.
fn buildDensityMatrix(comptime T: type, P: *Matrix(T), C: Matrix(T), nocc: usize, generalized: bool) void {
    std.debug.assert(C.shape[0] == P.shape[0]);
    std.debug.assert(C.shape[1] == P.shape[1]);

    const n: i32, const k: i32, const factor: T = .{ @intCast(P.shape[0]), @intCast(nocc), occupationNumber(T, generalized) };

    const no: c_uint, const tr: c_uint = .{ @intCast(cblas.CblasNoTrans), @intCast(cblas.CblasTrans) };

    cblas.cblas_dgemm(cblas.CblasRowMajor, no, tr, n, n, k, factor, C.data.ptr, n, C.data.ptr, n, 0, P.data.ptr, n);
}

/// Evaluates the Pulay energy-weighted density matrix from orbital energies and molecular orbital coefficients.
fn buildEnergyWeightedDensity(comptime T: type, W: *Matrix(T), C: Matrix(T), e: Vector(T), nocc: usize, generalized: bool) void {
    @setFloatMode(.optimized);

    const factor = occupationNumber(T, generalized);

    for (0..W.nrow()) |mu| for (0..W.ncol()) |nu| {
        var sum: T = 0;

        for (0..nocc) |i| {
            sum += factor * e.at(i) * C.at(mu, i) * C.at(nu, i);
        }

        W.ptr(mu, nu).* = sum;
    };
}

/// Constructs the effective one-electron Fock matrix from core Hamiltonian, Coulomb, exchange, and DFT potentials.
fn buildFockMatrix(comptime T: type, ints: Integrals(T), ws: ScfWorkspace(T), opt: Options, dft: ?*DftPotential(T), gpa: Allocator) !void {
    const nbf = ints.H.?.shape[0];

    std.debug.assert(ws.F.shape[0] == nbf);
    std.debug.assert(ws.F.shape[1] == nbf);
    std.debug.assert(ws.P.shape[0] == nbf);
    std.debug.assert(ws.P.shape[1] == nbf);

    ws.F.copyFrom(ints.H.?);

    const exch_factor = fockExchangeFactor(T, opt.generalized != null, dft);

    if (ints.B) |B| {
        if (ws.cosx != null) {
            ws.ri.?.contractCoulomb(ws.F, B, ws.P.*);
        }

        if (ws.cosx == null) {
            ws.ri.?.contractFock(ws.F, B, ws.P.*, ws.C.*, exch_factor);
        }
    }

    if (ints.g) |g| {
        const in_core_exch = if (ws.cosx != null) 0 else exch_factor;

        contractFock(T, ws.F, g, ws.P.*, in_core_exch);
    }

    if (ws.direct) |direct| {
        direct.addTo(ws.F, ws.P.*, ints.sys, if (ws.cosx != null) 0 else exch_factor, opt.generalized != null, resolveThreads(opt.nthreads));
    }

    if (ws.cosx) |cosx| {
        cosx.contractExchange(ws.F, ws.P.*, ints.sys, exch_factor);
    }

    if (dft) |pot| {
        try pot.evaluate(ws.P.*, gpa);

        ws.F.addScaled(pot.V_xc, 1);
    }

    ws.F.symmetrize();
}

/// Constructs the initial density matrix by projecting spherically averaged atomic electron densities onto the molecular basis.
fn buildSadGuess(comptime T: type, io: std.Io, P: *Matrix(T), C: *Matrix(T), e: *Vector(T), ints: Integrals(T), orth: *Orthogonalizer(T), opt: Options, gpa: Allocator) !void {
    if (!libint.libint_soad_supported(ints.sys.ptr)) return buildCoreGuess(T, P, C, e, ints, orth, opt, gpa);

    var neutral_nel: usize = 0;

    for (ints.sys.atoms) |z| {
        neutral_nel += @intCast(z);
    }

    const min_mult: u32 = if (neutral_nel % 2 == 0) 1 else 2;

    var sys_min = MolecularSystem(T).init(io, opt.system, "builtin:sto-3g", 0, min_mult, gpa) catch {
        return buildCoreGuess(T, P, C, e, ints, orth, opt, gpa);
    };

    defer sys_min.deinit(gpa);

    @memcpy(sys_min.coors, ints.sys.coors);

    sys_min.updateCoords();

    var P_min = try Matrix(T).initZero(sys_min.nbf, sys_min.nbf, gpa);
    defer P_min.deinit(gpa);

    libint.libint_soad_density(P_min.data.ptr, sys_min.ptr);

    var S_cross = try ints.sys.overlapBetween(sys_min, false, resolveThreads(opt.nthreads), gpa);
    defer S_cross.deinit(gpa);

    var S_owned = if (opt.generalized != null) try ints.sys.oneElectron(.overlap, false, resolveThreads(opt.nthreads), gpa) else null;
    defer if (S_owned) |*S| S.deinit(gpa);

    const S_spatial = S_owned orelse ints.S.?;

    var S_copy = try S_spatial.clone(gpa);
    defer S_copy.deinit(gpa);

    const ipiv = try gpa.alloc(i32, ints.sys.nbf);
    defer gpa.free(ipiv);

    try getrf(T, &S_copy, ipiv);

    var W = try Matrix(T).init(ints.sys.nbf, sys_min.nbf, gpa);
    defer W.deinit(gpa);

    try getrs(T, &W, S_copy, ipiv, S_cross);

    for (0..ints.sys.nbf) |i| for (0..sys_min.nbf) |j| {
        W.ptr(i, j).* *= @sqrt(P_min.at(j, j));
    };

    var P_target = try Matrix(T).initZero(ints.sys.nbf, ints.sys.nbf, gpa);
    defer P_target.deinit(gpa);

    gemm(T, &P_target, W, W, 1, 0, false, true);

    var tr: T = 0;

    for (0..ints.sys.nbf) |mu| for (0..ints.sys.nbf) |nu| {
        tr += P_target.at(mu, nu) * S_spatial.at(nu, mu);
    };

    if (tr > 1e-12) {
        const scale = @as(T, @floatFromInt(ints.sys.nel)) / tr;

        P_target.muls(scale);
    }

    if (opt.generalized != null) {
        const n, const nel = .{ ints.sys.nbf, @as(T, @floatFromInt(ints.sys.nel)) };

        const counts = spinOccupations(ints.sys.nel, opt.multiplicity);

        P.zero();

        for (counts, 0..) |count, s| for (0..n) |mu| for (0..n) |nu| {
            P.ptr(s * n + mu, s * n + nu).* = @as(T, @floatFromInt(count)) / nel * P_target.at(mu, nu);
        };

        var C_sp = try Matrix(T).init(n, n, gpa);
        defer C_sp.deinit(gpa);

        var orth_sp = try Orthogonalizer(T).init(S_spatial, gpa);
        defer orth_sp.deinit(gpa);

        var e_sp = try Vector(T).init(n, gpa);
        defer e_sp.deinit(gpa);

        try extractOrbitalsFromDensity(T, &C_sp, &e_sp, P_target, S_spatial, &orth_sp);

        C.zero();

        var col: usize = 0;

        for ([2]struct { usize, usize }{ .{ 0, counts[0] }, .{ 1, counts[1] } }) |blk| {
            for (0..blk[1]) |j| {
                for (0..n) |mu| C.ptr(blk[0] * n + mu, col).* = C_sp.at(mu, j);

                e.ptr(col).* = e_sp.at(j);

                col += 1;
            }
        }

        for ([2]struct { usize, usize }{ .{ 0, counts[0] }, .{ 1, counts[1] } }) |blk| {
            for (blk[1]..n) |j| {
                for (0..n) |mu| C.ptr(blk[0] * n + mu, col).* = C_sp.at(mu, j);

                e.ptr(col).* = e_sp.at(j);

                col += 1;
            }
        }
    }

    if (opt.generalized == null) {
        P.copyFrom(P_target);

        try extractOrbitalsFromDensity(T, C, e, P.*, ints.S.?, orth);
    }
}

/// Computes the electronic energy expectation value from density, core Hamiltonian, and Fock matrices.
fn calculateElectronicEnergy(comptime T: type, ints: Integrals(T), F: Matrix(T), P: Matrix(T), dft: ?*DftPotential(T)) T {
    var energy: T = if (dft) |pot| pot.E_xc else 0;

    if (dft) |pot| for (0..P.shape[0]) |mu| for (0..P.shape[1]) |nu| {
        energy += 0.5 * P.at(mu, nu) * (ints.H.?.at(mu, nu) + F.at(mu, nu) - pot.V_xc.at(mu, nu));
    };

    if (dft == null) for (0..P.shape[0]) |mu| for (0..P.shape[1]) |nu| {
        energy += 0.5 * P.at(mu, nu) * (ints.H.?.at(mu, nu) + F.at(mu, nu));
    };

    return energy;
}

/// Computes the requested populations and bond orders and the total spin of a generalized density, printing them if log is set.
fn computeElectronicProperties(comptime T: type, io: std.Io, opt: Options, sys: MolecularSystem(T), P: Matrix(T), S: Matrix(T), log: bool, gpa: Allocator) !Properties(T) {
    const method_str = if (opt.dft != null) "DFT" else "HARTREE-FOCK";

    var props: Properties(T) = .{};
    errdefer props.deinit(gpa);

    if (opt.generalized != null) props.spin_squared = try spinSquaredFromDensity(T, P, S, gpa);

    if (opt.lowdin) props.lowdin = try lowdin(T, sys, P, S, gpa);

    if (opt.mayer) props.mayer = try mayer(T, sys, P, S, gpa);

    if (opt.mulliken) props.mulliken = try mulliken(T, sys, P, S, gpa);

    if (opt.wiberg) props.wiberg = try wiberg(T, sys, P, S, gpa);

    if (!log) return props;

    if (props.spin_squared) |s2| try printTotalSpin(T, io, s2, opt.multiplicity, method_str);

    if (props.lowdin) |charges| try printCharges(T, io, sys, charges, method_str, "LÖWDIN");

    if (props.mayer) |bo| try printBondOrders(T, io, sys, bo, method_str, "MAYER");

    if (props.mulliken) |charges| try printCharges(T, io, sys, charges, method_str, "MULLIKEN");

    if (props.wiberg) |bo| try printBondOrders(T, io, sys, bo, method_str, "WIBERG");

    return props;
}

/// Evaluates the DIIS orbital gradient error matrix representing the commutator [F, P] in the non-orthogonal AO basis.
fn computeDiisError(comptime T: type, err: *Matrix(T), FP: *Matrix(T), F: Matrix(T), P: Matrix(T), S: Matrix(T), orth: *Orthogonalizer(T)) void {
    const nbf = F.shape[0];

    std.debug.assert(F.shape[1] == nbf);
    std.debug.assert(P.shape[0] == nbf);
    std.debug.assert(P.shape[1] == nbf);
    std.debug.assert(S.shape[0] == nbf);
    std.debug.assert(S.shape[1] == nbf);

    std.debug.assert(err.shape[0] == nbf);
    std.debug.assert(err.shape[1] == nbf);

    gemm(T, FP, F, P, 1, 0, false, false);

    gemm(T, err, FP.*, S, 1, 0, false, false);

    for (0..nbf) |mu| for (mu..nbf) |nu| {
        const a, const b = .{ err.at(mu, nu), err.at(nu, mu) };

        err.ptr(mu, nu).*, err.ptr(nu, mu).* = .{ a - b, b - a };
    };

    orth.transform(err);
}

/// Solves FC = SCe, for GHF with a fixed spin in each spin block separately, placing the N_a alpha and N_b beta lowest orbitals first.
fn diagonalizeFock(comptime T: type, e: *Vector(T), C: *Matrix(T), F: Matrix(T), ints: Integrals(T), orth: *Orthogonalizer(T), opt: Options, gpa: Allocator) !void {
    if (opt.generalized == null or !opt.generalized.?.fix_spin) return try orth.diagonalize(e, C, F);

    const n = ints.sys.nbf;

    var F_s = try Matrix(T).init(n, n, gpa);
    defer F_s.deinit(gpa);

    var S_s = try Matrix(T).init(n, n, gpa);
    defer S_s.deinit(gpa);

    var C_s = try Matrix(T).init(n, n, gpa);
    defer C_s.deinit(gpa);

    var e_s = try Vector(T).init(n, gpa);
    defer e_s.deinit(gpa);

    var occupied: usize, var virtual: usize = .{ 0, ints.sys.nel };

    C.zero();

    for (spinOccupations(ints.sys.nel, opt.multiplicity), 0..) |count, s| {
        copyBlock(&F_s, F, s * n, s * n);

        copyBlock(&S_s, ints.S.?, s * n, s * n);

        try sygvd(T, &e_s, &C_s, F_s, &S_s);

        for (0..n) |k| {
            const col = if (k < count) &occupied else &virtual;

            for (0..n) |mu| C.ptr(s * n + mu, col.*).* = C_s.at(mu, k);

            e.ptr(col.*).* = e_s.at(k);

            col.* += 1;
        }
    }
}

/// Exports SCF result matrices to files if corresponding paths are provided.
fn exportMatrices(comptime T: type, io: std.Io, write: Write, C: Matrix(T), P: Matrix(T), F: Matrix(T)) !void {
    if (write.coefficients) |fname| {
        try writeMatrix(T, io, fname, C);
    }

    if (write.density) |fname| {
        try writeMatrix(T, io, fname, P);
    }

    if (write.fock) |fname| {
        try writeMatrix(T, io, fname, F);
    }
}

/// Returns the exact-exchange scaling of the Fock build: 1/2 for restricted densities and the hybrid fraction for DFT.
fn fockExchangeFactor(comptime T: type, generalized: bool, dft: anytype) T {
    const base = hfExchangeFactor(T, generalized);

    return if (dft) |pot| base * pot.a_x else base;
}

/// Extracts natural orbitals ordered by decreasing occupation from a density guess by solving SPS C = S C n in the orthonormal basis.
fn extractOrbitalsFromDensity(comptime T: type, C: *Matrix(T), e: *Vector(T), P: Matrix(T), S: Matrix(T), orth: *Orthogonalizer(T)) !void {
    const n = C.shape[0];

    gemm(T, &orth.W, P, S, 1, 0, false, false);

    gemm(T, C, S, orth.W, 1, 0, false, false);

    try orth.diagonalize(e, C, C.*);

    for (0..n / 2) |j| {
        std.mem.swap(T, e.ptr(j), e.ptr(n - 1 - j));

        for (0..n) |i| std.mem.swap(T, C.ptr(i, j), C.ptr(i, n - 1 - j));
    }
}

/// Iterates the SCF equations to convergence and returns the energy of the final density with its matching Fock matrix and orbitals.
fn scf(comptime T: type, io: std.Io, opt: Options, ints: Integrals(T), ws_in: ScfWorkspace(T), dft: ?*DftPotential(T), log: bool, gpa: Allocator) !struct { T, usize } {
    const VN = ints.sys.nrep();

    const nocc, const nbf = .{ occupiedCount(opt.generalized != null, ints.sys.nel), ws_in.P.nrow() };

    const screening_max = @max(SCREENING_MIN, SCREENING_RATIO * opt.threshold);

    var direct = if (opt.integral_direct) |d| try DirectFock(T).init(nbf, @min(d.screening, screening_max), gpa) else null;
    defer if (direct) |*d| d.deinit(gpa);

    var ws = ws_in;

    ws.direct = if (direct) |*d| d else null;

    var e_old: T = VN;
    var e_new: T = VN;

    var P_old = try Matrix(T).init(nbf, nbf, gpa);
    defer P_old.deinit(gpa);

    if (log) {
        const fmt = "\nSELF CONSISTENT FIELD\n{s:4} {s:20} {s:9} {s:9} {s:9}\n";

        try printf(io, fmt, .{ "ITER", "TOTAL ENERGY (Eh)", "|DE| (Eh)", "RMS(DP)", "TIME" });
    }

    var diis_acc: ?Diis(T) = if (opt.diis) |d| if (d > 0) Diis(T).init(d) else null else null;
    defer if (diis_acc) |*d| d.deinit(gpa);

    var e_diis = try Matrix(T).init(nbf, nbf, gpa);
    defer e_diis.deinit(gpa);

    var FP = try Matrix(T).init(nbf, nbf, gpa);
    defer FP.deinit(gpa);

    for (0..opt.iterations) |i| {
        var timer = std.Io.Timestamp.now(io, .real);

        try buildFockMatrix(T, ints, ws, opt, dft, gpa);

        e_new = calculateElectronicEnergy(T, ints, ws.F.*, ws.P.*, dft) + VN;

        if (diis_acc) |*d| if (i > 0) {
            computeDiisError(T, &e_diis, &FP, ws.F.*, ws.P.*, ints.S.?, ws.orth);

            try d.update(ws.F, e_diis, true, gpa);
        };

        try diagonalizeFock(T, ws.e, ws.C, ws.F.*, ints, ws.orth, opt, gpa);

        P_old.copyFrom(ws.P.*);

        buildDensityMatrix(T, ws.P, ws.C.*, nocc, opt.generalized != null);

        for (P_old.data, ws.P.data) |*d, p| d.* = p - d.*;

        const delta_energy, const p_rm = .{ @abs(e_new - e_old), P_old.rms() };

        if (log) {
            const diis_tag = if (diis_acc) |d| (if (d.err_hist.items.len >= 2) "DIIS" else "") else "";

            try logScfIteration(io, i + 1, e_new, if (i == 0) 0 else delta_energy, p_rm, timer.untilNow(io, .real), diis_tag);
        }

        e_old = e_new;

        if (i > 0 and delta_energy < opt.threshold and p_rm < opt.threshold) {
            if (ws.direct) |direct_fock| {
                if (direct_fock.builds % FOCK_REBUILD_PERIOD != 1) {
                    direct_fock.builds = 0;

                    continue;
                }

                direct_fock.builds = 0;
            }

            try buildFockMatrix(T, ints, ws, opt, dft, gpa);

            const e_final = calculateElectronicEnergy(T, ints, ws.F.*, ws.P.*, dft) + VN;

            if (@abs(e_final - e_old) < opt.threshold) {
                var e_check = try Vector(T).init(nbf, gpa);
                defer e_check.deinit(gpa);

                try diagonalizeFock(T, &e_check, &FP, ws.F.*, ints, ws.orth, opt, gpa);

                buildDensityMatrix(T, &e_diis, FP, nocc, opt.generalized != null);

                e_diis.addScaled(ws.P.*, -1);

                if (e_diis.rms() < opt.threshold) {
                    try canonicalizeSubspaces(T, ws.C, ws.e, ws.F.*, nocc, &FP, &e_diis, gpa);

                    return .{ e_final, i + 1 };
                }
            }
        }
    } else {
        std.log.err("SELF CONSISTENT FIELD DID NOT CONVERGE WITHIN {d} ITERATIONS", .{opt.iterations});

        return error.ScfDidNotConverge;
    }
}

/// Diagonalizes the occupied and virtual MO blocks of the Fock matrix and rotates C by the block-diagonal U, leaving the density intact.
fn canonicalizeSubspaces(comptime T: type, C: *Matrix(T), e: *Vector(T), F: Matrix(T), nocc: usize, tmp1: *Matrix(T), tmp2: *Matrix(T), gpa: Allocator) !void {
    const nbf = C.nrow();

    gemm(T, tmp1, F, C.*, 1, 0, false, false);

    gemm(T, tmp2, C.*, tmp1.*, 1, 0, true, false);

    tmp1.zero();

    for ([2][2]usize{ .{ 0, nocc }, .{ nocc, nbf - nocc } }) |block| {
        const off, const dim = block;

        if (dim == 0) continue;

        var F_sub = try Matrix(T).init(dim, dim, gpa);
        defer F_sub.deinit(gpa);

        var U_sub = try Matrix(T).init(dim, dim, gpa);
        defer U_sub.deinit(gpa);

        for (0..dim) |r| for (0..dim) |c| {
            F_sub.ptr(r, c).* = 0.5 * (tmp2.at(off + r, off + c) + tmp2.at(off + c, off + r));
        };

        var e_sub = Vector(T).fromSlice(e.data[off .. off + dim]);

        try syevd(T, &e_sub, &U_sub, F_sub);

        for (0..dim) |r| @memcpy(tmp1.rowSlice(off + r)[off .. off + dim], U_sub.rowSlice(r));
    }

    gemm(T, tmp2, C.*, tmp1.*, 1, 0, false, false);

    C.copyFrom(tmp2.*);
}

/// Prints one formatted SCF iteration summary row to the output stream.
fn logScfIteration(io: std.Io, iter: usize, energy: anytype, de: anytype, p_rm: anytype, elapsed: anytype, tag: []const u8) !void {
    const fmt = "{d:4} {d:20.14} {e:9.3} {e:9.3} {s:9} {s}\n";

    var time_buf: [32]u8 = undefined;

    try printf(io, fmt, .{ iter, energy, de, p_rm, formatElapsed(&time_buf, elapsed), tag });
}

/// Returns the alpha and beta electron counts N_a = (N + 2S) / 2 and N_b = N - N_a of the spin multiplicity 2S + 1.
fn spinOccupations(nel: usize, multiplicity: u32) [2]usize {
    const n_alpha = (nel + multiplicity - 1) / 2;

    return .{ n_alpha, nel - n_alpha };
}
