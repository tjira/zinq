//! Computes Møller-Plesset correlation energy corrections to a Hartree-Fock reference wavefunction.

const std = @import("std");

const Allocator = std.mem.Allocator;

const CubeWrite = @import("cube.zig").CubeWrite;
const DerivativeIntegrals = @import("analytic_gradient.zig").DerivativeIntegrals;
const DeterminantSpace = @import("slater_condon.zig").DeterminantSpace;
const DualMatrix = @import("dual.zig").DualMatrix;
const DualVector = @import("dual.zig").DualVector;
const FrequencyOptions = @import("frequency_analysis.zig").Options;
const GradientOptions = @import("nuclear_derivative.zig").GradientOptions(false);
const HessianOptions = @import("nuclear_derivative.zig").HessianOptions(false);
const HartreeFockOptions = @import("hartree_fock.zig").Options;
const HartreeFockResult = @import("hartree_fock.zig").Result;
const Matrix = @import("tensor.zig").Matrix;
const MolecularSystem = @import("molecular_system.zig").MolecularSystem;
const OptimizeOptions = @import("molecular_optimization.zig").OptimizeOptions(GradientOptions);
const ScalarDual = @import("dual.zig").ScalarDual;
const SigmaKernel = @import("slater_condon.zig").SigmaKernel;
const Value = @import("value.zig").Value;
const Vector = @import("tensor.zig").Vector;

const ao2moOovv = @import("integral_transform.zig").ao2moOovv;
const ao2moOv3c = @import("integral_transform.zig").ao2moOv3c;
const buildFittingIntegrals = @import("density_fitting.zig").buildFittingIntegrals;
const freeDeterminants = @import("determinant.zig").freeDeterminants;
const freeMatrices = @import("tensor.zig").freeMatrices;
const gemm = @import("linear_algebra.zig").gemm;
const generateDets = @import("determinant.zig").generateDets;
const initMatrices = @import("tensor.zig").initMatrices;
const isDual = @import("value.zig").isDual;
const isDualMatrix = @import("value.zig").isDualMatrix;
const isDualTensor = @import("value.zig").isDualTensor;
const occupiedCount = @import("hartree_fock.zig").occupiedCount;
const primType = @import("value.zig").primType;
const printf = @import("read_write.zig").printf;
const sigma = @import("slater_condon.zig").sigma;
const sigmaElement = @import("slater_condon.zig").sigmaElement;
const transformInts = @import("integral_transform.zig").transformInts;

/// Smallest admissible |E_0^(0) - E_i^(0)| (Eh) below which the perturbation series divides by a vanishing zeroth-order energy gap.
const DENOMINATOR_TOL = 1e-8;

/// Parameters governing the Møller-Plesset perturbation theory calculation and its derivatives.
pub const Options = struct {
    aux_basis: ?[]const u8 = null,
    frequency: ?FrequencyOptions = null,
    gradient: ?GradientOptions = null,
    hartree_fock: HartreeFockOptions,
    hessian: ?HessianOptions = null,
    nthreads: u32 = 1,
    optimize: ?OptimizeOptions = null,
    order: u32 = 2,
    write: Write = .{},
};

/// Holds Moller-Plesset calculation outputs: HF reference result, perturbation energies, and derivatives.
pub fn Result(comptime T: type) type {
    return struct {
        hartree_fock: HartreeFockResult(T),

        energy: []T,

        grad: []Matrix(T) = &.{},
        hess: []Matrix(T) = &.{},

        /// Frees all allocated resources associated with the Møller-Plesset result.
        pub fn deinit(self: *@This(), gpa: Allocator) void {
            self.hartree_fock.deinit(gpa);

            gpa.free(self.energy);

            freeMatrices(T, self.grad, gpa);
            freeMatrices(T, self.hess, gpa);
        }
    };
}

/// Destination paths for outputting Moller-Plesset geometries, gradients, and Hessians.
const Write = struct {
    cube: CubeWrite = .{},
    geometry: ?[]const u8 = null,
    gradient: ?[]const u8 = null,
    hessian: ?[]const u8 = null,
};

/// Computes the nuclear gradient of Møller-Plesset correlation energies using dual number differentiation.
pub fn calculateCorrelationGradients(comptime T: type, order: usize, hfres: HartreeFockResult(T), gpa: Allocator) ![]Matrix(T) {
    const grads = try initMatrices(T, order + 1, hfres.ints.sys.atoms.len, 3, gpa);
    errdefer freeMatrices(T, grads, gpa);

    try calculateMpGradient(T, grads, order, hfres, gpa);

    return grads;
}

/// Computes the Møller-Plesset perturbation series for electronic correlation energy corrections.
pub fn solve(comptime T: type, io: std.Io, opt: Options, sys: *MolecularSystem(T), ref: HartreeFockResult(T), log: bool, gpa: Allocator) !Result(T) {
    _ = sys;

    var hfres = ref;
    errdefer hfres.deinit(gpa);

    var energy = try gpa.alloc(T, 1);
    errdefer gpa.free(energy);

    var grad: []Matrix(T) = &.{};

    errdefer freeMatrices(T, grad, gpa);

    var grads: ?[]Matrix(T) = null;

    defer if (grads) |g| freeMatrices(T, g, gpa);

    const analytic_grad = if (opt.gradient) |g| g == .analytic else false;

    if (opt.order == 2) try checkPairDenominators(T, hfres.e_mo, occupiedCount(opt.hartree_fock.generalized, hfres.ints.sys.nel), gpa);

    if (opt.aux_basis) |aux| {
        var ref_fit = try buildFittingIntegrals(T, &hfres.ints, aux, opt.hartree_fock.aux_basis, analytic_grad, opt.nthreads, gpa);

        ref_fit.deinit(gpa);
    }

    if (opt.gradient) |g| switch (g) {
        .analytic => {
            var g0 = try hfres.grad[0].clone(gpa);
            errdefer g0.deinit(gpa);

            const g_arr = try gpa.alloc(Matrix(T), 1);
            errdefer gpa.free(g_arr);

            grads = try calculateCorrelationGradients(T, opt.order, hfres, gpa);

            g_arr[0] = g0;

            grad = g_arr;
        },
        .numeric => {},
    };

    energy[0] = hfres.energy[0];

    try addMpCorrections(T, io, opt, hfres, energy, grad, grads, log, gpa);

    return .{ .hartree_fock = hfres, .energy = energy, .grad = grad, .hess = &.{} };
}

/// Evaluates canonical second-order Møller-Plesset correlation energy from two-electron integrals.
pub fn calculateCanonicalMp2Energy(comptime T: type, g: anytype, C: anytype, e: anytype, nocc: usize, gen: bool, gpa: Allocator) !if (isDual(@TypeOf(g))) ScalarDual(T) else T {
    @setFloatMode(.optimized);

    const is_dual = comptime isDualTensor(@TypeOf(g));

    const OutType = if (is_dual) ScalarDual(T) else T;

    const nvir = C.shape[0] - nocc;

    var g_mo = try @TypeOf(g).initZero(.{ nocc, nocc, nvir, nvir }, gpa);
    defer g_mo.deinit(gpa);

    try ao2moOovv(T, &g_mo, g, C, nocc, gpa);

    var e_corr = Value(OutType).fromFloat(0);

    for (0..nocc) |i| for (0..nocc) |j| {
        e_corr = e_corr.add(pairEnergy(OutType, g_mo.slice(i).slice(j).asMatrix(), e, i, j, nocc, gen));
    };

    return e_corr.val;
}

/// Computes Møller-Plesset correlation energy corrections up to the requested perturbation order.
pub fn calculateCorrelationEnergies(comptime T: type, io: ?std.Io, ord: usize, ints: anytype, mo: anytype, gpa: Allocator) !CorrectionSlice(T, @TypeOf(ints[1])) {
    const H, const g = ints;

    const C, const e, const nocc, const gen = mo;

    const is_dual = comptime isDualTensor(@TypeOf(g));

    const OutType = if (is_dual) ScalarDual(T) else T;

    if (ord == 2) {
        const energies = try gpa.alloc(OutType, 3);
        errdefer gpa.free(energies);

        energies[0] = Value(OutType).fromFloat(0).val;
        energies[1] = Value(OutType).fromFloat(0).val;

        energies[2] = switch (g.shape.len) {
            4 => try calculateCanonicalMp2Energy(T, g, C, e, nocc, gen, gpa),
            3 => try calculateRiMp2Energy(T, g, C, e, nocc, gpa),
            else => @compileError("TWO-ELECTRON TENSOR MUST HAVE RANK 3 OR 4"),
        };

        return energies;
    }

    const nsp, const nel = if (gen) .{ C.shape[0], nocc } else .{ 2 * C.shape[0], 2 * nocc };

    var h_ms, var g_ms = try transformInts(T, .{ C, gen }, H, g, gpa);

    defer {
        h_ms.deinit(gpa);
        g_ms.deinit(gpa);
    }

    return try calculateRsptEnergies(T, OutType, io, ord, .{ nel, nsp, gen }, .{ h_ms, g_ms }, e, gpa);
}

/// Evaluates the second-order Møller-Plesset correlation energy using resolution-of-the-identity density fitting.
pub fn calculateRiMp2Energy(comptime T: type, B_ao: anytype, C: anytype, e: anytype, nocc: usize, gpa: Allocator) !if (isDualTensor(@TypeOf(B_ao))) ScalarDual(T) else T {
    @setFloatMode(.optimized);

    const is_dual, const generalized = .{ comptime isDualTensor(@TypeOf(B_ao)), C.shape[0] != B_ao.shape[0] };

    const OutType = if (is_dual) ScalarDual(T) else T;

    const naux, const nvir = .{ B_ao.shape[2], C.shape[1] - nocc };

    var B_mo = try @TypeOf(B_ao).initZero(.{ nocc, nvir, naux }, gpa);
    defer B_mo.deinit(gpa);

    try ao2moOv3c(T, &B_mo, B_ao, C, gpa);

    const MatType = if (is_dual) DualMatrix(T) else Matrix(T);

    var M_ij = try MatType.initZero(nvir, nvir, gpa);
    defer M_ij.deinit(gpa);

    var e_corr = Value(OutType).fromFloat(0);

    for (0..nocc) |i| for (0..nocc) |j| {
        gemm(T, &M_ij, B_mo.slice(i).asMatrix(), B_mo.slice(j).asMatrix(), 1, 0, false, true);

        e_corr = e_corr.add(pairEnergy(OutType, M_ij, e, i, j, nocc, generalized));
    };

    return e_corr.val;
}

/// Returns the slice type of the MP energy corrections, dual if the two-electron tensor G carries nuclear derivatives.
fn CorrectionSlice(comptime T: type, comptime G: type) type {
    return if (isDualTensor(G)) []ScalarDual(T) else []T;
}

/// Fails if an MP2 denominator e_i + e_j - e_a - e_b vanishes, the smallest being 2 (e_LUMO - e_HOMO) under aufbau occupation.
fn checkPairDenominators(comptime T: type, e: Vector(T), nocc: usize, gpa: Allocator) !void {
    if (nocc == 0 or nocc == e.length()) return;

    const e_homo, const e_lumo = .{ std.mem.max(T, e.data[0..nocc]), std.mem.min(T, e.data[nocc..]) };

    const gap = if (e_homo < e_lumo) 2 * (e_lumo - e_homo) else try closestPairSums(T, e, nocc, gpa);

    if (!(gap > DENOMINATOR_TOL)) {
        std.log.err("MP2 ENERGY DENOMINATOR '{e}' EH VANISHES AND THE REFERENCE REQUIRES DEGENERATE PERTURBATION THEORY", .{gap});

        return error.InvalidInput;
    }
}

/// Returns min |(e_i + e_j) - (e_a + e_b)| over occupied pairs i <= j and virtual pairs a <= b by sorting and merging both sum lists.
fn closestPairSums(comptime T: type, e: Vector(T), nocc: usize, gpa: Allocator) !T {
    const nvir = e.length() - nocc;

    const nocc_pair, const nvir_pair = .{ nocc * (nocc + 1) / 2, nvir * (nvir + 1) / 2 };

    const sums = try gpa.alloc(T, nocc_pair + nvir_pair);
    defer gpa.free(sums);

    const occ, const vir = .{ sums[0..nocc_pair], sums[nocc_pair..] };

    fillPairSums(T, occ, e.data[0..nocc]);
    fillPairSums(T, vir, e.data[nocc..]);

    std.mem.sort(T, occ, {}, std.sort.asc(T));
    std.mem.sort(T, vir, {}, std.sort.asc(T));

    var i: usize, var j: usize, var gap = .{ 0, 0, std.math.inf(T) };

    while (i < occ.len and j < vir.len) {
        gap = @min(gap, @abs(occ[i] - vir[j]));

        if (occ[i] < vir[j]) i += 1 else j += 1;
    }

    return gap;
}

/// Fails if a zeroth-order energy gap E_0^(0) - E_i^(0) of the RSPT determinant space vanishes, which would divide the amplitudes by zero.
fn checkRsptDenominators(comptime T: type, E0: []const Value(T)) !void {
    for (E0[1..], 1..) |E0_i, i| {
        const gap = @abs(primal(T, E0[0].sub(E0_i).val));

        if (!(gap > DENOMINATOR_TOL)) {
            const fmt = "RSPT ENERGY DENOMINATOR '{e}' EH OF DETERMINANT '{d}' VANISHES AND REQUIRES DEGENERATE PERTURBATION THEORY";

            std.log.err(fmt, .{ gap, i });

            return error.InvalidInput;
        }
    }
}

/// Evaluates unperturbed zeroth-order energies of Slater determinants under the unperturbed Fock Hamiltonian.
fn calculateZerothOrderEnergies(comptime OutType: type, E0: []Value(OutType), dets: []const []const usize, e_ms: anytype) void {
    for (0..dets.len) |i| {
        var sum = Value(OutType).fromFloat(0);

        for (dets[i]) |p| {
            sum = sum.add(Value(OutType).init(e_ms.at(p)));
        }

        E0[i] = sum;
    }
}

/// Evaluates Møller-Plesset correlation energies and nuclear gradients across perturbation orders.
fn addMpCorrections(comptime T: type, io: std.Io, opt: Options, hfres: HartreeFockResult(T), energy: []T, grad: []Matrix(T), grads: ?[]Matrix(T), log: bool, gpa: Allocator) !void {
    const generalized = opt.hartree_fock.generalized;

    const nocc = occupiedCount(generalized, hfres.ints.sys.nel);

    const mo_ctx, const H, const out: ?std.Io = .{ .{ hfres.C_mo, hfres.e_mo, nocc, generalized }, hfres.ints.H.?, if (log) io else null };

    const energies = if (hfres.ints.B) |B| blk: {
        break :blk try calculateCorrelationEnergies(T, out, opt.order, .{ H, B }, mo_ctx, gpa);
    } else try calculateCorrelationEnergies(T, out, opt.order, .{ H, hfres.ints.g.? }, mo_ctx, gpa);

    defer gpa.free(energies);

    for (2..opt.order + 1) |i| {
        energy[0] += energies[i];

        if (log and i == 2) {
            try printf(io, "\n", .{});
        }

        if (log) {
            try printf(io, "MP{d:02} TOTAL ENERGY: {d:.14} Eh\n", .{ i, energy[0] });
        }

        if (grads) |g| {
            for (0..grad[0].nrow()) |j| for (0..grad[0].ncol()) |k| {
                grad[0].ptr(j, k).* += g[i].at(j, k);
            };
        }
    }
}

/// Sums the MP2 energy of occupied pair ij from its virtual block <ij|ab>, using spin-orbital or restricted spin-adapted numerators.
fn pairEnergy(comptime OutType: type, block: anytype, e: anytype, i: usize, j: usize, nocc: usize, gen: bool) Value(OutType) {
    @setFloatMode(.optimized);

    const nvir, const e_ij = .{ block.nrow(), Value(OutType).init(e.at(i)).add(Value(OutType).init(e.at(j))) };

    var sum = Value(OutType).fromFloat(0);

    for (0..nvir) |a| for (0..nvir) |b| {
        const denom = e_ij.sub(Value(OutType).init(e.at(nocc + a))).sub(Value(OutType).init(e.at(nocc + b)));

        const g_ab, const g_ba = .{ Value(OutType).init(block.at(a, b)), Value(OutType).init(block.at(b, a)) };

        const num = if (gen) g_ab.sub(g_ba).mul(g_ab.sub(g_ba)).muls(0.25) else g_ab.mul(g_ab.muls(2).sub(g_ba));

        sum = sum.add(num.div(denom));
    };

    return sum;
}

/// Solves higher-order Rayleigh-Schrödinger perturbation theory in the excitations up to 2 floor(order / 2) that the energy requires.
fn calculateRsptEnergies(comptime T: type, comptime Out: type, io: ?std.Io, order: usize, occ: anytype, ints: anytype, e: anytype, gpa: Allocator) ![]Out {
    const nel, const nsp, const gen = occ;

    var excitations = try gpa.alloc(u32, @min(2 * (order / 2), @min(nel, nsp - nel)));
    defer gpa.free(excitations);

    for (0..excitations.len) |i| {
        excitations[i] = @intCast(i + 1);
    }

    var dets = try generateDets(nel, nsp, excitations, gpa);

    defer freeDeterminants(&dets, gpa);

    const is_dual = comptime isDualMatrix(@TypeOf(ints[0]));

    const VecType = if (is_dual) DualVector(T) else Vector(T);

    var e_ms = try VecType.init(nsp, gpa);
    defer e_ms.deinit(gpa);

    if (gen) for (0..nsp) |p| {
        e_ms.set(p, e.at(p));
    };

    if (!gen) for (0..nsp / 2) |p| {
        e_ms.set(2 * p + 0, e.at(p));
        e_ms.set(2 * p + 1, e.at(p));
    };

    var space = try DeterminantSpace.init(dets.items, gpa);
    defer space.deinit(gpa);

    const E0 = try gpa.alloc(Value(Out), dets.items.len);
    defer gpa.free(E0);

    calculateZerothOrderEnergies(Out, E0, dets.items, e_ms);

    try checkRsptDenominators(Out, E0);

    var kernel = try SigmaKernel(Out, @TypeOf(ints[0]), @TypeOf(ints[1])).init(ints[0], ints[1], null, gpa);
    defer kernel.deinit(gpa);

    return try solveRayleighSchrodinger(Out, io, space, kernel, E0, order, gpa);
}

/// Solves the Rayleigh-Schrödinger recursion E^(m) = (H c^(m-1))_0 - E_0^(0) c_0^(m-1), building only the reference row at the last order.
fn solveRayleighSchrodinger(comptime Out: type, io: ?std.Io, space: DeterminantSpace, kernel: anytype, E0: []const Value(Out), order: usize, gpa: Allocator) ![]Out {
    const ndet = E0.len;

    var c_dets = try gpa.alloc(Out, (order + 2) * ndet);
    defer gpa.free(c_dets);

    @memset(c_dets, Value(Out).fromFloat(0).val);

    var E = try gpa.alloc(Value(Out), order + 1);
    defer gpa.free(E);

    const s = c_dets[(order + 1) * ndet ..];

    E[0], c_dets[0] = .{ E0[0], Value(Out).fromFloat(1).val };

    if (io) |out| try printf(out, "\nRSPT ORDER {s:20} {s:9}\n", .{ "CORRECTION (Eh)", "TIME" });

    for (1..order + 1) |m| {
        const c_prev, const timer = .{ c_dets[(m - 1) * ndet ..][0..ndet], if (io) |out| std.Io.Timestamp.now(out, .real) else null };

        if (m < order) sigma(s, c_prev, space, kernel);

        const s_0 = if (m < order) Value(Out).init(s[0]) else sigmaElement(Out, c_prev, space, kernel, 0);

        E[m] = s_0.sub(E0[0].mul(Value(Out).init(c_prev[0])));

        if (io) |out| try printf(out, "{d:10} {d:20.14} {f}\n", .{ m, primal(Out, E[m].val), timer.?.untilNow(out, .real) });

        if (m < order) updateAmplitudes(Out, m, s, E0, E, c_dets);
    }

    const energies = try gpa.alloc(Out, order + 1);
    errdefer gpa.free(energies);

    for (0..order + 1) |m| {
        energies[m] = E[m].val;
    }

    return energies;
}

/// Writes the sums e_p + e_q of all orbital pairs p <= q, the occupied or virtual halves of the MP2 energy denominators.
fn fillPairSums(comptime T: type, sums: []T, e: []const T) void {
    var k: usize = 0;

    for (0..e.len) |p| for (p..e.len) |q| {
        sums[k], k = .{ e[p] + e[q], k + 1 };
    };
}

/// Returns the primal value of x, dropping the nuclear derivative if x is a dual number.
fn primal(comptime T: type, x: T) primType(T) {
    return if (comptime isDual(T)) x.val else x;
}

/// Evaluates m-th order amplitudes c_i^(m) = ((H c^(m-1))_i - E_i^(0) c_i^(m-1) - sum_j E^(j) c_i^(m-j)) / (E_0^(0) - E_i^(0)).
fn updateAmplitudes(comptime T: type, m: usize, s: []const T, E0: []const Value(T), E: []const Value(T), c_dets: []T) void {
    const ndet = E0.len;

    for (1..ndet) |i| {
        var e_psi = Value(T).fromFloat(0);

        const h0_psi = E0[i].mul(Value(T).init(c_dets[(m - 1) * ndet + i]));

        for (1..m + 1) |j| {
            e_psi = e_psi.add(E[j].mul(Value(T).init(c_dets[(m - j) * ndet + i])));
        }

        c_dets[m * ndet + i] = Value(T).init(s[i]).sub(h0_psi).sub(e_psi).div(E0[0].sub(E0[i])).val;
    }
}

/// Evaluates Møller-Plesset analytical nuclear gradients across perturbation orders using dual numbers.
fn calculateMpGradient(comptime T: type, grads: []Matrix(T), order: usize, hfres: HartreeFockResult(T), gpa: Allocator) !void {
    const generalized = hfres.isGeneralized();

    const nocc = occupiedCount(generalized, hfres.ints.sys.nel);

    var dints = try DerivativeIntegrals(T).init(hfres.ints, gpa);
    defer dints.deinit(gpa);

    for (0..3 * hfres.ints.sys.atoms.len) |coord| {
        const C_d = DualMatrix(T).fromMatrices(hfres.C_mo, hfres.dC_mo.?.slice(coord).asMatrix());

        const e_d = DualVector(T).fromVectors(hfres.e_mo, hfres.de_mo.?.row(coord));

        const mo = .{ C_d, e_d, nocc, generalized };

        switch (try dints.coulomb(coord, gpa)) {
            inline else => |g_d| try storeCorrelationDerivatives(T, grads, coord, order, .{ dints.hamiltonian(coord), g_d }, mo, gpa),
        }
    }
}

/// Writes the nuclear derivative of every MP correction from order 2 up to order into the gradient matrices at coordinate coord.
fn storeCorrelationDerivatives(comptime T: type, grads: []Matrix(T), coord: usize, order: usize, ints: anytype, mo: anytype, gpa: Allocator) !void {
    const corr = try calculateCorrelationEnergies(T, null, order, ints, mo, gpa);
    defer gpa.free(corr);

    for (2..order + 1) |k| grads[k].ptr(coord / 3, coord % 3).* = corr[k].der;
}
