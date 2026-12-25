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
const OptimizeOptions = @import("molecular_optimization.zig").OptimizeOptions(GradientOptions);
const ScalarDual = @import("dual.zig").ScalarDual;
const SigmaKernel = @import("slater_condon.zig").SigmaKernel;
const Tensor = @import("tensor.zig").Tensor;
const Thermochemistry = @import("frequency_analysis.zig").Thermochemistry;
const Value = @import("value.zig").Value;
const Vector = @import("tensor.zig").Vector;

const ao2moOovv = @import("integral_transform.zig").ao2moOovv;
const ao2moOv3c = @import("integral_transform.zig").ao2moOv3c;
const buildFittingIntegrals = @import("density_fitting.zig").buildFittingIntegrals;
const freeMatrices = @import("tensor.zig").freeMatrices;
const freeVectors = @import("tensor.zig").freeVectors;
const gemm = @import("linear_algebra.zig").gemm;
const initMatrices = @import("tensor.zig").initMatrices;
const isDual = @import("value.zig").isDual;
const isDualMatrix = @import("value.zig").isDualMatrix;
const isDualTensor = @import("value.zig").isDualTensor;
const occupiedCount = @import("hartree_fock.zig").occupiedCount;
const primType = @import("value.zig").primType;
const printf = @import("read_write.zig").printf;
const quadraticForm = @import("slater_condon.zig").quadraticForm;
const resolveThreads = @import("threading.zig").resolveThreads;
const sigmaPrefix = @import("slater_condon.zig").sigmaPrefix;
const transformInts = @import("integral_transform.zig").transformInts;

/// Smallest admissible |E_0^(0) - E_i^(0)| (Eh) below which the perturbation series divides by a vanishing zeroth-order energy gap.
const DENOMINATOR_TOL = 1e-8;

/// Fraction of the squared coefficients of a generalized orbital in its minority spin block below which it counts as pure alpha or beta.
const SPIN_MIXING_TOL = 1e-12;

/// Parameters governing the Møller-Plesset perturbation theory calculation and its derivatives.
pub const Options = struct {
    aux_basis: ?[]const u8 = null,
    frequency: ?FrequencyOptions = null,
    gradient: ?GradientOptions = null,
    hartree_fock: HartreeFockOptions,
    hessian: ?HessianOptions = null,
    nthreads: ?u32 = null,
    optimize: ?OptimizeOptions = null,
    order: u32 = 2,
    write: Write = .{},
};

/// Holds Moller-Plesset calculation outputs: HF reference result, perturbation energies, and derivatives.
pub fn Result(comptime T: type) type {
    return struct {
        hartree_fock: HartreeFockResult(T),

        energy: []T,

        corrections: []T = &.{},

        grad: []Matrix(T) = &.{},
        hess: []Matrix(T) = &.{},

        freqs: []Vector(T) = &.{},

        thermo: []Thermochemistry(T) = &.{},

        /// Frees all allocated resources associated with the Møller-Plesset result.
        pub fn deinit(self: *@This(), gpa: Allocator) void {
            self.hartree_fock.deinit(gpa);

            gpa.free(self.energy);

            if (self.corrections.len > 0) gpa.free(self.corrections);

            freeMatrices(T, self.grad, gpa);
            freeMatrices(T, self.hess, gpa);

            freeVectors(T, self.freqs, gpa);

            if (self.thermo.len > 0) gpa.free(self.thermo);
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

/// Reference and its excitations up to the level RSPT needs, ordered by level and kept at the reference M_S if every S_z is definite.
const RsptSpace = struct {
    space: DeterminantSpace,

    offsets: []usize,

    /// Generates the excitations up to level of nel electrons in nsp spin orbitals, only S_z-conserving ones if spin labels are given.
    pub fn init(nel: usize, nsp: usize, level: usize, spin: ?[]const i8, gpa: Allocator) !RsptSpace {
        const nword = (nsp + 63) / 64;

        const count = countExcitations(nel, nsp, level, spin);

        if (count > std.math.maxInt(u32)) return spaceTooLarge(count, error.InvalidInput);

        var bits: std.ArrayList(u64) = .empty;
        defer bits.deinit(gpa);

        const words = std.math.cast(usize, count * nword) orelse return spaceTooLarge(count, error.OutOfMemory);

        bits.ensureTotalCapacityPrecise(gpa, words) catch return spaceTooLarge(count, error.OutOfMemory);

        const offsets = try gpa.alloc(usize, level + 2);
        errdefer gpa.free(offsets);

        const idx = try gpa.alloc(usize, 2 * level);
        defer gpa.free(idx);

        for (0..level + 1) |k| {
            offsets[k] = bits.items.len / nword;

            try appendExcitations(&bits, .{ nel, nsp }, idx[0..k], idx[level..][0..k], spin, gpa);
        }

        offsets[level + 1] = bits.items.len / nword;

        std.debug.assert(bits.items.len == words);

        const owned = try bits.toOwnedSlice(gpa);
        errdefer gpa.free(owned);

        const beta = if (spin != null) try gpa.alloc(u64, nword) else null;
        errdefer if (beta) |b| gpa.free(b);

        if (spin) |sz| {
            @memset(beta.?, 0);

            for (sz, 0..) |s_p, p| if (s_p < 0) {
                beta.?[p / 64] |= @as(u64, 1) << @intCast(p % 64);
            };
        }

        const space = DeterminantSpace.initBits(owned, nword, beta, gpa) catch return spaceTooLarge(count, error.OutOfMemory);

        return .{ .space = space, .offsets = offsets };
    }

    /// Builds the space of an RSPT order from the Hartree-Fock orbitals, filtered by M_S unless an orbital or its derivative mixes spin.
    pub fn fromReference(comptime T: type, io: ?std.Io, order: usize, hfres: HartreeFockResult(T), gpa: Allocator) !RsptSpace {
        const gen = hfres.isGeneralized();

        const nocc = occupiedCount(gen, hfres.ints.sys.nel);

        const nsp, const nel = if (gen) .{ hfres.C_mo.ncol(), nocc } else .{ 2 * hfres.C_mo.ncol(), 2 * nocc };

        const spin = try spinLabels(T, hfres.C_mo, hfres.dC_mo, hfres.Q_mo, gen, gpa);
        defer if (spin) |sz| gpa.free(sz);

        var rspt = try init(nel, nsp, @min(2 * (order / 2), @min(nel, nsp - nel)), spin, gpa);
        errdefer rspt.deinit(gpa);

        const out = io orelse return rspt;

        const sz = spin orelse {
            try printf(out, "\nRSPT SPACE OF {d} DETERMINANTS SPANS ALL SPIN-ORBITAL EXCITATIONS\n", .{rspt.space.len()});

            return rspt;
        };

        var ms: i64 = 0;

        for (sz[0..nel]) |s_p| ms += s_p;

        const fmt = "\nRSPT SPACE OF {d} DETERMINANTS CONSERVES M_S {d:.1} OF THE REFERENCE\n";

        try printf(out, fmt, .{ rspt.space.len(), @as(f64, @floatFromInt(ms)) / 2 });

        return rspt;
    }

    /// Frees the determinant space and the level offsets.
    pub fn deinit(self: *RsptSpace, gpa: Allocator) void {
        self.space.deinit(gpa);

        gpa.free(self.offsets);
    }

    /// Returns the number of determinants excited at most level times from the reference, a prefix of the space.
    pub fn rows(self: RsptSpace, level: usize) usize {
        return self.offsets[@min(level, self.offsets.len - 2) + 1];
    }
};

/// Wavefunction corrections c^(m) on the levels up to 2m and their perturbation couplings (V c^(m))_i = (H c^(m))_i - E_i^(0) c_i^(m).
fn RsptSeries(comptime Out: type) type {
    return struct {
        c: [][]Out,

        Vc: [][]Out,

        /// Allocates c^(m) on rows(2m) for m <= n and V c^(m) on rows(2m + 2) for m < n.
        fn init(rspt: RsptSpace, n: usize, gpa: Allocator) !@This() {
            const vecs = try gpa.alloc([]Out, 2 * n + 2);
            errdefer gpa.free(vecs);

            var len: usize = 0;

            for (0..n + 1) |m| len += rspt.rows(2 * m) + if (m < n) rspt.rows(2 * m + 2) else 0;

            const buf = try gpa.alloc(Out, len);

            @memset(buf, Value(Out).fromFloat(0).val);

            var off: usize = 0;

            for (0..n + 1) |m| {
                const nc, const nv = .{ rspt.rows(2 * m), if (m < n) rspt.rows(2 * m + 2) else 0 };

                vecs[m], vecs[n + 1 + m], off = .{ buf[off..][0..nc], buf[off + nc ..][0..nv], off + nc + nv };
            }

            return .{ .c = vecs[0 .. n + 1], .Vc = vecs[n + 1 ..] };
        }

        /// Frees the wavefunction and coupling vectors.
        fn deinit(self: *@This(), gpa: Allocator) void {
            var len: usize = 0;

            for (self.c, self.Vc) |c_m, Vc_m| len += c_m.len + Vc_m.len;

            gpa.free(self.c[0].ptr[0..len]);

            gpa.free(self.c.ptr[0 .. 2 * self.c.len]);
        }

        /// Builds V c^(m-1), returns E^(m) = (V c^(m-1))_0, and solves (E_0^(0) - H_0) c^(m) = V c^(m-1) - sum_j E^(j) c^(m-j).
        fn advance(self: @This(), m: usize, space: DeterminantSpace, kernel: anytype, E0: []const Value(Out), E: []Value(Out), gpa: Allocator) !Value(Out) {
            try self.couple(m - 1, space, kernel, E0, gpa);

            const E_m = Value(Out).init(self.Vc[m - 1][0]);

            for (self.c[m][1..], 1..) |*c_i, i| {
                var rhs = Value(Out).init(self.Vc[m - 1][i]).sub(E_m.mul(self.at(0, i)));

                for (1..m) |j| rhs = rhs.sub(E[j].mul(self.at(m - j, i)));

                c_i.* = rhs.div(E0[0].sub(E0[i])).val;
            }

            return E_m;
        }

        /// Returns E^(n+1) = (H c^(n))_0 from the reference row alone, since the reference amplitude of c^(n) vanishes.
        fn referenceCoupling(self: @This(), space: DeterminantSpace, kernel: anytype, gpa: Allocator) !Value(Out) {
            var s_0 = [1]Out{undefined};

            try sigmaPrefix(&s_0, self.c[self.c.len - 1], space, kernel, gpa);

            return Value(Out).init(s_0[0]);
        }

        /// Returns E^(N) = <c^(p)|V|c^(q)> - sum_(j=1)^(N-2) E^(j) sum_a <c^(a)|c^(N-j-a)> with p + q = N - 1 and the 2n + 1 range of a.
        fn wigner(self: @This(), N: usize, space: DeterminantSpace, kernel: anytype, E0: []const Value(Out), E: []Value(Out), gpa: Allocator) !Value(Out) {
            const p = (N - 1) / 2;

            const q = N - 1 - p;

            var E_N = if (p < self.c.len - 1) dot(Out, self.c[q], self.Vc[p]) else try self.coupling(p, space, kernel, E0, gpa);

            for (1..N - 1) |j| for (@max(1, p + 1 -| j)..@min(p, p + q - j) + 1) |a| {
                E_N = E_N.sub(E[j].mul(dot(Out, self.c[a], self.c[N - j - a])));
            };

            return E_N;
        }

        /// Returns <c^(m)|V|c^(m)> = c^(m)T H c^(m) - sum_i E_i^(0) (c_i^(m))^2, visiting every coupled pair of determinants once.
        fn coupling(self: @This(), m: usize, space: DeterminantSpace, kernel: anytype, E0: []const Value(Out), gpa: Allocator) !Value(Out) {
            var form = try quadraticForm(self.c[m], space, kernel, gpa);

            for (self.c[m], E0[0..self.c[m].len]) |c_i, E0_i| form = form.sub(E0_i.mul(Value(Out).init(c_i).mul(Value(Out).init(c_i))));

            return form;
        }

        /// Returns c_i^(m), zero beyond the levels up to 2m that c^(m) spans.
        fn at(self: @This(), m: usize, i: usize) Value(Out) {
            return if (i < self.c[m].len) Value(Out).init(self.c[m][i]) else Value(Out).fromFloat(0);
        }

        /// Writes (V c^(m))_i = (H c^(m))_i - E_i^(0) c_i^(m) on the levels up to 2m + 2 that V couples to c^(m).
        fn couple(self: @This(), m: usize, space: DeterminantSpace, kernel: anytype, E0: []const Value(Out), gpa: Allocator) !void {
            try sigmaPrefix(self.Vc[m], self.c[m], space, kernel, gpa);

            for (self.Vc[m][0..self.c[m].len], self.c[m], E0[0..self.c[m].len]) |*v_i, c_i, E0_i| {
                v_i.* = Value(Out).init(v_i.*).sub(E0_i.mul(Value(Out).init(c_i))).val;
            }
        }
    };
}

/// Computes the nuclear gradient of Møller-Plesset correlation energies using dual number differentiation.
pub fn calculateCorrelationGradients(comptime T: type, order: usize, hfres: HartreeFockResult(T), rspt: ?RsptSpace, gpa: Allocator) ![]Matrix(T) {
    const grads = try initMatrices(T, order + 1, hfres.ints.sys.atoms.len, 3, gpa);
    errdefer freeMatrices(T, grads, gpa);

    try calculateMpGradient(T, grads, order, hfres, rspt, gpa);

    return grads;
}

/// Computes the Møller-Plesset perturbation series for electronic correlation energy corrections.
pub fn solve(comptime T: type, io: std.Io, opt: Options, ref: HartreeFockResult(T), log: bool, gpa: Allocator) !Result(T) {
    var hfres = ref;
    errdefer hfres.deinit(gpa);

    var energy = try gpa.alloc(T, 1);
    errdefer gpa.free(energy);

    var grad: []Matrix(T) = &.{};

    errdefer freeMatrices(T, grad, gpa);

    var grads: ?[]Matrix(T) = null;

    defer if (grads) |g| freeMatrices(T, g, gpa);

    const analytic_grad = if (opt.gradient) |g| g == .analytic else false;

    var rspt = if (opt.order > 2) try RsptSpace.fromReference(T, if (log) io else null, opt.order, hfres, gpa) else null;

    defer if (rspt) |*r| r.deinit(gpa);

    if (opt.order == 2) try checkPairDenominators(T, hfres.e_mo, occupiedCount(opt.hartree_fock.generalized != null, hfres.ints.sys.nel), gpa);

    if (opt.aux_basis) |aux| {
        const nthreads = resolveThreads(opt.nthreads);

        var ref_fit = try buildFittingIntegrals(T, &hfres.ints, aux, opt.hartree_fock.aux_basis, analytic_grad, nthreads, gpa);

        ref_fit.deinit(gpa);
    }

    if (opt.gradient) |g| switch (g) {
        .analytic => {
            var g0 = try hfres.grad[0].clone(gpa);
            errdefer g0.deinit(gpa);

            const g_arr = try gpa.alloc(Matrix(T), 1);
            errdefer gpa.free(g_arr);

            grads = try calculateCorrelationGradients(T, opt.order, hfres, rspt, gpa);

            g_arr[0] = g0;

            grad = g_arr;
        },
        .numeric => {},
    };

    energy[0] = hfres.energy[0];

    const corrections = try addMpCorrections(T, io, opt, .{ hfres, rspt }, energy, .{ grad, grads }, log, gpa);

    return .{ .hartree_fock = hfres, .energy = energy, .corrections = corrections, .grad = grad, .hess = &.{} };
}

/// Evaluates canonical second-order Møller-Plesset correlation energy from two-electron integrals.
pub fn calculateCanonicalMp2Energy(comptime T: type, g: anytype, C: anytype, e: anytype, nocc: usize, gen: bool, gpa: Allocator) !if (isDual(@TypeOf(g))) ScalarDual(T) else T {
    @setFloatMode(.optimized);

    const is_dual = comptime isDualTensor(@TypeOf(g));

    const OutType = if (is_dual) ScalarDual(T) else T;

    const nvir = C.shape[1] - nocc;

    if (nvir == 0) return Value(OutType).fromFloat(0).val;

    var g_mo = try @TypeOf(g).initZero(.{ nocc, nocc, nvir, nvir }, gpa);
    defer g_mo.deinit(gpa);

    try ao2moOovv(T, &g_mo, g, C, nocc, gpa);

    var e_corr = Value(OutType).fromFloat(0);

    for (0..nocc) |i| for (0..nocc) |j| {
        e_corr = e_corr.add(pairEnergy(OutType, g_mo.slice(i).slice(j).asMatrix(), e, i, j, nocc, gen));
    };

    return e_corr.val;
}

/// Computes Møller-Plesset corrections up to order ord, beyond MP2 by RSPT in the determinant space rspt.
pub fn calculateCorrelationEnergies(comptime T: type, io: ?std.Io, ord: usize, ints: anytype, mo: anytype, rspt: ?RsptSpace, gpa: Allocator) !CorrectionSlice(T, @TypeOf(ints[1])) {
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

    var h_ms, var g_ms = try transformInts(T, .{ C, gen }, H, g, gpa);

    defer {
        h_ms.deinit(gpa);
        g_ms.deinit(gpa);
    }

    return try calculateRsptEnergies(T, OutType, io, ord, rspt.?, .{ h_ms, g_ms }, .{ e, gen }, gpa);
}

/// Evaluates the second-order Møller-Plesset correlation energy using resolution-of-the-identity density fitting.
pub fn calculateRiMp2Energy(comptime T: type, B_ao: anytype, C: anytype, e: anytype, nocc: usize, gpa: Allocator) !if (isDualTensor(@TypeOf(B_ao))) ScalarDual(T) else T {
    @setFloatMode(.optimized);

    const is_dual, const generalized = .{ comptime isDualTensor(@TypeOf(B_ao)), C.shape[0] != B_ao.shape[0] };

    const OutType = if (is_dual) ScalarDual(T) else T;

    const naux, const nvir = .{ B_ao.shape[2], C.shape[1] - nocc };

    if (nvir == 0) return Value(OutType).fromFloat(0).val;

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
        std.log.err("MP2 ENERGY DENOMINATOR {e} EH VANISHES AND THE REFERENCE REQUIRES DEGENERATE PERTURBATION THEORY", .{gap});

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
            const fmt = "RSPT ENERGY DENOMINATOR {e} EH OF DETERMINANT {d} VANISHES AND REQUIRES DEGENERATE PERTURBATION THEORY";

            std.log.err(fmt, .{ gap, i });

            return error.InvalidInput;
        }
    }
}

/// Evaluates the zeroth-order energies E_i^(0) = sum_(p in i) e_p of the determinants as sums of their occupied spin-orbital energies.
fn calculateZerothOrderEnergies(comptime OutType: type, E0: []Value(OutType), space: DeterminantSpace, e_ms: anytype, gpa: Allocator) !void {
    const occ = try gpa.alloc(usize, space.electrons());
    defer gpa.free(occ);

    for (E0, 0..) |*E0_i, i| {
        E0_i.* = Value(OutType).fromFloat(0);

        for (space.occupied(i, occ)) |p| E0_i.* = E0_i.add(Value(OutType).init(e_ms.at(p)));
    }
}

/// Adds the correlation energies and gradients of all orders to the reference and returns the energies E^(m) from m = 2 on.
fn addMpCorrections(comptime T: type, io: std.Io, opt: Options, ref: anytype, energy: []T, derivs: anytype, log: bool, gpa: Allocator) ![]T {
    const hfres, const rspt = ref;

    const grad, const grads = derivs;

    const generalized = opt.hartree_fock.generalized != null;

    const nocc = occupiedCount(generalized, hfres.ints.sys.nel);

    const mo_ctx, const H, const out: ?std.Io = .{ .{ hfres.C_mo, hfres.e_mo, nocc, generalized }, hfres.ints.H.?, if (log) io else null };

    const energies = if (hfres.ints.B) |B| blk: {
        break :blk try calculateCorrelationEnergies(T, out, opt.order, .{ H, B }, mo_ctx, rspt, gpa);
    } else try calculateCorrelationEnergies(T, out, opt.order, .{ H, hfres.ints.g.? }, mo_ctx, rspt, gpa);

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

    return try gpa.dupe(T, energies[2..]);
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

/// Solves Rayleigh-Schrödinger perturbation theory up to order in the excitation-ordered RSPT space with the canonical orbital energies e.
fn calculateRsptEnergies(comptime T: type, comptime Out: type, io: ?std.Io, order: usize, rspt: RsptSpace, ints: anytype, orbs: anytype, gpa: Allocator) ![]Out {
    const e, const gen = orbs;

    const nsp, const is_dual = .{ ints[0].nrow(), comptime isDualMatrix(@TypeOf(ints[0])) };

    var e_ms = try (if (is_dual) DualVector(T) else Vector(T)).init(nsp, gpa);
    defer e_ms.deinit(gpa);

    for (0..nsp) |p| e_ms.set(p, e.at(if (gen) p else p / 2));

    const E0 = try gpa.alloc(Value(Out), rspt.space.len());
    defer gpa.free(E0);

    try calculateZerothOrderEnergies(Out, E0, rspt.space, e_ms, gpa);

    try checkRsptDenominators(Out, E0);

    var kernel = try SigmaKernel(Out, @TypeOf(ints[0]), @TypeOf(ints[1])).init(ints[0], ints[1], null, gpa);
    defer kernel.deinit(gpa);

    return try solveRayleighSchrodinger(Out, io, rspt, kernel, E0, order, gpa);
}

/// Solves RSPT for the wavefunctions up to n = floor(order / 2) and their energies, then the higher energies by the Wigner 2n + 1 rule.
fn solveRayleighSchrodinger(comptime Out: type, io: ?std.Io, rspt: RsptSpace, kernel: anytype, E0: []const Value(Out), order: usize, gpa: Allocator) ![]Out {
    const n = order / 2;

    var series = RsptSeries(Out).init(rspt, n, gpa) catch return spaceTooLarge(rspt.space.len(), error.OutOfMemory);
    defer series.deinit(gpa);

    const E = try gpa.alloc(Value(Out), order + 1);
    defer gpa.free(E);

    E[0], series.c[0][0] = .{ E0[0], Value(Out).fromFloat(1).val };

    if (io) |out| try printf(out, "\nRSPT ORDER {s:20} {s:9}\n", .{ "CORRECTION (Eh)", "TIME" });

    for (1..order + 1) |m| {
        const timer = if (io) |out| std.Io.Timestamp.now(out, .real) else null;

        const space = rspt.space;

        E[m] = if (m <= n) try series.advance(m, space, kernel, E0, E[0..m], gpa) else if (m == n + 1)
            try series.referenceCoupling(space, kernel, gpa)
        else
            try series.wigner(m, space, kernel, E0, E[0..m], gpa);

        if (io) |out| try printf(out, "{d:10} {d:20.14} {f}\n", .{ m, primal(Out, E[m].val), timer.?.untilNow(out, .real) });
    }

    const energies = try gpa.alloc(Out, order + 1);

    for (energies, E) |*E_m, E_v| E_m.* = E_v.val;

    return energies;
}

/// Appends the determinants that excite holes.len electrons from the first nel spin orbitals and conserve S_z if spin labels are given.
fn appendExcitations(bits: *std.ArrayList(u64), dims: [2]usize, holes: []usize, parts: []usize, spin: ?[]const i8, gpa: Allocator) !void {
    const nel, const nsp = dims;

    const nword = (nsp + 63) / 64;

    if (holes.len > nel or parts.len > nsp - nel) return;

    for (holes, 0..) |*h, i| h.* = i;

    while (true) {
        for (parts, 0..) |*r, i| r.* = nel + i;

        while (true) {
            if (conservesSpin(holes, parts, spin)) {
                const det = try bits.addManyAsSlice(gpa, nword);

                @memset(det, 0);

                for (0..nel) |k| det[k / 64] |= @as(u64, 1) << @intCast(k % 64);

                for (holes) |k| det[k / 64] ^= @as(u64, 1) << @intCast(k % 64);
                for (parts) |k| det[k / 64] ^= @as(u64, 1) << @intCast(k % 64);
            }

            if (!nextCombination(parts, nsp)) break;
        }

        if (!nextCombination(holes, nel)) break;
    }
}

/// Returns true if the excitation of holes into parts leaves M_S unchanged, always if the orbitals carry no spin labels.
fn conservesSpin(holes: []const usize, parts: []const usize, spin: ?[]const i8) bool {
    const sz = spin orelse return true;

    var dms: i64 = 0;

    for (holes, parts) |h, r| dms += @as(i64, sz[r]) - sz[h];

    return dms == 0;
}

/// Returns the binomial coefficient C(n, k), the number of ways to choose k holes or particles, saturating at the u128 maximum.
fn binomial(n: usize, k: usize) u128 {
    if (k > n) return 0;

    var c: u128 = 1;

    for (0..@min(k, n - k)) |i| {
        c = (std.math.mul(u128, c, n - i) catch return std.math.maxInt(u128)) / (i + 1);
    }

    return c;
}

/// Counts the excitations up to level of nel electrons in nsp spin orbitals, with equal alpha holes and particles if spin labels are given.
fn countExcitations(nel: usize, nsp: usize, level: usize, spin: ?[]const i8) u128 {
    var count: u128 = 0;

    const sz = spin orelse {
        for (0..level + 1) |k| count +|= binomial(nel, k) *| binomial(nsp - nel, k);

        return count;
    };

    var occ_a: usize, var vir_a: usize = .{ 0, 0 };

    for (sz, 0..) |s_p, p| if (s_p > 0) {
        if (p < nel) occ_a += 1 else vir_a += 1;
    };

    const occ_b, const vir_b = .{ nel - occ_a, nsp - nel - vir_a };

    for (0..level + 1) |k| for (0..k + 1) |ka| {
        count +|= binomial(occ_a, ka) *| binomial(vir_a, ka) *| binomial(occ_b, k - ka) *| binomial(vir_b, k - ka);
    };

    return count;
}

/// Logs that the RSPT space of count determinants exceeds the u32 determinant index or the memory, and returns the matching error.
fn spaceTooLarge(count: u128, comptime err: anytype) @TypeOf(err) {
    if (err == error.InvalidInput) {
        std.log.err("RSPT SPACE OF {d} DETERMINANTS EXCEEDS THE {d} DETERMINANT INDEX LIMIT", .{ count, std.math.maxInt(u32) });
    }

    if (err != error.InvalidInput) {
        std.log.err("RSPT SPACE OF {d} DETERMINANTS EXCEEDS THE AVAILABLE MEMORY", .{count});
    }

    return err;
}

/// Returns the overlap sum_i a_i b_i of two RSPT vectors over the excitation-level prefix they share.
fn dot(comptime T: type, a: []const T, b: []const T) Value(T) {
    var sum = Value(T).fromFloat(0);

    for (a[0..@min(a.len, b.len)], b[0..@min(a.len, b.len)]) |a_i, b_i| sum = sum.add(Value(T).init(a_i).mul(Value(T).init(b_i)));

    return sum;
}

/// Advances the ascending index combination idx to the next one with entries below hi, returning false after the last one.
fn nextCombination(idx: []usize, hi: usize) bool {
    var i = idx.len;

    while (i > 0) {
        i -= 1;

        if (idx[i] + idx.len - i < hi) {
            idx[i] += 1;

            for (i + 1..idx.len) |k| idx[k] = idx[k - 1] + 1;

            return true;
        }
    }

    return false;
}

/// Returns the labels 2 m_s of the spin orbitals, or null if a generalized orbital, derivative, or degenerate rotation mixes spin.
fn spinLabels(comptime T: type, C: Matrix(T), dC: ?Tensor(T, 3), Q: ?Tensor(T, 3), gen: bool, gpa: Allocator) !?[]i8 {
    const nsp = if (gen) C.ncol() else 2 * C.ncol();

    const spin = try gpa.alloc(i8, nsp);
    errdefer gpa.free(spin);

    for (spin, 0..) |*s_p, p| s_p.* = if (p % 2 == 0) 1 else -1;

    if (!gen) return spin;

    for (spin, 0..) |*s_p, p| s_p.* = orbitalSpin(T, C, dC, p) orelse {
        gpa.free(spin);

        return null;
    };

    if (Q) |Q_mo| for (0..Q_mo.shape[0]) |coord| {
        for (0..nsp) |p| for (0..nsp) |q| if (spin[p] != spin[q]) {
            const c_qp = Q_mo.at(.{ coord, q, p });

            if (c_qp * c_qp > SPIN_MIXING_TOL) {
                gpa.free(spin);

                return null;
            }
        };
    };

    return spin;
}

/// Returns 2 m_s of generalized orbital p if its weight and that of its nuclear derivatives lie in one spin block, otherwise null.
fn orbitalSpin(comptime T: type, C: Matrix(T), dC: ?Tensor(T, 3), p: usize) ?i8 {
    const nbf = C.nrow() / 2;

    var w = [2]T{ 0, 0 };

    for (0..C.nrow()) |mu| w[mu / nbf] += C.at(mu, p) * C.at(mu, p);

    const tol = SPIN_MIXING_TOL * (w[0] + w[1]);

    const minor: usize = if (w[1] <= tol) 1 else if (w[0] <= tol) 0 else return null;

    if (dC) |d| for (0..d.shape[0]) |coord| {
        var w_d: T = 0;

        for (minor * nbf..(minor + 1) * nbf) |mu| w_d += d.at(.{ coord, mu, p }) * d.at(.{ coord, mu, p });

        if (w_d > SPIN_MIXING_TOL * (w[0] + w[1])) return null;
    };

    return if (minor == 1) 1 else -1;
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

/// Evaluates Møller-Plesset analytical nuclear gradients across perturbation orders using dual numbers.
fn calculateMpGradient(comptime T: type, grads: []Matrix(T), order: usize, hfres: HartreeFockResult(T), rspt: ?RsptSpace, gpa: Allocator) !void {
    const generalized = hfres.isGeneralized();

    const nocc, const nbf = .{ occupiedCount(generalized, hfres.ints.sys.nel), hfres.C_mo.nrow() };

    var dints = try DerivativeIntegrals(T).init(hfres.ints, gpa);
    defer dints.deinit(gpa);

    var C_rot = if (hfres.Q_mo != null) try Matrix(T).init(nbf, nbf, gpa) else null;
    defer if (C_rot) |*m| m.deinit(gpa);

    var dC_rot = if (hfres.Q_mo != null) try Matrix(T).init(nbf, nbf, gpa) else null;
    defer if (dC_rot) |*m| m.deinit(gpa);

    var e_rot = if (hfres.Q_mo != null) try Vector(T).init(nbf, gpa) else null;
    defer if (e_rot) |*v| v.deinit(gpa);

    for (0..3 * hfres.ints.sys.atoms.len) |coord| {
        var C_c, var dC_c, var e_c = .{ hfres.C_mo, hfres.dC_mo.?.slice(coord).asMatrix(), hfres.e_mo };

        if (hfres.Q_mo) |Q_mo| {
            rotateDegenerateOrbitals(T, &C_rot.?, &dC_rot.?, &e_rot.?, .{ hfres.C_mo, dC_c, hfres.e_mo }, Q_mo.slice(coord).asMatrix());

            C_c, dC_c, e_c = .{ C_rot.?, dC_rot.?, e_rot.? };
        }

        const C_d = DualMatrix(T).fromMatrices(C_c, dC_c);

        const e_d = DualVector(T).fromVectors(e_c, hfres.de_mo.?.row(coord));

        const mo = .{ C_d, e_d, nocc, generalized };

        switch (try dints.coulomb(coord, gpa)) {
            inline else => |g_d| try storeCorrelationDerivatives(T, grads, coord, order, .{ dints.hamiltonian(coord), g_d }, mo, rspt, gpa),
        }
    }
}

/// Rotates MOs, their nuclear derivatives, and diagonal orbital energies into the coordinate-adapted eigenbasis Q_c of degenerate blocks.
fn rotateDegenerateOrbitals(comptime T: type, C_rot: *Matrix(T), dC_rot: *Matrix(T), e_rot: *Vector(T), mo: struct { Matrix(T), Matrix(T), Vector(T) }, Q_c: Matrix(T)) void {
    const C, const dC, const e = mo;

    gemm(T, C_rot, C, Q_c, 1, 0, false, false);

    gemm(T, dC_rot, dC, Q_c, 1, 0, false, false);

    for (0..e.length()) |p| {
        var sum: T = 0;

        for (0..e.length()) |q| {
            const q_qp = Q_c.at(q, p);

            sum += q_qp * q_qp * e.at(q);
        }

        e_rot.ptr(p).* = sum;
    }
}

/// Writes the nuclear derivative of every MP correction from order 2 up to order into the gradient matrices at coordinate coord.
fn storeCorrelationDerivatives(comptime T: type, grads: []Matrix(T), coord: usize, order: usize, ints: anytype, mo: anytype, rspt: ?RsptSpace, gpa: Allocator) !void {
    const corr = try calculateCorrelationEnergies(T, null, order, ints, mo, rspt, gpa);
    defer gpa.free(corr);

    for (2..order + 1) |k| grads[k].ptr(coord / 3, coord % 3).* = corr[k].der;
}
