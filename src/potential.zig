//! Defines potential energy surfaces (PES) including ab initio, harmonic, Tully, vibronic, and custom models.

const std = @import("std");

const Allocator = std.mem.Allocator;

const electronic_structure = @import("electronic_structure.zig");

const CasscfOptions = @import("casscf.zig").Options;
const ConfigurationInteractionOptions = @import("configuration_interaction.zig").Options;
const Expression = @import("exprtk.zig").Expression;
const HartreeFockOptions = @import("hartree_fock.zig").Options;
const Matrix = @import("tensor.zig").Matrix;
const MolecularSystem = @import("molecular_system.zig").MolecularSystem;
const MollerPlessetOptions = @import("moller_plesset.zig").Options;
const Value = @import("value.zig").Value;

const alignPhases = @import("determinant.zig").alignPhases;
const freeDeterminants = @import("determinant.zig").freeDeterminants;
const generatePairs = @import("nuclear_derivative.zig").generatePairs;
const isDual = @import("value.zig").isDual;
const readMatrix = @import("read_write.zig").readMatrix;
const spinEigenvalue = @import("spin_analysis.zig").spinEigenvalue;
const stateSpinSquared = @import("determinant.zig").stateSpinSquared;
const stripSecondaryOptions = @import("electronic_structure.zig").stripSecondaryOptions;

const CM2EV = @import("constants.zig").CM2EV;
const EV2AU = @import("constants.zig").EV2AU;

/// Relative and absolute roundoff allowances (Eh) beyond which V_ij and V_ji make the user potential matrix non-Hermitian.
const SYMMETRY_RTOL = 1e-10;
const SYMMETRY_ATOL = 1e-14;

/// Relative asymmetry allowed between custom potential derivatives from ExprTk's finite-difference step of 1e-8.
const DERIVATIVE_RTOL = 1e-7;

/// Roundoff of ExprTk's finite-difference derivative relative to the potential value per unit dual seed.
const DERIVATIVE_VALUE_RTOL = 2e-7;

/// Relative deviation allowed between a tabulated coordinate and the coordinate of its grid index on the same axis.
const GRID_RTOL = 1e-12;

/// Deviation of <S^2> from the target S(S+1) above which an ab initio root belongs to another spin manifold and cannot drive dynamics.
const SPIN_TOLERANCE = 0.1;

/// Parameter union for potential energy surfaces supporting ab initio, harmonic, coupling, and Tully models.
pub const Options = union(enum) {
    ab_initio: AbInitioOptions,
    custom: CustomOptions,
    file: FileOptions,
    harmonic: HarmonicOptions,
    henon_heiles: HenonHeilesOptions,
    jahn_teller: JahnTellerOptions,
    lvc: LvcOptions,
    morse: MorseOptions,
    time_linear: TimeLinearOptions,
    tully_1: Tully1Options,
    tully_2: Tully2Options,
    tully_3: Tully3Options,
};

/// Electronic structure method configuration for on-the-fly ab initio potential evaluations.
pub const AbInitioOptions = union(enum) {
    casscf: CasscfOptions,
    configuration_interaction: ConfigurationInteractionOptions,
    hartree_fock: HartreeFockOptions,
    moller_plesset: MollerPlessetOptions,
};

/// Available electronic structure methods for on-the-fly potential evaluation.
pub const MethodOptions = AbInitioOptions;

/// User-defined analytical potential matrix elements and coordinate dimension.
const CustomOptions = struct {
    matrix: []const []const []const u8,
    ndim: u32,
    time_dependent: bool = false,
};

/// Grid interpolation configuration loaded from an external potential file.
const FileOptions = struct {
    ndim: u32,
    path: []const u8,
};

/// Harmonic oscillator force constants along uncoupled Cartesian coordinates.
const HarmonicOptions = struct {
    k: []const f64 = &.{1},
};

/// Quadratic and cubic coupling parameters for the Henon-Heiles potential.
const HenonHeilesOptions = struct {
    k: f64 = 1,
    l: f64 = 0.1,
};

/// Linear and quadratic vibronic coupling parameters for E x e Jahn-Teller.
const JahnTellerOptions = struct {
    g: f64 = 1,
    k: f64 = 1,
};

/// Linear vibronic coupling Hamiltonian parameters and mode frequencies.
const LvcOptions = struct {
    excitation_energies: []const f64,
    frequencies: []const f64,
    kappa: []const []const f64,
    lambda: []const []const []const f64,
};

/// Dissociation energy, width parameter, and equilibrium distance for Morse potential.
const MorseOptions = struct {
    D: f64 = 0.2,
    a: f64 = 1,
    r0: f64 = 0,
};

/// Slope and crossing time a and diabatic coupling g of the time-dependent linear curve crossing V = +-a (t - a).
const TimeLinearOptions = struct {
    a: f64 = 10,
    g: f64 = 2,
};

/// Model parameters for Tully 1 simple avoided crossing diabatic potential.
const Tully1Options = struct {
    A: f64 = 0.010,
    B: f64 = 1.600,
    C: f64 = 0.005,
    D: f64 = 1.000,
};

/// Model parameters for Tully 2 dual avoided crossing diabatic potential.
const Tully2Options = struct {
    A: f64 = 0.10,
    B: f64 = 0.28,
    C: f64 = 0.015,
    D: f64 = 0.06,
    E: f64 = 0.05,
};

/// Model parameters for Tully 3 extended coupling with reflection diabatic potential.
const Tully3Options = struct {
    A: f64 = 6.0e-4,
    B: f64 = 0.10,
    C: f64 = 0.90,
};

/// Returns a generic union representing a potential energy surface (PES) with coordinate and time evaluations.
pub fn Potential(comptime T: type) type {
    return union(enum) {
        ab_initio: AbInitio(T),
        custom: Custom(T),
        file: File(T),
        harmonic: Harmonic(T),
        henon_heiles: HenonHeiles(T),
        jahn_teller: JahnTeller(T),
        lvc: Lvc(T),
        morse: Morse(T),
        time_linear: TimeLinear(T),
        tully_1: Tully1(T),
        tully_2: Tully2(T),
        tully_3: Tully3(T),

        /// Initializes the selected potential energy surface based on configuration options.
        pub fn init(io: std.Io, options: Options, allocator: Allocator) !@This() {
            return switch (options) {
                .ab_initio => |f| .{ .ab_initio = try AbInitio(T).init(io, f, allocator) },
                .custom => |f| .{ .custom = try Custom(T).init(f.ndim, f.matrix, f.time_dependent, allocator) },
                .file => |f| .{ .file = try File(T).init(f.ndim, f.path, io, allocator) },
                .harmonic => |f| .{ .harmonic = Harmonic(T).init(f.k) },
                .henon_heiles => |f| .{ .henon_heiles = HenonHeiles(T).init(f.k, f.l) },
                .jahn_teller => |f| .{ .jahn_teller = JahnTeller(T).init(f.k, f.g) },
                .lvc => |f| .{ .lvc = try Lvc(T).init(f.frequencies, f.excitation_energies, f.kappa, f.lambda) },
                .morse => |f| .{ .morse = Morse(T).init(f.D, f.a, f.r0) },
                .time_linear => |f| .{ .time_linear = TimeLinear(T).init(f.a, f.g) },
                .tully_1 => |f| .{ .tully_1 = Tully1(T).init(f.A, f.B, f.C, f.D) },
                .tully_2 => |f| .{ .tully_2 = Tully2(T).init(f.A, f.B, f.C, f.D, f.E) },
                .tully_3 => |f| .{ .tully_3 = Tully3(T).init(f.A, f.B, f.C) },
            };
        }

        /// Deallocates memory associated with the potential energy surface representation.
        pub fn deinit(self: *@This(), allocator: Allocator) void {
            switch (self.*) {
                inline .ab_initio, .custom, .file => |*pot| pot.deinit(allocator),

                inline else => {},
            }
        }

        /// Evaluates the potential energy matrix elements at coordinates r and time t.
        pub fn evaluate(self: @This(), comptime U: type, V: []U, r: []const U, t: U) !void {
            std.debug.assert(V.len == self.nstate() * self.nstate());

            std.debug.assert(r.len == self.ndim());

            switch (self) {
                inline else => |field| try field.evaluate(U, V, r, t),
            }
        }

        /// Evaluates the potential energy matrix elements for a batch of coordinate coordinates.
        pub fn evaluateBatch(self: @This(), comptime U: type, V: *Matrix(U), r: Matrix(U), t: T) !void {
            const t_val = Value(U).fromFloat(t);

            switch (self) {
                inline else => |field| {
                    for (0..r.nrow()) |i| try field.evaluate(U, V.rowSlice(i), r.rowSlice(i), t_val.val);
                },
            }
        }

        /// Returns true if the potential has explicit time dependence.
        pub fn isTd(self: @This()) bool {
            return switch (self) {
                inline else => |field| field.isTd(),
            };
        }

        /// Returns the number of spatial dimensions of the coordinates.
        pub fn ndim(self: @This()) usize {
            return switch (self) {
                inline else => |field| field.ndim(),
            };
        }

        /// Returns the number of electronic states in the potential representation.
        pub fn nstate(self: @This()) usize {
            return switch (self) {
                inline else => |field| field.nstate(),
            };
        }
    };
}

/// Returns an ab initio potential energy surface evaluating electronic energies and nuclear gradients on the fly.
fn AbInitio(comptime T: type) type {
    return struct {
        gpa: Allocator,
        inpout: std.Io,

        options: AbInitioOptions,
        msys: MolecularSystem(T),
        spin_check: bool = false,

        Pg: std.ArrayList(?Matrix(T)) = .empty,

        C_ci: std.ArrayList(?Matrix(T)) = .empty,
        C_mo: std.ArrayList(?Matrix(T)) = .empty,

        /// Initializes the molecular system and electronic structure method configuration.
        pub fn init(io: std.Io, options: AbInitioOptions, gpa: Allocator) !@This() {
            const clean_opt = stripSecondaryOptions(options, .{ .gradient = true, .nacv = true });

            const has_grad = switch (clean_opt) {
                inline else => |opt| opt.gradient != null,
            };

            if (!has_grad) {
                std.log.err("GRADIENT CALCULATION IS MANDATORY FOR AB INITIO POTENTIAL", .{});

                return error.InvalidInput;
            }

            const params = switch (clean_opt) {
                inline else => |opt| electronic_structure.getSystemParams(opt),
            };

            const msys = try MolecularSystem(T).init(io, params.system, params.basis, params.charge, params.multiplicity, gpa);

            return .{ .options = clean_opt, .inpout = io, .msys = msys, .gpa = gpa };
        }

        /// Deallocates molecular system resources and cached density matrix.
        pub fn deinit(self: *@This(), gpa: Allocator) void {
            inline for (.{ &self.C_mo, &self.C_ci, &self.Pg }) |list| {
                for (list.items) |*c| if (c.*) |*m| m.deinit(gpa);

                list.deinit(gpa);
            }

            self.msys.deinit(gpa);
        }

        /// Throws an error as direct potential evaluation without trajectory gradients is unsupported.
        pub fn evaluate(_: @This(), comptime _: type, _: anytype, _: anytype, _: anytype) !void {
            std.log.err("DIRECT EVALUATION IS NOT SUPPORTED FOR AB INITIO POTENTIAL", .{});

            return error.InvalidInput;
        }

        /// Evaluates electronic energies, nuclear gradients, and optional nonadiabatic coupling vectors at coordinates r.
        pub fn evaluateGradient(self: *@This(), V: []T, grad: []T, nacv: ?[]T, r: []const T, active_state: ?usize, traj: usize) !void {
            @memcpy(self.msys.coors, r);

            self.msys.updateCoords();

            if (nacv) |d| {
                @memset(d, 0);

                @memset(grad, 0);
            }

            switch (self.options) {
                inline .casscf, .configuration_interaction => |opt| {
                    try self.evaluateGradientMulti(V, grad, nacv, opt, active_state, traj);
                },

                inline .hartree_fock, .moller_plesset => |opt| try self.evaluateGradientSingle(V, grad, opt, traj),
            }
        }

        /// Returns false as this potential is independent of time.
        pub fn isTd(_: @This()) bool {
            return false;
        }

        /// Returns the Cartesian coordinate dimensionality of the molecular system.
        pub fn ndim(self: @This()) usize {
            return 3 * self.msys.atoms.len;
        }

        /// Returns the number of electronic states in the ab initio calculation.
        pub fn nstate(self: @This()) usize {
            return switch (self.options) {
                .casscf => |opt| opt.nstate,
                .configuration_interaction => |opt| opt.nstate,

                inline else => 1,
            };
        }

        /// Updates potential values, gradients, and couplings for all batch trajectory coordinate rows.
        pub fn updateGradients(self: *@This(), V: *Matrix(T), grad: *Matrix(T), nacv: *Matrix(T), r: Matrix(T), states: ?[]const usize) !void {
            for (0..r.nrow()) |i| {
                const s = if (states) |st| st[i] else null;

                try self.evaluateGradient(V.rowSlice(i), grad.rowSlice(i), nacv.rowSlice(i), r.rowSlice(i), s, i);
            }
        }

        /// Updates potential value and gradient for a specific trajectory row and active electronic state.
        pub fn updateTrajectoryGradient(self: *@This(), V: *Matrix(T), grad_V: *Matrix(T), r: Matrix(T), i: usize, active_state: usize) !void {
            try self.evaluateGradient(V.rowSlice(i), grad_V.rowSlice(i), null, r.rowSlice(i), active_state, i);
        }

        /// Evaluates multi-state electronic energies, state nuclear gradients, and nonadiabatic couplings.
        fn evaluateGradientMulti(self: *@This(), V: []T, grad: []T, nacv: ?[]T, opt: anytype, active_state: ?usize, traj: usize) !void {
            var run_opt = opt;

            if (nacv == null) {
                run_opt.nacv = null;
            }

            const n = self.nstate();

            const grad_states = try self.selectGradientStates(active_state);
            defer self.gpa.free(grad_states);

            if (run_opt.gradient) |*g| switch (g.*) {
                inline else => |*opt_g| opt_g.states = grad_states,
            };

            var auto_pairs: ?[][2]u32 = null;
            defer if (auto_pairs) |p| self.gpa.free(p);

            if (run_opt.nacv) |*nacvopt| switch (nacvopt.*) {
                inline else => |*num| {
                    auto_pairs = try generatePairs(n, self.gpa);

                    num.pairs = auto_pairs;
                },
            };

            const prev: electronic_structure.InitialGuess(T) = .{
                .Pg = cachedMatrix(self.Pg, traj),

                .C_mo = cachedMatrix(self.C_mo, traj),
                .C_ci = cachedMatrix(self.C_ci, traj),
            };

            var res = try electronic_structure.runFromSystem(T, self.inpout, run_opt, &self.msys, prev, false, self.gpa);
            defer res.deinit(self.gpa);

            try self.storeCachedMatrix(&self.Pg, traj, res.hartree_fock.P_ao);

            const flipped = try self.gpa.alloc(bool, res.C_ci.ncol());
            defer self.gpa.free(flipped);

            @memset(flipped, false);

            const gen = opt.hartree_fock.generalized;

            var dets = try electronic_structure.generateDeterminants(self.msys.nel, self.msys.nbf, opt, self.gpa);

            defer freeDeterminants(&dets, self.gpa);

            const s2_target = spinEigenvalue(electronic_structure.getStateMultiplicity(opt));

            if (self.spin_check) for (0..n) |k| {
                const s2 = stateSpinSquared(T, res.C_ci, k, dets.items);

                if (@abs(s2 - s2_target) > SPIN_TOLERANCE) {
                    const fmt = "AB INITIO STATE '{d}' HAS <S^2> OF '{d:.3}' INSTEAD OF '{d:.3}' AND REQUIRES A LARGER SPIN PENALTY";

                    std.log.err(fmt, .{ k, s2, s2_target });

                    return error.InvalidInput;
                }
            };

            var C_mo = electronic_structure.getOrbitals(T, res);

            alignPhases(T, &C_mo, &res.C_ci, cachedMatrix(self.C_mo, traj), cachedMatrix(self.C_ci, traj), dets.items, gen, flipped);

            try self.storeCachedMatrix(&self.C_mo, traj, C_mo);

            try self.storeCachedMatrix(&self.C_ci, traj, res.C_ci);

            @memset(V[0 .. n * n], 0);

            for (0..n) |k| {
                V[k * n + k] = res.energy[k];
            }

            if (res.grad.len > 0) {
                if (active_state) |s| {
                    for (0..self.ndim()) |j| {
                        grad[j * n * n + s * n + s] = res.grad[0].data[j];
                    }
                }

                if (active_state == null) {
                    for (0..n) |k| for (0..self.ndim()) |j| {
                        grad[j * n * n + k * n + k] = res.grad[k].data[j];
                    };
                }
            }

            if (auto_pairs) |pairs| {
                for (pairs, 0..) |pair, idx| {
                    const p0, const p1 = .{ pair[0], pair[1] };

                    const sign: T = if (flipped[p0] != flipped[p1]) -1 else 1;

                    for (0..self.ndim()) |j| {
                        const val = sign * res.nacv[idx].data[j];

                        nacv.?[j * n * n + p0 * n + p1] = 0 + val;
                        nacv.?[j * n * n + p1 * n + p0] = 0 - val;
                    }
                }
            }
        }

        /// Evaluates electronic energy and nuclear gradients for single-reference electronic structure methods.
        fn evaluateGradientSingle(self: *@This(), V: []T, grad_V: []T, opt: anytype, traj: usize) !void {
            const prev: electronic_structure.InitialGuess(T) = .{ .Pg = cachedMatrix(self.Pg, traj) };

            var res = try electronic_structure.runFromSystem(T, self.inpout, opt, &self.msys, prev, false, self.gpa);
            defer res.deinit(self.gpa);

            try self.storeCachedMatrix(&self.Pg, traj, electronic_structure.getDensity(T, res));

            V[0] = res.energy[0];

            @memcpy(grad_V[0..self.ndim()], res.grad[0].data[0..self.ndim()]);
        }

        /// Allocates state indices targeted for nuclear gradient evaluation.
        fn selectGradientStates(self: @This(), active_state: ?usize) ![]u32 {
            if (active_state) |s| {
                const states = try self.gpa.alloc(u32, 1);

                states[0] = @intCast(s);

                return states;
            }

            const n = self.nstate();

            const states = try self.gpa.alloc(u32, n);

            for (0..n) |k| states[k] = @intCast(k);

            return states;
        }

        /// Copies M into the per-trajectory cache entry traj, growing the list and allocating the entry on first use.
        fn storeCachedMatrix(self: *@This(), list: *std.ArrayList(?Matrix(T)), traj: usize, M: Matrix(T)) !void {
            while (list.items.len <= traj) try list.append(self.gpa, null);

            if (list.items[traj] == null) list.items[traj] = try Matrix(T).init(M.nrow(), M.ncol(), self.gpa);

            @memcpy(list.items[traj].?.data, M.data);
        }

        /// Returns the cached per-trajectory matrix entry traj, or null when it was never stored.
        fn cachedMatrix(list: std.ArrayList(?Matrix(T)), traj: usize) ?Matrix(T) {
            return if (traj < list.items.len) list.items[traj] else null;
        }
    };
}

/// Returns a custom potential type parsed from analytical string expressions.
fn Custom(comptime T: type) type {
    return struct {
        expressions: []const Expression(T),

        is_td: bool,
        r_vals: []T,

        /// Parses custom potential matrix expressions for a given coordinate dimension.
        pub fn init(dim: usize, matrix: []const []const []const u8, is_td: bool, allocator: Allocator) !@This() {
            for (0..matrix.len) |i| {
                if (matrix[i].len != matrix.len) return error.NonSquareMatrix;
            }

            const exprs = try allocator.alloc(Expression(T), matrix.len * matrix.len);
            errdefer allocator.free(exprs);

            for (0..matrix.len) |i| for (0..matrix.len) |j| {
                exprs[i * matrix.len + j] = Expression(T).init(matrix[i][j], dim) catch |err| {
                    for (0..(i * matrix.len + j)) |k| {
                        exprs[k].deinit();
                    }

                    return err;
                };
            };

            errdefer for (0..matrix.len * matrix.len) |i| {
                exprs[i].deinit();
            };

            return .{ .expressions = exprs, .r_vals = try allocator.alloc(T, dim), .is_td = is_td };
        }

        /// Frees parsed expression resources and internal coordinate buffer.
        pub fn deinit(self: *@This(), allocator: Allocator) void {
            allocator.free(self.r_vals);

            for (self.expressions) |expr| {
                expr.deinit();
            }

            allocator.free(self.expressions);
        }

        /// Evaluates custom ExprTk potentials, propagating dual parts through numerical (not exact) ExprTk derivatives.
        pub fn evaluate(self: @This(), comptime U: type, V: []U, r: []const U, t: U) !void {
            if (comptime U == T) for (0..self.nstate()) |i| for (0..self.nstate()) |j| {
                V[i * self.nstate() + j] = self.expressions[i * self.nstate() + j].evaluateValue(r, t);
            };

            if (comptime isDual(U)) {
                for (0..r.len) |i| {
                    self.r_vals[i] = r[i].val;
                }

                for (0..self.nstate()) |i| for (0..self.nstate()) |j| {
                    const expr, var der: T = .{ self.expressions[i * self.nstate() + j], 0 };

                    for (0..r.len) |k| if (r[k].der != 0) {
                        der += expr.evaluateDerivative(self.r_vals, t.val, k) * r[k].der;
                    };

                    if (t.der != 0) {
                        der += expr.evaluateDerivative(self.r_vals, t.val, r.len) * t.der;
                    }

                    V[i * self.nstate() + j] = U.init(expr.evaluateValue(self.r_vals, t.val), der);
                };
            }

            if (comptime U != T and !isDual(U)) {
                @compileError("UNSUPPORTED NUMBER TYPE FOR CUSTOM POTENTIAL");
            }

            var seed_norm: T = 0;

            if (comptime isDual(U)) {
                seed_norm = @abs(t.der);

                for (r) |x| seed_norm += @abs(x.der);
            }

            try symmetrizeCustomPotential(T, U, V, self.nstate(), seed_norm);
        }

        /// Returns true if the custom potential expression explicitly depends on time.
        pub fn isTd(self: @This()) bool {
            return self.is_td;
        }

        /// Returns the spatial coordinate dimensionality of the custom potential.
        pub fn ndim(self: @This()) usize {
            return self.r_vals.len;
        }

        /// Returns the number of coupled electronic states in the custom potential matrix.
        pub fn nstate(self: @This()) usize {
            return std.math.sqrt(self.expressions.len);
        }
    };
}

/// Returns a potential type interpolated from grid data stored in a file.
fn File(comptime T: type) type {
    return struct {
        U: Matrix(T),
        ndims: usize,

        /// Largest grid dimensionality for multilinear interpolation, bounded so the 2^n corner count fits in usize.
        pub const max_ndim = @bitSizeOf(usize) - 1;

        /// Reads the potential grid data from the given file path.
        pub fn init(ndims: usize, path: []const u8, io: std.Io, gpa: Allocator) !@This() {
            if (ndims > max_ndim) {
                std.log.err("POTENTIAL FILE DIMENSION '{d}' EXCEEDS THE MAXIMUM OF '{d}' INTERPOLATION DIMENSIONS", .{ ndims, max_ndim });

                return error.InvalidInput;
            }

            var U = try readMatrix(T, io, path, gpa);
            errdefer U.deinit(gpa);

            const ncoef = if (U.ncol() > ndims) U.ncol() - ndims else 0;

            const nst, const size = .{ std.math.sqrt(ncoef), gridSize(U.nrow(), ndims) };

            if (ndims == 0 or nst == 0 or nst * nst != ncoef or size < 2 or (std.math.powi(usize, size, ndims) catch 0) != U.nrow()) {
                std.log.err("POTENTIAL FILE '{s}' IS NOT A SQUARE GRID WITH A SQUARE STATE MATRIX", .{path});

                return error.InvalidInput;
            }

            if (!isTensorProductGrid(T, U, ndims, size)) {
                std.log.err("POTENTIAL FILE '{s}' COORDINATES DO NOT FORM A FINITE STRICTLY INCREASING TENSOR-PRODUCT GRID", .{path});

                return error.InvalidInput;
            }

            for (0..U.nrow()) |i| if (asymmetricPair(T, U.rowSlice(i), nst, ndims)) |ij| {
                const fmt = "POTENTIAL FILE '{s}' HAS NONFINITE OR ASYMMETRIC ELEMENTS '({d}, {d})' AT ROW '{d}' OF THE GRID";

                std.log.err(fmt, .{ path, ij[0], ij[1], i + 1 });

                return error.InvalidInput;
            };

            return .{ .U = U, .ndims = ndims };
        }

        /// Deallocates the stored potential grid matrix.
        pub fn deinit(self: *@This(), gpa: Allocator) void {
            self.U.deinit(gpa);
        }

        /// Evaluates the potential via multilinear interpolation of grid values.
        pub fn evaluate(self: @This(), comptime U: type, V: []U, r: []const U, _: U) !void {
            if (r.len != self.ndim()) {
                std.log.err("COORDINATE DIMENSION '{d}' DOES NOT MATCH THE '{d}' POTENTIAL FILE DIMENSIONS", .{ r.len, self.ndim() });

                return error.InvalidInput;
            }

            for (0..self.nstate()) |i| for (0..self.nstate()) |j| {
                const col = i * self.nstate() + j;

                V[col] = lerp(T, U, self.U, self.ndim() + col, r);
            };
        }

        /// Returns false as the grid file potential is independent of time.
        pub fn isTd(_: @This()) bool {
            return false;
        }

        /// Returns the spatial coordinate dimensionality of the grid.
        pub fn ndim(self: @This()) usize {
            return self.ndims;
        }

        /// Returns the number of coupled electronic states in the interpolated potential.
        pub fn nstate(self: @This()) usize {
            return std.math.sqrt(self.U.ncol() - self.ndim());
        }
    };
}

/// Returns a harmonic potential energy surface type parameterized by force constants k.
fn Harmonic(comptime T: type) type {
    return struct {
        k: []const T,

        /// Initializes a harmonic potential with specified force constants.
        pub fn init(k: []const T) @This() {
            return .{ .k = k };
        }

        /// Evaluates the harmonic potential energy: V = 0.5 * sum( k_i * r_i^2 ).
        pub fn evaluate(self: @This(), comptime U: type, V: []U, r: []const U, _: U) !void {
            var sum = Value(U).fromFloat(0);

            for (0..r.len) |i| {
                sum = sum.add(Value(U).init(r[i]).mul(Value(U).init(r[i])).muls(0.5 * self.k[i]));
            }

            V[0] = sum.val;
        }

        /// Returns false as the harmonic potential is independent of time.
        pub fn isTd(_: @This()) bool {
            return false;
        }

        /// Returns the number of harmonic oscillator dimensions.
        pub fn ndim(self: @This()) usize {
            return self.k.len;
        }

        /// Returns the single ground state of the uncoupled harmonic potential.
        pub fn nstate(_: @This()) usize {
            return 1;
        }
    };
}

/// Returns a Henon-Heiles potential energy surface type parameterized by frequency and anharmonicity.
fn HenonHeiles(comptime T: type) type {
    return struct {
        k: T,
        l: T,

        /// Initializes a Henon-Heiles potential with frequency and anharmonicity parameters.
        pub fn init(k: T, l: T) @This() {
            return .{ .k = k, .l = l };
        }

        /// Evaluates the Henon-Heiles potential energy: V = 0.5 * k * (x^2 + y^2) + l * (x^2 * y - y^3 / 3).
        pub fn evaluate(self: @This(), comptime U: type, V: []U, r: []const U, _: U) !void {
            std.debug.assert(r.len == 2);

            const x = Value(U).init(r[0]);
            const y = Value(U).init(r[1]);

            const k = Value(U).fromFloat(self.k);
            const l = Value(U).fromFloat(self.l);

            const V0 = k.muls(0.5).mul(x.mul(x).add(y.mul(y)));
            const V1 = l.mul(x.mul(x).mul(y).sub(y.mul(y).mul(y).divs(3)));

            V[0] = V0.add(V1).val;
        }

        /// Returns false as this potential is independent of time.
        pub fn isTd(_: @This()) bool {
            return false;
        }

        /// Returns the two spatial coordinate dimensions of the Henon-Heiles system.
        pub fn ndim(_: @This()) usize {
            return 2;
        }

        /// Returns the single electronic state of the Henon-Heiles potential.
        pub fn nstate(_: @This()) usize {
            return 1;
        }
    };
}

/// Returns a Jahn-Teller potential energy surface type parameterized by frequency and coupling strength.
fn JahnTeller(comptime T: type) type {
    return struct {
        k: T,
        g: T,

        /// Initializes a Jahn-Teller potential with frequency and coupling strength parameters.
        pub fn init(k: T, g: T) @This() {
            return .{ .k = k, .g = g };
        }

        /// Evaluates the Jahn-Teller potential energy matrix: V = 0.5 * k * (x^2 + y^2) * I + g * [[x, y], [y, -x]].
        pub fn evaluate(self: @This(), comptime U: type, V: []U, r: []const U, _: U) !void {
            std.debug.assert(r.len == 2);

            const x = Value(U).init(r[0]);
            const y = Value(U).init(r[1]);

            const k = Value(U).fromFloat(self.k);
            const g = Value(U).fromFloat(self.g);

            const V00 = k.muls(0.5).mul(x.mul(x).add(y.mul(y))).add(g.mul(x));
            const V01 = g.mul(y);
            const V11 = k.muls(0.5).mul(x.mul(x).add(y.mul(y))).sub(g.mul(x));

            V[0] = V00.val;
            V[1] = V01.val;
            V[2] = V01.val;
            V[3] = V11.val;
        }

        /// Returns false as the Jahn-Teller potential is independent of time.
        pub fn isTd(_: @This()) bool {
            return false;
        }

        /// Returns the two degenerate normal mode coordinate dimensions.
        pub fn ndim(_: @This()) usize {
            return 2;
        }

        /// Returns the two electronic states coupled by the Jahn-Teller interaction.
        pub fn nstate(_: @This()) usize {
            return 2;
        }
    };
}

/// Returns a linear vibronic coupling (LVC) potential energy surface type parameterized in eV and cm^-1.
fn Lvc(comptime T: type) type {
    return struct {
        frequencies: []const T,
        kap: []const []const T,

        excitation_energies: []const T,
        lmb: []const []const []const T,

        /// Initializes the linear vibronic coupling potential with frequencies, excitations, and coupling constants.
        pub fn init(frequencies: []const T, exc_en: []const T, kappa: []const []const T, lambda: []const []const []const T) !@This() {
            var valid = kappa.len == exc_en.len and lambda.len == exc_en.len;

            for (kappa) |row| valid = valid and row.len == frequencies.len;

            for (lambda) |row| {
                valid = valid and row.len == exc_en.len;

                for (row) |col| valid = valid and col.len == frequencies.len;
            }

            if (!valid) {
                std.log.err("LVC KAPPA AND LAMBDA SHAPES DO NOT MATCH '{d}' STATES AND '{d}' MODES", .{ exc_en.len, frequencies.len });

                return error.InvalidInput;
            }

            return .{ .frequencies = frequencies, .excitation_energies = exc_en, .kap = kappa, .lmb = lambda };
        }

        /// Evaluates the vibronic coupling potential matrix in Hartree at dimensionless normal coordinates r.
        pub fn evaluate(self: @This(), comptime U: type, V: []U, r: []const U, _: U) !void {
            std.debug.assert(V.len == self.nstate() * self.nstate());

            var v0 = Value(U).fromFloat(0);

            for (0..self.frequencies.len) |i| {
                const q = Value(U).init(r[i]);

                v0 = v0.add(q.mul(q).muls(0.5 * self.frequencies[i] * CM2EV));
            }

            for (0..self.excitation_energies.len) |n| {
                var term = Value(U).fromFloat(self.excitation_energies[n]);

                for (0..self.frequencies.len) |i| {
                    term = term.add(Value(U).init(r[i]).muls(self.kap[n][i]));
                }

                V[n * self.nstate() + n] = v0.add(term).val;
            }

            for (0..self.excitation_energies.len) |m| for (m + 1..self.excitation_energies.len) |n| {
                var term = Value(U).fromFloat(0);

                for (0..self.frequencies.len) |i| {
                    term = term.add(Value(U).init(r[i]).muls(self.lmb[m][n][i]));
                }

                V[m * self.nstate() + n] = term.val;
                V[n * self.nstate() + m] = term.val;
            };

            for (0..V.len) |i| {
                V[i] = Value(U).init(V[i]).muls(EV2AU).val;
            }
        }

        /// Returns false as this vibronic potential has no explicit time dependence.
        pub fn isTd(_: @This()) bool {
            return false;
        }

        /// Returns the number of normal modes (nuclear degrees of freedom) in the potential.
        pub fn ndim(self: @This()) usize {
            return self.frequencies.len;
        }

        /// Returns the number of electronic states in the non-adiabatic potential representation.
        pub fn nstate(self: @This()) usize {
            return self.excitation_energies.len;
        }
    };
}

/// Returns a Morse potential energy surface type describing anharmonic bond stretching.
fn Morse(comptime T: type) type {
    return struct {
        D: T,
        a: T,

        r0: T,

        /// Initializes a Morse potential with dissociation energy D, stiffness a, and equilibrium distance r0.
        pub fn init(D: T, a: T, r0: T) @This() {
            return .{ .D = D, .a = a, .r0 = r0 };
        }

        /// Evaluates the Morse potential energy: V = D * (1 - exp(-a * (r - r0)))^2.
        pub fn evaluate(self: @This(), comptime U: type, V: []U, r: []const U, _: U) !void {
            const r0 = Value(U).init(r[0]);

            const D = Value(U).fromFloat(self.D);
            const a = Value(U).fromFloat(self.a);

            const r_eq = Value(U).fromFloat(self.r0);

            const factor = Value(U).fromFloat(1).sub(r0.sub(r_eq).mul(a).neg().exp());

            V[0] = D.mul(factor).mul(factor).val;
        }

        /// Returns false as this potential is independent of time.
        pub fn isTd(_: @This()) bool {
            return false;
        }

        /// Returns the single nuclear coordinate dimension of the Morse potential.
        pub fn ndim(_: @This()) usize {
            return 1;
        }

        /// Returns the single electronic ground state of the Morse potential.
        pub fn nstate(_: @This()) usize {
            return 1;
        }
    };
}

/// Returns a time-dependent linear two-state coupling potential.
fn TimeLinear(comptime T: type) type {
    return struct {
        a: T,
        g: T,

        /// Initializes the linear coupling potential with slope and coupling parameters.
        pub fn init(a: T, g: T) @This() {
            return .{ .a = a, .g = g };
        }

        /// Evaluates the two-state matrix with diagonal +-a (t - a), crossing at t = a with slope a, and constant coupling g.
        pub fn evaluate(self: @This(), comptime U: type, V: []U, _: []const U, t: U) !void {
            const a = Value(U).fromFloat(self.a);
            const g = Value(U).fromFloat(self.g);

            const V00 = Value(U).init(t).sub(a).mul(a);
            const V01 = g;
            const V11 = V00.neg();

            V[0] = V00.val;
            V[1] = V01.val;
            V[2] = V01.val;
            V[3] = V11.val;
        }

        /// Returns true as the linear coupling potential explicitly depends on time.
        pub fn isTd(_: @This()) bool {
            return true;
        }

        /// Returns the single nuclear coordinate dimension of the time-linear model.
        pub fn ndim(_: @This()) usize {
            return 1;
        }

        /// Returns the two coupled electronic states of the time-linear model.
        pub fn nstate(_: @This()) usize {
            return 2;
        }
    };
}

/// Returns a Tully 1 simple avoided crossing potential model type.
fn Tully1(comptime T: type) type {
    return struct {
        A: T,
        B: T,
        C: T,
        D: T,

        /// Initializes Tully 1 model parameters representing simple avoided crossing.
        pub fn init(A: T, B: T, C: T, D: T) @This() {
            return .{ .A = A, .B = B, .C = C, .D = D };
        }

        /// Evaluates the Tully simple avoided crossing two-state potential matrix.
        pub fn evaluate(self: @This(), comptime U: type, V: []U, r: []const U, _: U) !void {
            const r0 = Value(U).init(r[0]);

            const A = Value(U).fromFloat(self.A);
            const B = Value(U).fromFloat(self.B);
            const C = Value(U).fromFloat(self.C);
            const D = Value(U).fromFloat(self.D);

            const V00 = r0.abs().mul(B).neg().exp().neg().adds(1).mul(A).mul(branchSign(U, r[0]));
            const V01 = r0.mul(r0).mul(D).neg().exp().mul(C);
            const V11 = V00.neg();

            V[0] = V00.val;
            V[1] = V01.val;
            V[2] = V01.val;
            V[3] = V11.val;
        }

        /// Returns false as this potential is independent of time.
        pub fn isTd(_: @This()) bool {
            return false;
        }

        /// Returns the single nuclear coordinate dimension of the Tully 1 model.
        pub fn ndim(_: @This()) usize {
            return 1;
        }

        /// Returns the two coupled electronic states in the Tully 1 model.
        pub fn nstate(_: @This()) usize {
            return 2;
        }
    };
}

/// Returns a Tully 2 dual avoided crossing potential model type.
fn Tully2(comptime T: type) type {
    return struct {
        A: T,
        B: T,
        C: T,
        D: T,
        E: T,

        /// Initializes Tully 2 model parameters representing dual avoided crossing.
        pub fn init(A: T, B: T, C: T, D: T, E: T) @This() {
            return .{ .A = A, .B = B, .C = C, .D = D, .E = E };
        }

        /// Evaluates the Tully dual avoided crossing two-state potential matrix.
        pub fn evaluate(self: @This(), comptime U: type, V: []U, r: []const U, _: U) !void {
            const r0 = Value(U).init(r[0]);

            const A = Value(U).fromFloat(self.A);
            const B = Value(U).fromFloat(self.B);
            const C = Value(U).fromFloat(self.C);
            const D = Value(U).fromFloat(self.D);

            const E = Value(U).fromFloat(self.E);

            const V00 = Value(U).fromFloat(0);
            const V01 = r0.mul(r0).mul(D).neg().exp().mul(C);
            const V11 = r0.mul(r0).mul(B).neg().exp().mul(A).neg().add(E);

            V[0] = V00.val;
            V[1] = V01.val;
            V[2] = V01.val;
            V[3] = V11.val;
        }

        /// Returns false as this potential is independent of time.
        pub fn isTd(_: @This()) bool {
            return false;
        }

        /// Returns the single nuclear coordinate dimension of the model.
        pub fn ndim(_: @This()) usize {
            return 1;
        }

        /// Returns the number of electronic states in this model system.
        pub fn nstate(_: @This()) usize {
            return 2;
        }
    };
}

/// Returns a Tully 3 extended coupling with reflection potential model type.
fn Tully3(comptime T: type) type {
    return struct {
        A: T,
        B: T,
        C: T,

        /// Initializes Tully 3 model parameters representing extended coupling.
        pub fn init(A: T, B: T, C: T) @This() {
            return .{ .A = A, .B = B, .C = C };
        }

        /// Evaluates the Tully extended coupling two-state potential matrix.
        pub fn evaluate(self: @This(), comptime U: type, V: []U, r: []const U, _: U) !void {
            const r0 = Value(U).init(r[0]);

            const A = Value(U).fromFloat(self.A);
            const B = Value(U).fromFloat(self.B);
            const C = Value(U).fromFloat(self.C);

            const V00 = A;
            const V01 = Value(U).fromFloat(1).sub(r0.abs().mul(C).neg().exp()).mul(branchSign(U, r[0])).adds(1).mul(B);
            const V11 = A.neg();

            V[0] = V00.val;
            V[1] = V01.val;
            V[2] = V01.val;
            V[3] = V11.val;
        }

        /// Returns false as this potential is independent of time.
        pub fn isTd(_: @This()) bool {
            return false;
        }

        /// Returns the single nuclear coordinate dimension of the model.
        pub fn ndim(_: @This()) usize {
            return 1;
        }

        /// Returns the number of electronic states in this model system.
        pub fn nstate(_: @This()) usize {
            return 2;
        }
    };
}

/// Returns the first state pair (i, j) whose elements V_ij and V_ji, stored after offset, are not finite or differ beyond roundoff.
fn asymmetricPair(comptime T: type, V: []const T, nstate: usize, offset: usize) ?[2]usize {
    for (0..nstate) |i| for (i..nstate) |j| {
        const v_ij, const v_ji = .{ V[offset + i * nstate + j], V[offset + j * nstate + i] };

        if (!symmetricPair(T, v_ij, v_ji, SYMMETRY_ATOL, SYMMETRY_RTOL)) return .{ i, j };
    };

    return null;
}

/// Checks a real matrix pair for finiteness and equality within an absolute and relative allowance.
fn symmetricPair(comptime T: type, a: T, b: T, atol: T, rtol: T) bool {
    return std.math.isFinite(a) and std.math.isFinite(b) and @abs(a - b) <= atol + rtol * @max(@abs(a), @abs(b));
}

/// Checks custom derivatives and projects values and derivatives within roundoff onto a symmetric Hamiltonian.
fn symmetrizeCustomPotential(comptime T: type, comptime U: type, V: []U, nstate: usize, seed_norm: T) !void {
    for (0..nstate) |i| for (i..nstate) |j| {
        const a, const b = .{ &V[i * nstate + j], &V[j * nstate + i] };

        const av, const bv = if (comptime isDual(U)) .{ a.val, b.val } else .{ a.*, b.* };

        if (!symmetricPair(T, av, bv, SYMMETRY_ATOL, SYMMETRY_RTOL)) {
            const fmt = "CUSTOM POTENTIAL ELEMENTS '({d}, {d})' AND '({d}, {d})' ARE NOT FINITE OR NOT SYMMETRIC";

            std.log.err(fmt, .{ i, j, j, i });

            return error.InvalidInput;
        }

        if (comptime isDual(U)) {
            const value_scale = @max(@abs(av), @abs(bv));

            const atol = (SYMMETRY_ATOL + DERIVATIVE_VALUE_RTOL * value_scale) * seed_norm;

            if (!symmetricPair(T, a.der, b.der, atol, DERIVATIVE_RTOL)) {
                const fmt = "CUSTOM POTENTIAL DERIVATIVES '({d}, {d})' AND '({d}, {d})' ARE NOT FINITE OR NOT SYMMETRIC";

                std.log.err(fmt, .{ i, j, j, i });

                return error.InvalidInput;
            }
        }

        const differs = if (comptime isDual(U)) av != bv or a.der != b.der else av != bv;

        if (differs) {
            const mean = Value(U).init(a.*).muls(0.5).add(Value(U).init(b.*).muls(0.5)).val;

            a.*, b.* = .{ mean, mean };
        }
    };
}

/// Returns the constant branch sign of an odd piecewise potential, keeping the one-sided derivative finite at the origin.
fn branchSign(comptime U: type, x: U) Value(U) {
    const primal = if (comptime isDual(U)) x.val else x;

    const one: @TypeOf(primal) = 1;

    return Value(U).fromFloat(if (primal >= 0) one else -one);
}

/// Returns the number of points per axis of a hypercubic grid with npoint total points in ndim dimensions.
fn gridSize(npoint: usize, ndim: usize) usize {
    if (ndim == 0) return 0;

    return @intFromFloat(@round(std.math.pow(f64, @floatFromInt(npoint), 1 / @as(f64, @floatFromInt(ndim)))));
}

/// Returns true if coordinate k of every row is finite, equals the coordinate of its axis index, and strictly increases along axis k.
fn isTensorProductGrid(comptime T: type, U: Matrix(T), ndim: usize, size: usize) bool {
    for (0..U.nrow()) |j| for (0..ndim) |k| {
        const stride = std.math.pow(usize, size, ndim - k - 1);

        const idx = (j / stride) % size;

        const x, const x_ref = .{ U.at(j, k), U.at(idx * stride, k) };

        if (!std.math.isFinite(x) or @abs(x - x_ref) > GRID_RTOL * @max(1, @abs(x_ref))) return false;

        if (idx > 0 and !(x_ref > U.at((idx - 1) * stride, k))) return false;
    };

    return true;
}

/// Performs multilinear interpolation on a rectangular coordinate grid, bracketing each coordinate once before summing the 2^n corners.
fn lerp(comptime T: type, comptime U: type, grid: Matrix(T), column: usize, r: []const U) U {
    const nmax = File(T).max_ndim;

    std.debug.assert(column < grid.ncol() and r.len <= nmax);

    const size = gridSize(grid.nrow(), r.len);

    var lower: [nmax]usize, var stride: [nmax]usize, var wgh: [nmax]Value(U) = .{ undefined, undefined, undefined };

    for (0..r.len) |k| {
        stride[k] = std.math.pow(usize, size, r.len - k - 1);

        const r_k = if (comptime isDual(U)) r[k].val else r[k];

        var low: usize, var high: usize, var mid: usize = .{ 0, size, size / 2 };

        while (low < high) : (mid = (low + high) / 2) {
            if (grid.at(mid * stride[k], k) <= r_k) low = mid + 1 else high = mid;
        }

        lower[k] = @min(@max(low, 1), size - 1) - 1;

        const x0, const x1 = .{ grid.at(lower[k] * stride[k], k), grid.at((lower[k] + 1) * stride[k], k) };

        wgh[k] = Value(U).init(r[k]).sub(Value(U).fromFloat(x0)).muls(1 / (x1 - x0));
    }

    var result = Value(U).fromFloat(0);

    for (0..@as(usize, 1) << @as(std.math.Log2Int(usize), @intCast(r.len))) |i| {
        var w, var j: usize = .{ Value(U).fromFloat(1), 0 };

        for (0..r.len) |k| {
            const use_upper = ((i >> @as(std.math.Log2Int(usize), @intCast(r.len - k - 1))) & 1) == 1;

            const wmul = if (use_upper) wgh[k] else Value(U).fromFloat(1).sub(wgh[k]);

            w, j = .{ w.mul(wmul), j + (lower[k] + @intFromBool(use_upper)) * stride[k] };
        }

        result = result.add(w.muls(grid.at(j, column)));
    }

    return result.val;
}
