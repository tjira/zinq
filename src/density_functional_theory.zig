//! Implements DFT numerical integration grids and exchange-correlation potential evaluation.

const std = @import("std");

const libxc = @import("cimport.zig").libxc;

const Allocator = std.mem.Allocator;

const BasisGrid = @import("molecular_grid.zig").BasisGrid;
const Becke = @import("molecular_grid.zig").Becke;
const Matrix = @import("tensor.zig").Matrix;
const MolecularSystem = @import("molecular_system.zig").MolecularSystem;
const Rung = @import("xc_functional.zig").Rung;
const Vector = @import("tensor.zig").Vector;
const XCInput = @import("xc_functional.zig").XCInput;
const XCOutput = @import("xc_functional.zig").XCOutput;

const evaluateXCFunctional = @import("xc_functional.zig").evaluateXCFunctional;
const dotSlice = @import("linear_algebra.zig").dotSlice;
const gemm = @import("linear_algebra.zig").gemm;

const XC_SCRATCH_LEN = @import("xc_functional.zig").XC_SCRATCH_LEN;

/// Constructs a struct representing the DFT exchange-correlation potential, its integration grid, and cached basis values.
pub fn DftPotential(comptime T: type) type {
    return struct {
        basis: BasisGrid(T),

        rung: Rung,

        exch: ?libxc.xc_func_type,
        corr: ?libxc.xc_func_type,
        exco: ?libxc.xc_func_type,

        wgh: Vector(T),

        V_xc: Matrix(T),
        polarized: bool,

        Ps: Matrix(T),

        X: Matrix(T),
        Y: Matrix(T),

        a_x: T,

        E_xc: T = 0,

        /// Initializes libxc functionals, builds the Becke grid, and evaluates the basis functions and derivatives on it once.
        pub fn init(sys: MolecularSystem(T), funcs: anytype, n_rad: usize, n_leb: usize, polarized: bool, gpa: Allocator) !@This() {
            const mode = if (polarized) libxc.XC_POLARIZED else libxc.XC_UNPOLARIZED;

            var self: @This() = .{
                .exch = null,
                .corr = null,
                .exco = null,
                .a_x = 0,
                .rung = .lda,
                .wgh = undefined,
                .basis = undefined,
                .V_xc = undefined,
                .polarized = polarized,
                .Ps = undefined,
                .X = undefined,
                .Y = undefined,
            };

            errdefer self.endFunctionals();

            inline for (.{ "exch", "corr", "exco" }, 0..) |field, k| if (funcs[k]) |name| {
                const kinds = .{ libxc.XC_EXCHANGE, libxc.XC_CORRELATION, libxc.XC_EXCHANGE_CORRELATION };

                @field(self, field) = try initFunctional(name, mode, kinds[k], gpa);
            };

            if (self.exco != null and (self.exch != null or self.corr != null)) return error.InvalidFunctionalCombination;

            if (self.exch == null and self.corr == null and self.exco == null) return error.NoFunctionalSpecified;

            inline for (.{ "exch", "corr", "exco" }) |field| if (@field(self, field)) |*func| {
                self.rung = @fromBackingInt(@intCast(@max(@backingInt(self.rung), @backingInt(Rung.of(func.*)))));

                if (field[0] != 'c') self.a_x = @floatCast(libxc.xc_hyb_exx_coef(func));
            };

            var grid = try (Becke(T){ .n_rad = n_rad, .n_leb = n_leb }).buildGrid(sys, gpa);

            defer grid[0].deinit(gpa);

            errdefer grid[1].deinit(gpa);

            self.basis = try BasisGrid(T).init(grid[0].nrow(), sys.nbf, self.rung != .lda, self.rung == .mgga, gpa);
            errdefer self.basis.deinit(gpa);

            self.basis.evaluate(sys, grid[0]);

            const nsp = if (polarized) 2 * sys.nbf else sys.nbf;

            self.V_xc = try Matrix(T).initZero(nsp, nsp, gpa);
            errdefer self.V_xc.deinit(gpa);

            self.Ps = try Matrix(T).init(sys.nbf, sys.nbf, gpa);
            errdefer self.Ps.deinit(gpa);

            self.X = try Matrix(T).init(grid[0].nrow(), sys.nbf, gpa);
            errdefer self.X.deinit(gpa);

            self.Y = try Matrix(T).init(grid[0].nrow(), sys.nbf, gpa);

            self.wgh = grid[1];

            return self;
        }

        /// Frees all allocated grid arrays and libxc functional resources.
        pub fn deinit(self: *@This(), gpa: Allocator) void {
            self.basis.deinit(gpa);

            self.endFunctionals();
            self.V_xc.deinit(gpa);

            self.Ps.deinit(gpa);

            self.X.deinit(gpa);
            self.Y.deinit(gpa);

            self.wgh.deinit(gpa);
        }

        /// Evaluates the exchange-correlation energy and potential matrix from the density matrix by grid quadrature.
        pub fn evaluate(self: *@This(), P: Matrix(T), gpa: Allocator) !void {
            const ng, const ns: usize = .{ self.wgh.length(), if (self.polarized) 2 else 1 };

            const gga, const mgga, const nsig: usize = .{ self.rung != .lda, self.rung == .mgga, if (self.polarized) 3 else 1 };

            var arena = std.heap.ArenaAllocator.init(gpa);
            defer arena.deinit();

            const alloc = arena.allocator();

            const fields = try GridFields(T).init(ng, ns, nsig, gga, mgga, alloc);

            for (0..ns) |s| {
                copySpinBlock(T, &self.Ps, P, s, false);

                self.computeDensity(fields, self.Ps, &self.X, &self.Y, s, ns);
            }

            if (gga) computeSigma(T, fields, ns);

            const inp: XCInput(T) = .{ .rho_val = fields.rho, .sig_val = fields.sig, .tau_val = fields.tau, .lap_val = fields.lap };

            const out: XCOutput(T) = .{
                .exc = fields.exc,
                .rho_pot = fields.vrho,
                .sig_pot = fields.vsig,
                .tau_pot = fields.vtau,
                .lap_pot = fields.vlap,
            };

            inline for (.{ "exch", "corr", "exco" }) |field| if (@field(self, field)) |func| {
                evaluateXCFunctional(T, out, func, self.polarized, inp, fields.scratch);
            };

            self.E_xc = 0;

            for (0..ng) |g| for (0..ns) |s| {
                self.E_xc += self.wgh.at(g) * fields.exc[g] * fields.rho[g * ns + s];
            };

            for (0..ns) |s| {
                try self.integratePotential(fields, &self.Ps, &self.X, &self.Y, s, ns);

                copySpinBlock(T, &self.V_xc, self.Ps, s, true);
            }
        }

        /// Retrieves a formatted string of the active exchange and correlation functional names.
        pub fn getFunctionalNames(self: @This(), gpa: Allocator) ![]const u8 {
            if (self.exco) |func| return try gpa.dupe(u8, std.mem.span(func.info.*.name));

            var parts = std.ArrayList([]const u8).empty;
            defer parts.deinit(gpa);

            if (self.exch) |func| try parts.append(gpa, std.mem.span(func.info.*.name));
            if (self.corr) |func| try parts.append(gpa, std.mem.span(func.info.*.name));

            return try std.mem.join(gpa, " + ", parts.items);
        }

        /// Contracts one spin block of the density matrix with grid basis values into rho, grad(rho), tau, and lapl(rho).
        fn computeDensity(self: @This(), f: GridFields(T), Ps: Matrix(T), X: *Matrix(T), Y: *Matrix(T), s: usize, ns: usize) void {
            const b = self.basis;

            gemm(T, X, b.phi, Ps, 1, 0, false, false);

            for (0..X.nrow()) |g| f.rho[g * ns + s] = dotSlice(T, X.rowSlice(g), b.phi.rowSlice(g));

            if (f.grad) |grad| for (b.gradients(), 0..) |dphi, c| for (0..X.nrow()) |g| {
                grad[(g * ns + s) * 3 + c] = 2 * dotSlice(T, X.rowSlice(g), dphi.rowSlice(g));
            };

            if (f.tau) |tau| {
                @memset(Y.data, 0);

                for (0..X.nrow()) |g| tau[g * ns + s] = 0;

                for (b.gradients()) |dphi| {
                    gemm(T, Y, dphi, Ps, 1, 0, false, false);

                    for (0..X.nrow()) |g| tau[g * ns + s] += dotSlice(T, Y.rowSlice(g), dphi.rowSlice(g));
                }

                for (0..X.nrow()) |g| {
                    f.lap.?[g * ns + s] = 2 * (dotSlice(T, X.rowSlice(g), b.lapl.?.rowSlice(g)) + tau[g * ns + s]);

                    tau[g * ns + s] *= 0.5;
                }
            }
        }

        /// Frees every initialized libxc functional handle.
        fn endFunctionals(self: *@This()) void {
            inline for (.{ "exch", "corr", "exco" }) |field| if (@field(self, field)) |*func| libxc.xc_func_end(func);
        }

        /// Allocates and initializes a libxc functional, rejecting range-separated and nonlocal functionals.
        fn initFunctional(name: []const u8, mode: c_int, expected_kind: c_int, gpa: Allocator) !libxc.xc_func_type {
            const name_nt = try gpa.dupeSentinel(u8, name, 0);
            defer gpa.free(name_nt);

            const id = libxc.xc_functional_get_number(name_nt.ptr);

            if (id < 0) {
                std.log.err("FUNCTIONAL '{s}' WAS NOT FOUND IN LIBXC", .{name});

                return error.FunctionalNotFound;
            }

            var func: libxc.xc_func_type = undefined;

            if (libxc.xc_func_init(&func, id, mode) != 0) return error.LibxcInitFailed;

            errdefer libxc.xc_func_end(&func);

            const family = func.info.*.family;

            const lda = family == libxc.XC_FAMILY_LDA or family == libxc.XC_FAMILY_HYB_LDA;
            const gga = family == libxc.XC_FAMILY_GGA or family == libxc.XC_FAMILY_HYB_GGA;

            const mgga = family == libxc.XC_FAMILY_MGGA or family == libxc.XC_FAMILY_HYB_MGGA;

            if (!(lda or gga or mgga)) {
                std.log.err("FUNCTIONAL '{s}' BELONGS TO AN UNSUPPORTED LIBXC FAMILY", .{name});

                return error.UnsupportedFunctional;
            }

            if (func.info.*.kind != expected_kind) {
                std.log.err("FUNCTIONAL '{s}' HAS THE WRONG KIND FOR THIS SLOT", .{name});

                return error.InvalidFunctionalKind;
            }

            const range_separated = libxc.XC_FLAGS_HYB_CAM | libxc.XC_FLAGS_HYB_CAMY | libxc.XC_FLAGS_HYB_LC | libxc.XC_FLAGS_HYB_LCY;

            const unsupported = range_separated | libxc.XC_FLAGS_VV10;

            if (func.info.*.flags & unsupported != 0) {
                std.log.err("RANGE-SEPARATED OR NONLOCAL FUNCTIONAL '{s}' IS NOT SUPPORTED", .{name});

                return error.UnsupportedFunctional;
            }

            const required = libxc.XC_FLAGS_3D | libxc.XC_FLAGS_HAVE_EXC | libxc.XC_FLAGS_HAVE_VXC;

            if (func.info.*.flags & required != required) {
                std.log.err("FUNCTIONAL '{s}' DOES NOT PROVIDE 3D ENERGY AND POTENTIAL", .{name});

                return error.UnsupportedFunctional;
            }

            return func;
        }

        /// Assembles one spin block of the XC potential matrix as Phi^T M + M^T Phi plus meta-GGA gradient products.
        fn integratePotential(self: @This(), f: GridFields(T), V: *Matrix(T), M: *Matrix(T), D: *Matrix(T), s: usize, ns: usize) !void {
            const b, const nsig: usize = .{ self.basis, if (ns == 2) 3 else 1 };

            for (0..M.nrow()) |g| {
                const w = self.wgh.at(g);

                var W = [3]T{ 0, 0, 0 };

                if (f.grad) |grad| for (0..3) |c| {
                    const own = grad[(g * ns + s) * 3 + c];

                    if (ns == 1) W[c] = 2 * f.vsig.?[g] * own;

                    if (ns == 2) W[c] = 2 * f.vsig.?[g * nsig + 2 * s] * own + f.vsig.?[g * nsig + 1] * grad[(g * ns + 1 - s) * 3 + c];
                };

                const v_lap = if (f.vlap) |vl| vl[g * ns + s] else 0;

                for (0..M.ncol()) |mu| {
                    var val = 0.5 * f.vrho[g * ns + s] * b.phi.at(g, mu);

                    if (f.grad != null) for (b.gradients(), 0..) |dphi, c| {
                        val += W[c] * dphi.at(g, mu);
                    };

                    if (b.lapl) |lapl| val += v_lap * lapl.at(g, mu);

                    M.ptr(g, mu).* = w * val;
                }
            }

            gemm(T, V, b.phi, M.*, 1, 0, true, false);

            for (0..V.nrow()) |mu| for (mu..V.ncol()) |nu| {
                const sym = V.at(mu, nu) + V.at(nu, mu);

                V.ptr(mu, nu).*, V.ptr(nu, mu).* = .{ sym, sym };
            };

            if (f.vtau) |vtau| for (b.gradients()) |dphi| {
                for (0..D.nrow()) |g| for (0..D.ncol()) |mu| {
                    D.ptr(g, mu).* = self.wgh.at(g) * (0.5 * vtau[g * ns + s] + 2 * f.vlap.?[g * ns + s]) * dphi.at(g, mu);
                };

                gemm(T, V, dphi, D.*, 1, 1, true, false);
            };
        }
    };
}

/// Grid arrays of density variables and functional derivatives shared by density evaluation and potential assembly.
fn GridFields(comptime T: type) type {
    return struct {
        rho: []T,

        sig: ?[]T = null,
        tau: ?[]T = null,
        lap: ?[]T = null,

        exc: []T,

        grad: ?[]T = null,
        vsig: ?[]T = null,
        vtau: ?[]T = null,
        vlap: ?[]T = null,

        vrho: []T,

        scratch: []T,

        /// Allocates zeroed grid arrays for the requested functional rung from an arena allocator.
        fn init(ng: usize, ns: usize, nsig: usize, gga: bool, mgga: bool, alloc: Allocator) !@This() {
            const zeros = struct {
                fn f(a: Allocator, n: usize) ![]T {
                    const buf = try a.alloc(T, n);

                    @memset(buf, 0);

                    return buf;
                }
            }.f;

            const rho, const exc, const vrho = .{ try zeros(alloc, ng * ns), try zeros(alloc, ng), try zeros(alloc, ng * ns) };

            var self: @This() = .{ .rho = rho, .exc = exc, .vrho = vrho, .scratch = try alloc.alloc(T, XC_SCRATCH_LEN) };

            if (gga) {
                self.grad = try zeros(alloc, 3 * ng * ns);

                self.sig, self.vsig = .{ try zeros(alloc, ng * nsig), try zeros(alloc, ng * nsig) };
            }

            if (mgga) {
                self.tau, self.lap = .{ try zeros(alloc, ng * ns), try zeros(alloc, ng * ns) };

                self.vtau, self.vlap = .{ try zeros(alloc, ng * ns), try zeros(alloc, ng * ns) };
            }

            return self;
        }
    };
}

/// Forms the density gradient invariants sigma (aa, ab, bb for polarized densities) at every grid point.
fn computeSigma(comptime T: type, f: GridFields(T), ns: usize) void {
    const grad, const sig, const nsig = .{ f.grad.?, f.sig.?, if (ns == 2) @as(usize, 3) else 1 };

    for (0..f.exc.len) |g| for (0..ns) |s| for (s..ns) |t| {
        var sum: T = 0;

        for (0..3) |c| sum += grad[(g * ns + s) * 3 + c] * grad[(g * ns + t) * 3 + c];

        sig[g * nsig + s + t] = sum;
    };
}

/// Copies a diagonal spin block between a spin-orbital matrix and a spatial matrix in either direction.
fn copySpinBlock(comptime T: type, dst: *Matrix(T), src: Matrix(T), s: usize, to_spin: bool) void {
    const n = if (to_spin) src.nrow() else dst.nrow();

    for (0..n) |mu| for (0..n) |nu| {
        if (to_spin) dst.ptr(s * n + mu, s * n + nu).* = src.at(mu, nu) else dst.ptr(mu, nu).* = src.at(s * n + mu, s * n + nu);
    };
}
