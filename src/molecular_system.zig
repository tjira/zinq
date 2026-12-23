//! Represents a molecular system, managing its nuclear geometry, basis set information, and quantum chemical operators.

const embed = @import("embed");
const std = @import("std");

const libint = @import("cimport.zig").libint;

const Allocator = std.mem.Allocator;

const Matrix = @import("tensor.zig").Matrix;
const Tensor = @import("tensor.zig").Tensor;

const getAtomicNumber = @import("constants.zig").getAtomicNumber;
const getSymbol = @import("constants.zig").getSymbol;
const checkSystem = @import("validation.zig").checkSystem;
const pointDistance = @import("rigid_body.zig").distance;

const A2BOHR = @import("constants.zig").A2BOHR;

/// Nucleus of an inline molecular geometry given by its element symbol and Cartesian coordinates in angstrom.
pub const Atom = struct {
    element: []const u8,
    coordinates: [3]f64,
};

/// Molecular geometry given either as a path to an XYZ file or as an inline array of atoms.
pub const System = union(enum) {
    path: []const u8,

    atoms: []const Atom,

    /// Parses a JSON string as the XYZ file path and a JSON array as the inline atoms.
    pub fn jsonParse(gpa: Allocator, source: anytype, options: std.json.ParseOptions) std.json.ParseError(@TypeOf(source.*))!System {
        if (try source.peekNextTokenType() == .string) return .{ .path = try std.json.innerParse([]const u8, gpa, source, options) };

        return .{ .atoms = try std.json.innerParse([]const Atom, gpa, source, options) };
    }

    /// Writes the geometry back in the form it was given, as a path string or an array of atoms.
    pub fn jsonStringify(self: System, jws: anytype) !void {
        switch (self) {
            inline else => |value| try jws.write(value),
        }
    }
};

/// Generates a MolecularSystem struct type for the given floating-point coordinate precision type T.
pub fn MolecularSystem(comptime T: type) type {
    return struct {
        ptr: *libint.SystemData,

        coors: []T,

        atoms: []i32,
        bf2at: []i32,

        nbf: usize,
        nel: usize,

        /// Initializes the molecular system structure from geometry and basis inputs, calculating the net electron count.
        pub fn init(io: std.Io, system: System, basis: []const u8, charge: i32, multiplicity: u32, gpa: Allocator) !@This() {
            try checkSystem(system);

            if (system == .path) std.Io.Dir.cwd().access(io, system.path, .{}) catch |err| {
                if (err == error.FileNotFound) {
                    std.log.err("SYSTEM FILE '{s}' DOES NOT EXIST", .{system.path});
                }

                return err;
            };

            if (!std.mem.startsWith(u8, basis, "builtin:")) std.Io.Dir.cwd().access(io, basis, .{}) catch |err| {
                std.log.err("BASIS FILE '{s}' IS NOT ACCESSIBLE", .{basis});

                return err;
            };

            const bas_content = try resolveBasis(basis);

            const bas_c = try gpa.dupeSentinel(u8, bas_content, 0);
            defer gpa.free(bas_c);

            const ptr = try initLibint(system, bas_c, gpa);
            errdefer libint.libint_deinit(ptr);

            const nat = libint.libint_nat(ptr);
            const nbf = libint.libint_nbf(ptr);

            if (nat == 0 or nbf == 0) {
                const name = if (system == .path) system.path else "inline";

                std.log.err("BASIS SET '{s}' PROVIDES NO FUNCTIONS FOR THE '{s}' SYSTEM", .{ basis, name });

                return error.InvalidInput;
            }

            try checkElements(ptr, null, basis);

            const atoms = try gpa.alloc(i32, nat);
            errdefer gpa.free(atoms);

            const coors = try gpa.alloc(T, 3 * nat);
            errdefer gpa.free(coors);

            const bf2at = try gpa.alloc(i32, nbf);
            errdefer gpa.free(bf2at);

            libint.libint_atoms(atoms.ptr, ptr);
            libint.libint_coors(coors.ptr, ptr);
            libint.libint_bf2at(bf2at.ptr, ptr);

            var nuclear_charge: i64 = 0;

            for (atoms) |z| nuclear_charge += z;

            if (nuclear_charge - charge <= 0) {
                std.log.err("NUMBER OF ELECTRONS MUST BE GREATER THAN 0", .{});

                return error.InvalidInput;
            }

            const nel: usize = @intCast(nuclear_charge - charge);

            if (multiplicity == 0 or (nel + multiplicity - 1) % 2 != 0) {
                std.log.err("CHARGE AND MULTIPLICITY ARE INCOMPATIBLE WITH THE NUMBER OF ELECTRONS", .{});

                return error.InvalidInput;
            }

            if (nel + 1 < multiplicity) {
                std.log.err("MULTIPLICITY IS INCOMPATIBLE WITH THE NUMBER OF ELECTRONS", .{});

                return error.InvalidInput;
            }

            return .{ .ptr = ptr, .nbf = nbf, .atoms = atoms, .coors = coors, .bf2at = bf2at, .nel = nel };
        }

        /// Frees allocated memory for atoms, coordinates, basis functions, and the underlying Libint system data.
        pub fn deinit(self: *@This(), gpa: Allocator) void {
            gpa.free(self.atoms);
            gpa.free(self.coors);
            gpa.free(self.bf2at);

            libint.libint_deinit(self.ptr);
        }

        /// Clones the nuclear configuration and basis set data mapping.
        pub fn clone(self: @This(), gpa: Allocator) !@This() {
            const ptr = libint.libint_clone(self.ptr) orelse return error.InitializationFailed;
            errdefer libint.libint_deinit(ptr);

            const atoms = try gpa.dupe(i32, self.atoms);
            errdefer gpa.free(atoms);

            const coors = try gpa.dupe(T, self.coors);
            errdefer gpa.free(coors);

            const bf2at = try gpa.dupe(i32, self.bf2at);
            errdefer gpa.free(bf2at);

            return .{ .ptr = ptr, .nbf = self.nbf, .atoms = atoms, .coors = coors, .bf2at = bf2at, .nel = self.nel };
        }

        /// Computes four-center two-electron repulsion integrals <pq|rs>, spin-blocked over spin orbitals when requested.
        pub fn coulomb(self: @This(), spin: bool, nthreads: usize, gpa: Allocator) !Tensor(T, 4) {
            const n = self.nbf;

            var I = try Tensor(T, 4).initZero(.{ n, n, n, n }, gpa);

            libint.libint_coulomb(I.data.ptr, self.ptr, nthreads);

            return if (spin) try spinBlock(4, &I, 4, gpa) else I;
        }

        /// Computes two-center Coulomb metric integrals (P|Q) over auxiliary basis functions.
        pub fn coulomb2c(self: @This(), aux_basis: []const u8, nthreads: usize, gpa: Allocator) !Matrix(T) {
            const J = try self.auxIntegral(2, .c2, aux_basis, nthreads, gpa);

            return J.asMatrix();
        }

        /// Computes nuclear first derivatives of two-center Coulomb metric integrals over auxiliary basis functions.
        pub fn coulomb2cD1(self: @This(), aux_basis: []const u8, nthreads: usize, gpa: Allocator) !Tensor(T, 3) {
            return try self.auxIntegral(3, .c2d1, aux_basis, nthreads, gpa);
        }

        /// Computes three-center Coulomb integrals (pq|P) over orbital and auxiliary basis functions.
        pub fn coulomb3c(self: @This(), aux_basis: []const u8, nthreads: usize, gpa: Allocator) !Tensor(T, 3) {
            return try self.auxIntegral(3, .c3, aux_basis, nthreads, gpa);
        }

        /// Computes nuclear first derivatives of three-center Coulomb integrals over orbital and auxiliary basis functions.
        pub fn coulomb3cD1(self: @This(), aux_basis: []const u8, nthreads: usize, gpa: Allocator) !Tensor(T, 4) {
            return try self.auxIntegral(4, .c3d1, aux_basis, nthreads, gpa);
        }

        /// Computes nuclear first derivatives of two-electron repulsion integrals, spin-blocked when requested.
        pub fn coulombD1(self: @This(), spin: bool, nthreads: usize, gpa: Allocator) !Tensor(T, 5) {
            const n = self.nbf;

            var I = try Tensor(T, 5).initZero(.{ 3 * self.atoms.len, n, n, n, n }, gpa);

            libint.libint_coulomb_deriv(I.data.ptr, self.ptr, nthreads);

            return if (spin) try spinBlock(5, &I, 4, gpa) else I;
        }

        /// Contracts two-electron derivative integrals directly with the GHF density matrix into the nuclear gradient.
        pub fn coulombGradientGhf(self: @This(), G: *Matrix(T), P: Matrix(T), exch_factor: f64, nthreads: usize) void {
            if (comptime T != f64) @compileError("LIBINT COULOMB GRADIENT REQUIRES F64");

            libint.libint_coulomb_gradient_ghf(@ptrCast(G.data.ptr), @ptrCast(P.data.ptr), exch_factor, self.ptr, nthreads);
        }

        /// Contracts two-electron derivative integrals directly with the RHF density matrix into the nuclear gradient.
        pub fn coulombGradientRhf(self: @This(), G: *Matrix(T), P: Matrix(T), exch_factor: f64, nthreads: usize) void {
            if (comptime T != f64) @compileError("LIBINT COULOMB GRADIENT REQUIRES F64");

            libint.libint_coulomb_gradient_rhf(@ptrCast(G.data.ptr), @ptrCast(P.data.ptr), exch_factor, self.ptr, nthreads);
        }

        /// Contracts Schwarz-screened two-electron integrals with the generalized spin-orbital density matrix into the Fock matrix.
        pub fn fockGhf(self: @This(), F: *Matrix(T), P: Matrix(T), exch_factor: f64, screening: f64, nthreads: usize) void {
            if (comptime T != f64) @compileError("LIBINT FOCK REQUIRES F64");

            libint.libint_fock_ghf(@ptrCast(F.data.ptr), @ptrCast(P.data.ptr), exch_factor, screening, self.ptr, nthreads);
        }

        /// Contracts Schwarz-screened two-electron integrals with the restricted spatial density matrix into the Fock matrix.
        pub fn fockRhf(self: @This(), F: *Matrix(T), P: Matrix(T), exch_factor: f64, screening: f64, nthreads: usize) void {
            if (comptime T != f64) @compileError("LIBINT FOCK REQUIRES F64");

            libint.libint_fock_rhf(@ptrCast(F.data.ptr), @ptrCast(P.data.ptr), exch_factor, screening, self.ptr, nthreads);
        }

        /// Calculates the classical nuclear-nuclear electrostatic repulsion energy of the molecular system.
        pub fn nrep(self: @This()) T {
            var energy: T = 0;

            for (0..self.atoms.len) |i| for (0..i) |j| {
                const Zij = @as(T, @floatFromInt(self.atoms[i] * self.atoms[j]));

                energy += Zij / self.distance(i, j);
            };

            return energy;
        }

        /// Computes the classical Coulomb repulsion gradient between nuclei.
        pub fn nuclearRepulsionGradient(self: @This(), gpa: Allocator) !Matrix(T) {
            var dVN = try Matrix(T).initZero(self.atoms.len, 3, gpa);

            for (0..self.atoms.len) |A| for (0..self.atoms.len) |B| if (A != B) {
                const r = self.distance(A, B);

                const factor = @as(T, @floatFromInt(self.atoms[A] * self.atoms[B])) / (r * r * r);

                for (0..3) |c| {
                    dVN.ptr(A, c).* -= (self.coors[3 * A + c] - self.coors[3 * B + c]) * factor;
                }
            };

            return dVN;
        }

        /// Computes overlap, kinetic, or nuclear attraction one-electron matrices, spin-blocked when requested.
        pub fn oneElectron(self: @This(), comptime kind: OneElectron, spin: bool, nthreads: usize, gpa: Allocator) !Matrix(T) {
            var I = try Tensor(T, 2).initZero(.{ self.nbf, self.nbf }, gpa);

            kind.integralRoutine()(I.data.ptr, self.ptr, nthreads);

            return (if (spin) try spinBlock(2, &I, 2, gpa) else I).asMatrix();
        }

        /// Fills one positive Gaussian-pair Coulomb potential matrix per grid point in Bohr.
        pub fn pointPotentials(self: @This(), potentials: Matrix(T), points: Matrix(T), nthreads: usize) void {
            std.debug.assert(points.ncol() == 3 and potentials.nrow() == points.nrow());

            std.debug.assert(potentials.ncol() == self.nbf * self.nbf);

            libint.libint_point_potential(potentials.data.ptr, points.data.ptr, points.nrow(), self.ptr, nthreads);
        }

        /// Contracts the derivatives of point potentials with nvec vectors per point, the last three coordinates moving the point.
        pub fn pointPotentialsD1(self: @This(), V: Matrix(T), Q: Matrix(T), nvec: usize, points: Matrix(T), nthreads: usize) void {
            std.debug.assert(points.ncol() == 3 and Q.nrow() == points.nrow() and V.nrow() == points.nrow());

            std.debug.assert(Q.ncol() == nvec * self.nbf and V.ncol() == Q.ncol() * 3 * (self.atoms.len + 1));

            libint.libint_point_potential_deriv(V.data.ptr, Q.data.ptr, nvec, points.data.ptr, points.nrow(), self.ptr, nthreads);
        }

        /// Computes nuclear first derivatives of one-electron matrices, spin-blocked when requested.
        pub fn oneElectronD1(self: @This(), comptime kind: OneElectron, spin: bool, nthreads: usize, gpa: Allocator) !Tensor(T, 3) {
            var I = try Tensor(T, 3).initZero(.{ 3 * self.atoms.len, self.nbf, self.nbf }, gpa);

            kind.derivativeRoutine()(I.data.ptr, self.ptr, nthreads);

            return if (spin) try spinBlock(3, &I, 2, gpa) else I;
        }

        /// Computes the cross-geometry overlap matrix between two configurations, spin-blocked when requested.
        pub fn overlapBetween(self: @This(), other: @This(), spin: bool, nthreads: usize, gpa: Allocator) !Matrix(T) {
            var S = try Matrix(T).initZero(self.nbf, other.nbf, gpa);

            libint.libint_overlap_2sys(S.data.ptr, self.ptr, other.ptr, nthreads);

            if (!spin) return S;

            defer S.deinit(gpa);

            var I = try Matrix(T).initZero(2 * self.nbf, 2 * other.nbf, gpa);

            for (0..self.nbf) |i| for (0..other.nbf) |j| {
                I.ptr(i, j).*, I.ptr(i + self.nbf, j + other.nbf).* = .{ S.at(i, j), S.at(i, j) };
            };

            return I;
        }

        /// Moves the integral engine shell centers to the current nuclear coordinates stored in coors.
        pub fn updateCoords(self: @This()) void {
            libint.libint_update_coords(self.ptr, self.coors.ptr);
        }

        /// Evaluates a Coulomb integral tensor involving the auxiliary basis with its shape fixed by the integral class.
        fn auxIntegral(self: @This(), comptime N: usize, comptime kind: AuxIntegral, aux_basis: []const u8, nthreads: usize, gpa: Allocator) !Tensor(T, N) {
            const aux_c = try gpa.dupeSentinel(u8, try resolveBasis(aux_basis), 0);
            defer gpa.free(aux_c);

            const naux, const nder, const n = .{ libint.libint_aux_nbf(self.ptr, aux_c.ptr), 3 * self.atoms.len, self.nbf };

            if (naux == 0) {
                std.log.err("AUXILIARY BASIS SET '{s}' PROVIDES NO FUNCTIONS OR COULD NOT BE READ", .{aux_basis});

                return error.InvalidInput;
            }

            try checkElements(self.ptr, aux_c.ptr, aux_basis);

            const shape: [N]usize = switch (kind) {
                .c2 => .{ naux, naux },
                .c2d1 => .{ nder, naux, naux },
                .c3 => .{ n, n, naux },
                .c3d1 => .{ nder, n, n, naux },
            };

            const I = try Tensor(T, N).initZero(shape, gpa);

            switch (kind) {
                .c2 => libint.libint_coulomb_2c(I.data.ptr, self.ptr, aux_c.ptr, nthreads),
                .c2d1 => libint.libint_coulomb_2c_deriv(I.data.ptr, self.ptr, aux_c.ptr, nthreads),
                .c3 => libint.libint_coulomb_3c(I.data.ptr, self.ptr, aux_c.ptr, nthreads),
                .c3d1 => libint.libint_coulomb_3c_deriv(I.data.ptr, self.ptr, aux_c.ptr, nthreads),
            }

            return I;
        }

        /// Returns the Euclidean distance between nuclei i and j.
        fn distance(self: @This(), i: usize, j: usize) T {
            return pointDistance(T, self.coors[3 * i ..][0..3].*, self.coors[3 * j ..][0..3].*);
        }

        /// Expands spatial integrals over the trailing 2 or 4 indices into the spin-orbital basis and frees the input.
        fn spinBlock(comptime N: usize, src: *Tensor(T, N), comptime nidx: usize, gpa: Allocator) !Tensor(T, N) {
            defer src.deinit(gpa);

            const n = src.shape[N - 1];

            var shape = src.shape;

            inline for (N - nidx..N) |d| shape[d] = 2 * n;

            const dst = try Tensor(T, N).initZero(shape, gpa);

            const m, const nlead = .{ 2 * n, src.data.len / std.math.pow(usize, n, nidx) };

            for (0..nlead) |p| for (0..n) |i| for (0..n) |j| {
                if (nidx == 2) for (0..2) |s| {
                    dst.data[(p * m + i + s * n) * m + j + s * n] = src.data[(p * n + i) * n + j];
                };

                if (nidx == 4) for (0..n) |k| for (0..n) |l| for (0..2) |s| for (0..2) |t| {
                    const I, const J, const K, const L = .{ i + s * n, j + t * n, k + s * n, l + t * n };

                    dst.data[(((p * m + I) * m + J) * m + K) * m + L] = src.data[(((p * n + i) * n + j) * n + k) * n + l];
                };
            };

            return dst;
        }
    };
}

/// One-electron operators available from the integral engine with their value and derivative entry points.
pub const OneElectron = enum {
    kinetic,
    nuclear,
    overlap,

    /// Returns the libint routine evaluating the one-electron integral matrix.
    fn integralRoutine(comptime self: @This()) @TypeOf(libint.libint_kinetic) {
        return switch (self) {
            .kinetic => libint.libint_kinetic,
            .nuclear => libint.libint_nuclear,
            .overlap => libint.libint_overlap,
        };
    }

    /// Returns the libint routine evaluating nuclear first derivatives of the one-electron integrals.
    fn derivativeRoutine(comptime self: @This()) @TypeOf(libint.libint_kinetic) {
        return switch (self) {
            .kinetic => libint.libint_kinetic_deriv,
            .nuclear => libint.libint_nuclear_deriv,
            .overlap => libint.libint_overlap_deriv,
        };
    }
};

/// Classes of Coulomb integrals involving the auxiliary fitting basis and their nuclear derivatives.
const AuxIntegral = enum {
    c2,
    c2d1,
    c3,
    c3d1,
};

/// Builds the libint system from an XYZ file or from inline atoms, converting angstrom to Bohr exactly as the XYZ reader does.
fn initLibint(system: System, basis: [:0]const u8, gpa: Allocator) !*libint.SystemData {
    if (system == .path) {
        const path = try gpa.dupeSentinel(u8, system.path, 0);
        defer gpa.free(path);

        return libint.libint_init(path.ptr, basis.ptr, 1.0 / A2BOHR) orelse {
            std.log.err("MOLECULAR SYSTEM COULD NOT BE INITIALIZED WITH THE BASIS SET", .{});

            return error.InitializationFailed;
        };
    }

    const numbers = try gpa.alloc(c_int, system.atoms.len);
    defer gpa.free(numbers);

    const coors = try gpa.alloc(f64, 3 * system.atoms.len);
    defer gpa.free(coors);

    for (system.atoms, 0..) |atom, i| {
        numbers[i] = try getAtomicNumber(atom.element);

        @memcpy(coors[3 * i .. 3 * i + 3], &atom.coordinates);
    }

    return libint.libint_init_atoms(numbers.ptr, coors.ptr, system.atoms.len, basis.ptr, 1.0 / A2BOHR) orelse {
        std.log.err("MOLECULAR SYSTEM COULD NOT BE INITIALIZED WITH THE BASIS SET", .{});

        return error.InitializationFailed;
    };
}

/// Rejects a primary basis, given by a null pointer, or an auxiliary basis without functions for one of the elements of the system.
fn checkElements(ptr: *libint.SystemData, aux_basis: ?[*:0]const u8, name: []const u8) !void {
    const missing = libint.libint_missing_element(ptr, aux_basis);

    if (missing == 0) return;

    std.log.err("BASIS SET '{s}' PROVIDES NO FUNCTIONS FOR THE '{s}' ELEMENT", .{ name, try getSymbol(missing) });

    return error.InvalidInput;
}

/// Resolves an atomic orbital basis set specification into embedded Gaussian 94 data or returns the file path.
fn resolveBasis(basis: []const u8) ![]const u8 {
    if (std.mem.startsWith(u8, basis, "builtin:")) {
        const raw = basis["builtin:".len..];

        for (embed.bases.keys(), embed.bases.values()) |key, content| {
            if (raw.len != key.len) continue;

            var match = true;

            for (raw, key) |r, k| {
                const norm = if (r == '+') 'p' else if (r == '*') 's' else std.ascii.toLower(r);

                if (norm != k) {
                    match = false;

                    break;
                }
            }

            if (match) return content;
        }

        std.log.err("BUILTIN BASIS SET '{s}' NOT FOUND", .{raw});

        return error.InvalidInput;
    }

    return basis;
}
