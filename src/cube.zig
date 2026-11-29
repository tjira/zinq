//! Evaluates molecular orbitals and electron densities on 3D Cartesian grids and exports Gaussian cube files.

const std = @import("std");

const libint = @import("cimport.zig").libint;

const Allocator = std.mem.Allocator;

const Matrix = @import("tensor.zig").Matrix;
const MolecularSystem = @import("molecular_system.zig").MolecularSystem;

const dot = @import("linear_algebra.zig").dot;
const gemm = @import("linear_algebra.zig").gemm;
const printf = @import("read_write.zig").printf;

/// Options specifying orbital cube file destination, target MO indices, and single- vs multi-file output.
pub const CubeOrbitalsOptions = struct {
    indices: ?[]const u32 = null,
    path: []const u8,
    split: bool = false,
};

/// Options configuring Gaussian cube export for electron density and molecular orbitals on a uniform grid.
pub const CubeWrite = struct {
    density: ?[]const u8 = null,
    orbitals: ?CubeOrbitalsOptions = null,
    padding: f64 = 5.0,
    spacing: f64 = 0.20,
};

/// Defines origin coordinates, voxel counts, and uniform step spacing in Bohr for a 3D volumetric grid.
const GridBox = struct {
    dims: [3]usize,
    origin: [3]f64,
    spacing: f64,
};

/// Identifies whether the streamed volumetric cube pass evaluates total density or selected MOs.
const CubePayload = union(enum) {
    density: Matrix(f64),
    orbitals: struct { a: ?Matrix(f64) = null, b: ?Matrix(f64) = null, ids: []const u32 },
};

/// Stores spatial alpha (a) and beta (b) orbital coefficient blocks extracted for volumetric cube export.
const OrbitalMatrices = struct {
    a: ?Matrix(f64) = null,
    b: ?Matrix(f64) = null,

    /// Frees allocated alpha and beta spatial orbital coefficient matrices.
    fn deinit(self: *@This(), gpa: Allocator) void {
        if (self.a) |*mat| mat.deinit(gpa);
        if (self.b) |*mat| mat.deinit(gpa);
    }
};

/// Exports configured electron density and molecular orbital Gaussian cube files with optional timing logs.
pub fn exportCubes(comptime T: type, io: std.Io, opt: anytype, sys: MolecularSystem(T), C_mo: Matrix(T), P_ao: Matrix(T), log: bool, gpa: Allocator) !void {
    const cube: CubeWrite = opt.write.cube;

    if (cube.density == null and cube.orbitals == null) return;

    const nthreads: usize = if (@hasField(@TypeOf(opt), "nthreads")) opt.nthreads else 1;
    const box = computeGridBox(T, sys, cube.padding, cube.spacing);

    if (log) try printf(io, "\n", .{});

    if (cube.density) |path| {
        if (log) try printf(io, "DENSITY EXPORT: ", .{});

        var timer = std.Io.Timestamp.now(io, .real);

        var P_tot = try buildSpatialDensity(T, P_ao, sys.nbf, gpa);
        defer P_tot.deinit(gpa);

        try writeCubeFile(T, io, path, box, sys, nthreads, .{ .density = P_tot }, gpa);

        if (log) try printf(io, "{f}\n", .{timer.untilNow(io, .real)});
    }

    if (cube.orbitals) |orb| {
        if (log) try printf(io, "ORBITAL EXPORT: ", .{});

        var timer = std.Io.Timestamp.now(io, .real);

        try exportOrbitalCubes(T, io, orb, box, sys, C_mo, nthreads, gpa);

        if (log) try printf(io, "{f}\n", .{timer.untilNow(io, .real)});
    }
}

/// Computes the padded Cartesian grid origin and voxel dimensions in Bohr surrounding all molecular nuclei.
fn computeGridBox(comptime T: type, sys: MolecularSystem(T), padding: f64, spacing: f64) GridBox {
    var min_c: [3]f64 = if (sys.atoms.len > 0) .{ 0 + std.math.inf(f64), 0 + std.math.inf(f64), 0 + std.math.inf(f64) } else .{ 0, 0, 0 };
    var max_c: [3]f64 = if (sys.atoms.len > 0) .{ 0 - std.math.inf(f64), 0 - std.math.inf(f64), 0 - std.math.inf(f64) } else .{ 0, 0, 0 };

    for (0..sys.atoms.len) |i| for (0..3) |d| {
        const val: f64 = @floatCast(sys.coors[3 * i + d]);

        min_c[d] = @min(min_c[d], val);
        max_c[d] = @max(max_c[d], val);
    };

    var origin: [3]f64 = undefined;
    var dims: [3]usize = undefined;

    for (0..3) |d| {
        origin[d] = min_c[d] - padding;

        dims[d] = @max(@as(usize, 2), @as(usize, @intFromFloat(@ceil(((max_c[d] + padding) - origin[d]) / spacing))) + 1);
    }

    return .{ .dims = dims, .origin = origin, .spacing = spacing };
}

/// Exports selected molecular orbitals either into one multi-MO cube file or separate per-orbital cube files.
fn exportOrbitalCubes(comptime T: type, io: std.Io, orb: CubeOrbitalsOptions, box: GridBox, sys: MolecularSystem(T), C_mo: Matrix(T), nthreads: usize, gpa: Allocator) !void {
    const nmo = C_mo.ncol();

    var owned_ids: ?[]u32 = null;
    defer if (owned_ids) |ids| gpa.free(ids);

    var indices: []const u32 = undefined;

    if (orb.indices) |list| {
        for (list) |idx| if (idx >= nmo) {
            std.log.err("ORBITAL INDEX '{d}' EXCEEDS AVAILABLE MOLECULAR ORBITALS '{d}'", .{ idx, nmo });

            return error.InvalidInput;
        };

        indices = list;
    }

    if (orb.indices == null) {
        const all = try gpa.alloc(u32, nmo);

        for (0..nmo) |i| all[i] = @intCast(i);

        owned_ids, indices = .{ all, all };
    }

    if (!orb.split or indices.len == 1) {
        var C_sel = try buildSpatialOrbitals(T, C_mo, sys.nbf, indices, gpa);
        defer C_sel.deinit(gpa);

        const payload: CubePayload = .{ .orbitals = .{ .a = C_sel.a, .b = C_sel.b, .ids = indices } };

        return try writeCubeFile(T, io, orb.path, box, sys, nthreads, payload, gpa);
    }

    const ext = std.fs.path.extension(orb.path);

    for (indices) |idx| {
        var C_one = try buildSpatialOrbitals(T, C_mo, sys.nbf, &.{idx}, gpa);
        defer C_one.deinit(gpa);

        const path = try std.fmt.allocPrint(gpa, "{s}_{d}{s}", .{ orb.path[0 .. orb.path.len - ext.len], idx, ext });
        defer gpa.free(path);

        const payload: CubePayload = .{ .orbitals = .{ .a = C_one.a, .b = C_one.b, .ids = &.{idx} } };

        try writeCubeFile(T, io, path, box, sys, nthreads, payload, gpa);
    }
}

/// Builds the spatial nbf x nbf total AO density matrix, folding alpha and beta blocks if generalized.
fn buildSpatialDensity(comptime T: type, src: Matrix(T), nbf: usize, gpa: Allocator) !Matrix(f64) {
    const gen = src.nrow() == 2 * nbf;

    var out = try Matrix(f64).init(nbf, nbf, gpa);

    for (0..nbf) |mu| for (0..nbf) |nu| {
        const rho_a: f64 = @floatCast(src.at(mu, nu));

        const rho_b: f64 = if (gen) @floatCast(src.at(nbf + mu, nbf + nu)) else 0.0;

        out.ptr(mu, nu).* = rho_a + rho_b;
    };

    return out;
}

/// Extracts separate alpha (a) and beta (b) spatial MO coefficient blocks for selected orbital indices.
fn buildSpatialOrbitals(comptime T: type, src: Matrix(T), nbf: usize, cols: []const u32, gpa: Allocator) !OrbitalMatrices {
    const gen = src.nrow() == 2 * nbf;

    var C_a: ?Matrix(f64) = null;
    errdefer if (C_a) |*mat| mat.deinit(gpa);

    var C_b: ?Matrix(f64) = null;
    errdefer if (C_b) |*mat| mat.deinit(gpa);

    for (cols, 0..) |c_idx, j| {
        var has_a, var has_b = .{ !gen, false };

        if (gen) for (0..nbf) |mu| {
            if (@abs(@as(f64, @floatCast(src.at(mu, c_idx)))) > 1e-12) has_a = true;

            if (@abs(@as(f64, @floatCast(src.at(nbf + mu, c_idx)))) > 1e-12) has_b = true;
        };

        if (has_a) {
            if (C_a == null) {
                const mat = try Matrix(f64).init(nbf, cols.len, gpa);

                @memset(mat.data, 0.0);

                C_a = mat;
            }

            for (0..nbf) |mu| C_a.?.ptr(mu, j).* = @floatCast(src.at(mu, c_idx));
        }

        if (has_b) {
            if (C_b == null) {
                const mat = try Matrix(f64).init(nbf, cols.len, gpa);

                @memset(mat.data, 0.0);

                C_b = mat;
            }

            for (0..nbf) |mu| C_b.?.ptr(mu, j).* = @floatCast(src.at(nbf + mu, c_idx));
        }
    }

    if (C_a == null and C_b == null) {
        const mat = try Matrix(f64).init(nbf, cols.len, gpa);

        @memset(mat.data, 0.0);

        C_a = mat;
    }

    return .{ .a = C_a, .b = C_b };
}

/// Evaluates volumetric density or MO fields plane-by-plane in parallel and streams a Gaussian cube file.
fn writeCubeFile(comptime T: type, io: std.Io, path: []const u8, box: GridBox, sys: MolecularSystem(T), nthreads: usize, payload: CubePayload, gpa: Allocator) !void {
    const ny, const nz = .{ box.dims[1], box.dims[2] };

    const nplane = ny * nz;

    const C_a, const C_b, const mo_ids = switch (payload) {
        .density => |P_tot| .{ @as(?Matrix(f64), P_tot), @as(?Matrix(f64), null), @as(?[]const u32, null) },
        .orbitals => |o| .{ o.a, o.b, @as(?[]const u32, o.ids) },
    };

    const ncol = if (C_a) |mat| mat.ncol() else C_b.?.ncol();

    var title: []u8 = undefined;

    if (mo_ids) |ids| {
        if (ids.len == 1) {
            title = try std.fmt.allocPrint(gpa, "MO {d}", .{ids[0]});
        }

        if (ids.len > 1) {
            title = try gpa.dupe(u8, "MOLECULAR ORBITALS");
        }
    }

    if (mo_ids == null) {
        title = try gpa.dupe(u8, "ELECTRON DENSITY (A.U.)");
    }

    defer gpa.free(title);

    var phi = try Matrix(f64).init(nplane, sys.nbf, gpa);
    defer phi.deinit(gpa);

    var work_a = if (C_a) |mat| try Matrix(f64).init(nplane, mat.ncol(), gpa) else null;
    defer if (work_a) |*wa| wa.deinit(gpa);

    var work_b = if (C_b) |mat| try Matrix(f64).init(nplane, mat.ncol(), gpa) else null;
    defer if (work_b) |*wb| wb.deinit(gpa);

    const has_a_col = if (C_a != null and C_b != null) try hasNonzeroColumns(C_a.?, gpa) else null;
    defer if (has_a_col) |ac| gpa.free(ac);

    const has_b_col = if (C_a != null and C_b != null) try hasNonzeroColumns(C_b.?, gpa) else null;
    defer if (has_b_col) |bc| gpa.free(bc);

    const rho_row = if (payload == .density) try gpa.alloc(f64, nz) else null;
    defer if (rho_row) |r| gpa.free(r);

    var file = try std.Io.Dir.cwd().createFile(io, path, .{});
    defer file.close(io);

    var buffer: [65536]u8 = undefined;
    var writer = file.writer(io, &buffer);

    try writeCubeHeader(T, &writer, title, box, sys, mo_ids);

    for (0..box.dims[0]) |ix| {
        const x = box.origin[0] + @as(f64, @floatFromInt(ix)) * box.spacing;

        libint.libint_evaluate_basis_plane(phi.data.ptr, x, box.origin[1], box.origin[2], box.spacing, ny, nz, sys.ptr, nthreads);

        if (C_a) |mat| gemm(f64, &work_a.?, phi, mat, 1, 0, false, false);
        if (C_b) |mat| gemm(f64, &work_b.?, phi, mat, 1, 0, false, false);

        if (work_a != null and work_b != null) {
            for (0..nplane) |p| for (0..ncol) |j| {
                if (!has_a_col.?[j]) {
                    work_a.?.ptr(p, j).* = work_b.?.at(p, j);
                }

                if (has_a_col.?[j] and has_b_col.?[j]) {
                    work_a.?.ptr(p, j).* = std.math.hypot(work_a.?.at(p, j), work_b.?.at(p, j));
                }
            };
        }

        const work_out = if (work_a) |wa| wa else work_b.?;

        for (0..ny) |iy| {
            if (rho_row) |r| {
                for (0..nz) |iz| r[iz] = dot(f64, phi.row(iy * nz + iz), work_out.row(iy * nz + iz));

                try writeCubeRow(&writer, r);
            }

            if (rho_row == null) {
                const stride = nz * ncol;

                try writeCubeRow(&writer, work_out.data[iy * stride .. (iy + 1) * stride]);
            }
        }
    }

    try writer.interface.flush();
}

/// Identifies which columns of a coefficient matrix contain any nonzero entry.
fn hasNonzeroColumns(mat: Matrix(f64), gpa: Allocator) ![]bool {
    const flags = try gpa.alloc(bool, mat.ncol());

    for (0..mat.ncol()) |j| {
        flags[j] = false;

        for (0..mat.nrow()) |mu| if (mat.at(mu, j) != 0.0) {
            flags[j] = true;

            break;
        };
    }

    return flags;
}

/// Writes the standard Gaussian cube header, grid axes, nuclear coordinates in Bohr, and optional multi-MO indices.
fn writeCubeHeader(comptime T: type, writer: anytype, title: []const u8, box: GridBox, sys: MolecularSystem(T), mo_ids: ?[]const u32) !void {
    const nat: i64 = @intCast(sys.atoms.len);

    const signed_nat = if (mo_ids != null and mo_ids.?.len > 1) -nat else nat;

    try writer.interface.print("ZINQ CUBE FILE\n{s}\n", .{title});

    try writer.interface.print("{d:5} {d:12.6} {d:12.6} {d:12.6}\n", .{ signed_nat, box.origin[0], box.origin[1], box.origin[2] });

    try writer.interface.print("{d:5} {d:12.6} {d:12.6} {d:12.6}\n", .{ box.dims[0], box.spacing, 0, 0 });
    try writer.interface.print("{d:5} {d:12.6} {d:12.6} {d:12.6}\n", .{ box.dims[1], 0, box.spacing, 0 });
    try writer.interface.print("{d:5} {d:12.6} {d:12.6} {d:12.6}\n", .{ box.dims[2], 0, 0, box.spacing });

    for (0..sys.atoms.len) |i| {
        const z = sys.atoms[i];

        const c1 = sys.coors[3 * i + 0];
        const c2 = sys.coors[3 * i + 1];
        const c3 = sys.coors[3 * i + 2];

        try writer.interface.print("{d:5} {d:12.6} {d:12.6} {d:12.6} {d:12.6}\n", .{ z, @as(f64, @floatFromInt(z)), c1, c2, c3 });
    }

    if (mo_ids) |ids| if (ids.len > 1) {
        try writer.interface.print("{d:5}", .{ids.len});

        for (ids, 0..) |id, k| {
            try writer.interface.print("{s}{d:5}", .{ if (k > 0 and k % 9 == 0) "\n      " else " ", id });
        }

        try writer.interface.print("\n", .{});
    };
}

/// Writes a Z-line of scalar voxel entries wrapped at six values per line.
fn writeCubeRow(writer: anytype, values: []const f64) !void {
    for (values, 0..) |val, i| {
        const sep = if (i + 1 == values.len or (i + 1) % 6 == 0) "\n" else " ";

        try writer.interface.print("{e:13.5}{s}", .{ val, sep });
    }
}
