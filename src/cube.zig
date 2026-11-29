//! Evaluates molecular orbitals and electron densities on 3D Cartesian grids and exports Gaussian cube files.

const std = @import("std");

const libint = @import("cimport.zig").libint;

const Allocator = std.mem.Allocator;

const Matrix = @import("tensor.zig").Matrix;
const MolecularSystem = @import("molecular_system.zig").MolecularSystem;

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
    orbitals: struct {
        a: ?Matrix(f64) = null,
        b: ?Matrix(f64) = null,

        has_a: ?[]const bool = null,
        has_b: ?[]const bool = null,

        ids: []const u32,
    },
};

/// Stores spatial alpha (a) and beta (b) orbital coefficient blocks and per-column spin flags.
const OrbitalMatrices = struct {
    a: ?Matrix(f64) = null,
    b: ?Matrix(f64) = null,

    has_a: ?[]bool = null,
    has_b: ?[]bool = null,

    /// Frees allocated alpha and beta spatial orbital coefficient matrices and spin flags.
    fn deinit(self: *@This(), gpa: Allocator) void {
        if (self.a) |*mat| mat.deinit(gpa);
        if (self.b) |*mat| mat.deinit(gpa);

        if (self.has_a) |flags| gpa.free(flags);
        if (self.has_b) |flags| gpa.free(flags);
    }
};

/// Manages a batch of open buffered Gaussian cube file writers sharing one volumetric AO evaluation pass.
const CubeWriterPool = struct {
    writers: []std.Io.File.Writer,

    files: []std.Io.File,
    buffers: [][65536]u8,

    open_count: usize,

    /// Opens output files, initializes buffered writers, and writes Gaussian cube headers for a batch.
    fn init(comptime T: type, io: std.Io, paths: []const []const u8, box: GridBox, sys: MolecularSystem(T), mo_ids: ?[]const u32, gpa: Allocator) !@This() {
        const files = try gpa.alloc(std.Io.File, paths.len);
        errdefer gpa.free(files);

        const buffers = try gpa.alloc([65536]u8, paths.len);
        errdefer gpa.free(buffers);

        const writers = try gpa.alloc(std.Io.File.Writer, paths.len);
        errdefer gpa.free(writers);

        var pool: @This() = .{ .files = files, .buffers = buffers, .writers = writers, .open_count = 0 };
        errdefer pool.deinit(io, gpa);

        for (paths, 0..) |path, j| {
            files[j] = try std.Io.Dir.cwd().createFile(io, path, .{});
            pool.open_count += 1;

            writers[j] = files[j].writer(io, &buffers[j]);

            const single_id: ?[]const u32 = if (mo_ids) |ids| (if (paths.len > 1) ids[j .. j + 1] else ids) else null;

            try writeCubeHeader(T, &writers[j], box, sys, single_id);
        }

        return pool;
    }

    /// Closes all open cube files and releases writer buffer allocations.
    fn deinit(self: *@This(), io: std.Io, gpa: Allocator) void {
        for (0..self.open_count) |j| self.files[j].close(io);

        gpa.free(self.writers);
        gpa.free(self.buffers);

        gpa.free(self.files);
    }

    /// Flushes all buffered cube file writers in the batch to disk.
    fn flushAll(self: *@This()) !void {
        for (self.writers) |*w| try w.interface.flush();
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

        try writeCubeBatch(T, io, &.{path}, box, sys, nthreads, .{ .density = P_tot }, gpa);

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

/// Exports selected molecular orbitals either into one multi-MO cube file or batched per-orbital cube files.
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

        const payload: CubePayload = .{
            .orbitals = .{ .a = C_sel.a, .b = C_sel.b, .has_a = C_sel.has_a, .has_b = C_sel.has_b, .ids = indices },
        };

        return try writeCubeBatch(T, io, &.{orb.path}, box, sys, nthreads, payload, gpa);
    }

    const ext, const max_batch = .{ std.fs.path.extension(orb.path), 64 };

    var start: usize, const stem = .{ 0, orb.path[0 .. orb.path.len - ext.len] };

    while (start < indices.len) {
        const end = @min(start + max_batch, indices.len);

        const batch_ids = indices[start..end];

        var C_batch = try buildSpatialOrbitals(T, C_mo, sys.nbf, batch_ids, gpa);
        defer C_batch.deinit(gpa);

        const paths = try gpa.alloc([]u8, batch_ids.len);

        var built: usize = 0;

        defer {
            for (0..built) |j| gpa.free(paths[j]);

            gpa.free(paths);
        }

        for (batch_ids, 0..) |idx, j| {
            paths[j] = try std.fmt.allocPrint(gpa, "{s}_{d}{s}", .{ stem, idx, ext });

            built += 1;
        }

        const payload: CubePayload = .{
            .orbitals = .{ .a = C_batch.a, .b = C_batch.b, .has_a = C_batch.has_a, .has_b = C_batch.has_b, .ids = batch_ids },
        };

        try writeCubeBatch(T, io, paths, box, sys, nthreads, payload, gpa);

        start = end;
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

    const has_a_flags = if (gen) try gpa.alloc(bool, cols.len) else null;
    errdefer if (has_a_flags) |f| gpa.free(f);

    const has_b_flags = if (gen) try gpa.alloc(bool, cols.len) else null;
    errdefer if (has_b_flags) |f| gpa.free(f);

    for (cols, 0..) |c_idx, j| {
        var has_a, var has_b = .{ !gen, false };

        if (gen) {
            for (0..nbf) |mu| {
                if (@abs(@as(f64, @floatCast(src.at(mu, c_idx)))) > 1e-12) has_a = true;

                if (@abs(@as(f64, @floatCast(src.at(nbf + mu, c_idx)))) > 1e-12) has_b = true;
            }

            has_a_flags.?[j], has_b_flags.?[j] = .{ has_a, has_b };
        }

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

    return .{ .a = C_a, .b = C_b, .has_a = has_a_flags, .has_b = has_b_flags };
}

/// Evaluates volumetric density or MO fields plane-by-plane in parallel and streams one or more Gaussian cube files.
fn writeCubeBatch(comptime T: type, io: std.Io, paths: []const []const u8, box: GridBox, sys: MolecularSystem(T), nthreads: usize, payload: CubePayload, gpa: Allocator) !void {
    const ny, const nz = .{ box.dims[1], box.dims[2] };

    const nplane = ny * nz;

    const C_a, const C_b, const has_a, const has_b, const mo_ids = switch (payload) {
        .density => |P_tot| .{
            @as(?Matrix(f64), P_tot),

            @as(?Matrix(f64), null),

            @as(?[]const bool, null),
            @as(?[]const bool, null),

            @as(?[]const u32, null),
        },
        .orbitals => |o| .{ o.a, o.b, o.has_a, o.has_b, @as(?[]const u32, o.ids) },
    };

    const ncol = if (C_a) |mat| mat.ncol() else C_b.?.ncol();

    var phi = try Matrix(f64).init(nplane, sys.nbf, gpa);
    defer phi.deinit(gpa);

    var work_a = if (C_a) |mat| try Matrix(f64).init(nplane, mat.ncol(), gpa) else null;
    defer if (work_a) |*wa| wa.deinit(gpa);

    var work_b = if (C_b) |mat| try Matrix(f64).init(nplane, mat.ncol(), gpa) else null;
    defer if (work_b) |*wb| wb.deinit(gpa);

    const row_buf = if (payload == .density or paths.len > 1) try gpa.alloc(f64, nz) else null;
    defer if (row_buf) |r| gpa.free(r);

    var pool = try CubeWriterPool.init(T, io, paths, box, sys, mo_ids, gpa);
    defer pool.deinit(io, gpa);

    for (0..box.dims[0]) |ix| {
        const x = box.origin[0] + @as(f64, @floatFromInt(ix)) * box.spacing;

        libint.libint_evaluate_basis_plane(phi.data.ptr, x, box.origin[1], box.origin[2], box.spacing, ny, nz, sys.ptr, nthreads);

        if (C_a) |mat| gemm(f64, &work_a.?, phi, mat, 1, 0, false, false);
        if (C_b) |mat| gemm(f64, &work_b.?, phi, mat, 1, 0, false, false);

        if (work_a != null and work_b != null) mergeSpinPlanes(&work_a.?, work_b.?, has_a.?, has_b.?);

        const work_out = if (work_a) |wa| wa else work_b.?;

        try emitCubePlane(&pool, phi, work_out, row_buf, payload == .density, ny, nz, ncol);
    }

    try pool.flushAll();
}

/// Combines alpha and beta orbital amplitudes across a plane for generalized spinor exports.
fn mergeSpinPlanes(work_a: *Matrix(f64), work_b: Matrix(f64), has_a: []const bool, has_b: []const bool) void {
    const nplane, const ncol = .{ work_a.nrow(), work_a.ncol() };

    for (0..nplane) |p| for (0..ncol) |j| {
        if (!has_a[j]) {
            work_a.ptr(p, j).* = work_b.at(p, j);
        }

        if (has_a[j] and has_b[j]) {
            work_a.ptr(p, j).* = std.math.hypot(work_a.at(p, j), work_b.at(p, j));
        }
    };
}

/// Formats and writes one YZ plane of density or molecular orbital values to the cube writer pool.
fn emitCubePlane(pool: *CubeWriterPool, phi: Matrix(f64), work_out: Matrix(f64), row_buf: ?[]f64, is_density: bool, ny: usize, nz: usize, ncol: usize) !void {
    for (0..ny) |iy| {
        if (is_density) {
            const r = row_buf.?;

            for (0..nz) |iz| r[iz] = rowDot(phi.row(iy * nz + iz).data, work_out.row(iy * nz + iz).data);

            try writeCubeRow(&pool.writers[0], r);
        }

        if (!is_density and pool.writers.len == 1) {
            const stride = nz * ncol;

            try writeCubeRow(&pool.writers[0], work_out.data[iy * stride .. (iy + 1) * stride]);
        }

        if (!is_density and pool.writers.len > 1) {
            const r = row_buf.?;

            for (pool.writers, 0..) |*w, j| {
                for (0..nz) |iz| r[iz] = work_out.at(iy * nz + iz, j);

                try writeCubeRow(w, r);
            }
        }
    }
}

/// Computes the inner product of two equal-length floating-point slices without CBLAS call overhead.
fn rowDot(a: []const f64, b: []const f64) f64 {
    var acc: f64 = 0.0;

    for (a, b) |x, y| acc += x * y;

    return acc;
}

/// Writes the standard Gaussian cube header, grid axes, nuclear coordinates in Bohr, and optional multi-MO indices.
fn writeCubeHeader(comptime T: type, writer: anytype, box: GridBox, sys: MolecularSystem(T), mo_ids: ?[]const u32) !void {
    const nat: i64 = @intCast(sys.atoms.len);

    const signed_nat = if (mo_ids != null and mo_ids.?.len > 1) -nat else nat;

    try writer.interface.writeAll("ZINQ CUBE FILE\n");

    if (mo_ids) |ids| {
        if (ids.len == 1) try writer.interface.print("MO {d}\n", .{ids[0]});

        if (ids.len > 1) try writer.interface.writeAll("MOLECULAR ORBITALS\n");
    }

    if (mo_ids == null) try writer.interface.writeAll("ELECTRON DENSITY (A.U.)\n");

    try writer.interface.print("{d:5} {d:12.6} {d:12.6} {d:12.6}\n", .{ signed_nat, box.origin[0], box.origin[1], box.origin[2] });

    try writer.interface.print("{d:5} {d:12.6} {d:12.6} {d:12.6}\n", .{ box.dims[0], box.spacing, 0, 0 });
    try writer.interface.print("{d:5} {d:12.6} {d:12.6} {d:12.6}\n", .{ box.dims[1], 0, box.spacing, 0 });
    try writer.interface.print("{d:5} {d:12.6} {d:12.6} {d:12.6}\n", .{ box.dims[2], 0, 0, box.spacing });

    for (0..sys.atoms.len) |i| {
        const z = sys.atoms[i];

        const c1: f64 = @floatCast(sys.coors[3 * i + 0]);
        const c2: f64 = @floatCast(sys.coors[3 * i + 1]);
        const c3: f64 = @floatCast(sys.coors[3 * i + 2]);

        try writer.interface.print("{d:5} {d:12.6} {d:12.6} {d:12.6} {d:12.6}\n", .{ z, @as(f64, @floatFromInt(z)), c1, c2, c3 });
    }

    if (mo_ids) |ids| if (ids.len > 1) {
        try writer.interface.print("{d:5}", .{ids.len});

        for (ids, 0..) |id, k| {
            try writer.interface.print("{s}{d:5}", .{ if (k > 0 and k % 9 == 0) "\n      " else " ", id });
        }

        try writer.interface.writeAll("\n");
    };
}

/// Formats and writes a Z-line of scalar voxel entries wrapped at six values per line.
fn writeCubeRow(writer: anytype, values: []const f64) !void {
    var out_buf: [4096]u8, var num_buf: [64]u8 = .{ undefined, undefined };

    var pos: usize = 0;

    for (values, 0..) |val, i| {
        const s = std.fmt.float.render(&num_buf, val, .{ .mode = .scientific, .precision = 5 }) catch unreachable;

        const pad = if (s.len < 13) 13 - s.len else 0;

        if (pos + pad + s.len + 1 > out_buf.len) {
            try writer.interface.writeAll(out_buf[0..pos]);

            pos = 0;
        }

        if (pad > 0) {
            @memset(out_buf[pos .. pos + pad], ' ');

            pos += pad;
        }

        @memcpy(out_buf[pos .. pos + s.len], s);

        pos += s.len;

        out_buf[pos] = if (i + 1 == values.len or (i + 1) % 6 == 0) '\n' else ' ';

        pos += 1;
    }

    if (pos > 0) try writer.interface.writeAll(out_buf[0..pos]);
}
