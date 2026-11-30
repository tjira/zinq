//! Evaluates molecular orbitals and electron densities on 3D Cartesian grids and exports Gaussian cube files.

const std = @import("std");

const libint = @import("cimport.zig").libint;

const Allocator = std.mem.Allocator;

const FileOutput = @import("read_write.zig").FileOutput;
const Matrix = @import("tensor.zig").Matrix;
const MolecularSystem = @import("molecular_system.zig").MolecularSystem;
const Stopwatch = @import("read_write.zig").Stopwatch;

const gemm = @import("linear_algebra.zig").gemm;
const printf = @import("read_write.zig").printf;
const suffixPath = @import("read_write.zig").suffixPath;

/// Options specifying the cube destination and whether to split files. Omit indices to export every molecular orbital.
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

/// Spatial AO coefficients of exported fields: MO columns C, or the density matrix P contracted as rho = phi^T P phi when ids is null.
const CubeField = struct {
    coef: Matrix(f64),
    ids: ?[]const u32 = null,
};

/// Manages a batch of open buffered Gaussian cube file writers sharing one volumetric AO evaluation pass.
const CubeWriterPool = struct {
    outputs: []FileOutput,

    open_count: usize,

    /// Opens output files, initializes buffered writers, and writes Gaussian cube headers for a batch.
    fn init(comptime T: type, io: std.Io, paths: []const []const u8, box: GridBox, sys: MolecularSystem(T), mo_ids: ?[]const u32, gpa: Allocator) !@This() {
        var pool: @This() = .{ .outputs = try gpa.alloc(FileOutput, paths.len), .open_count = 0 };
        errdefer pool.deinit(gpa);

        for (paths, pool.outputs, 0..) |path, *out, j| {
            try out.open(io, path);

            pool.open_count += 1;

            const ids: ?[]const u32 = if (mo_ids) |ids| (if (paths.len > 1) ids[j .. j + 1] else ids) else null;

            try writeCubeHeader(T, &out.writer.interface, box, sys, ids);
        }

        return pool;
    }

    /// Closes all open cube files and releases the heap-allocated buffered outputs.
    fn deinit(self: *@This(), gpa: Allocator) void {
        for (self.outputs[0..self.open_count]) |*out| out.close();

        gpa.free(self.outputs);
    }
};

/// Exports configured electron density and molecular orbital Gaussian cube files with optional timing logs.
pub fn exportCubes(comptime T: type, io: std.Io, cube: CubeWrite, sys: MolecularSystem(T), C_mo: Matrix(T), P_ao: Matrix(T), nthreads: usize, log: bool, gpa: Allocator) !void {
    if (cube.density == null and cube.orbitals == null) return;

    const box = computeGridBox(T, sys, cube.padding, cube.spacing);

    if (log) try printf(io, "\n", .{});

    if (cube.density) |path| {
        var sw = Stopwatch.init(io, log);

        try sw.begin("DENSITY EXPORT: ");

        var P = try foldSpinDensity(T, P_ao, sys.nbf, gpa);
        defer P.deinit(gpa);

        try writeCubeBatch(T, io, &.{path}, box, sys, .{ .coef = P }, nthreads, gpa);

        try sw.end();
    }

    if (cube.orbitals) |orb| {
        var sw = Stopwatch.init(io, log);

        try sw.begin("ORBITAL EXPORT: ");

        try exportOrbitalCubes(T, io, orb, box, sys, C_mo, nthreads, gpa);

        try sw.end();
    }
}

/// Computes the padded Cartesian grid origin and voxel dimensions in Bohr surrounding all molecular nuclei.
fn computeGridBox(comptime T: type, sys: MolecularSystem(T), padding: f64, spacing: f64) GridBox {
    var lo: [3]f64 = @splat(0 + std.math.inf(f64));
    var hi: [3]f64 = @splat(0 - std.math.inf(f64));

    for (0..sys.atoms.len) |i| for (0..3) |d| {
        lo[d] = @min(lo[d], @as(f64, @floatCast(sys.coors[3 * i + d])));
        hi[d] = @max(hi[d], @as(f64, @floatCast(sys.coors[3 * i + d])));
    };

    var box: GridBox = .{ .dims = undefined, .origin = undefined, .spacing = spacing };

    for (0..3) |d| {
        box.origin[d] = lo[d] - padding;

        box.dims[d] = @max(2, @as(usize, @intFromFloat(@ceil(((hi[d] + padding) - box.origin[d]) / spacing))) + 1);
    }

    return box;
}

/// Exports selected molecular orbitals into one multi-MO cube file or, when split, per-orbital files in batches of 64.
fn exportOrbitalCubes(comptime T: type, io: std.Io, orb: CubeOrbitalsOptions, box: GridBox, sys: MolecularSystem(T), C_mo: Matrix(T), nthreads: usize, gpa: Allocator) !void {
    const indices = orb.indices orelse try allOrbitalIndices(C_mo.ncol(), gpa);
    defer if (orb.indices == null) gpa.free(indices);

    for (indices) |idx| if (idx >= C_mo.ncol()) {
        std.log.err("ORBITAL INDEX '{d}' IS OUT OF RANGE FOR THE '{d}' AVAILABLE MOLECULAR ORBITALS", .{ idx, C_mo.ncol() });

        return error.InvalidInput;
    };

    const batch: usize, const single = .{ if (orb.split) 64 else indices.len, [_][]const u8{orb.path} };

    var start: usize = 0;

    while (start < indices.len) : (start += batch) {
        const ids = indices[start..@min(start + batch, indices.len)];

        var arena: std.heap.ArenaAllocator = .init(gpa);
        defer arena.deinit();

        var C = try foldSpinOrbitals(T, C_mo, sys.nbf, ids, gpa);
        defer C.deinit(gpa);

        const paths = if (orb.split) try splitPaths(orb.path, ids, arena.allocator()) else &single;

        try writeCubeBatch(T, io, paths, box, sys, .{ .coef = C, .ids = ids }, nthreads, gpa);
    }
}

/// Enumerates every molecular orbital coefficient column in its original order.
fn allOrbitalIndices(nmo: usize, gpa: Allocator) ![]u32 {
    const indices = try gpa.alloc(u32, nmo);

    for (indices, 0..) |*index, i| index.* = @intCast(i);

    return indices;
}

/// Builds per-orbital output paths by inserting the 1-based MO index, matching the cube header numbering, before the file extension.
fn splitPaths(path: []const u8, ids: []const u32, gpa: Allocator) ![]const []const u8 {
    const paths = try gpa.alloc([]const u8, ids.len);

    for (ids, paths) |id, *p| p.* = try suffixPath(gpa, path, "{d}", .{id + 1});

    return paths;
}

/// Builds the spatial total AO density P = P^aa + P^bb, folding the diagonal spin blocks of a generalized density.
fn foldSpinDensity(comptime T: type, P_ao: Matrix(T), nbf: usize, gpa: Allocator) !Matrix(f64) {
    const off: usize = if (P_ao.nrow() == 2 * nbf) nbf else 0;

    var P = try Matrix(f64).init(nbf, nbf, gpa);

    for (0..nbf) |mu| for (0..nbf) |nu| {
        P.ptr(mu, nu).* = @floatCast(P_ao.at(mu, nu));

        if (off > 0) P.ptr(mu, nu).* += @floatCast(P_ao.at(off + mu, off + nu));
    };

    return P;
}

/// Extracts spatial MO coefficients C^a + C^b for selected columns, exact for spinors of pure alpha or beta character.
fn foldSpinOrbitals(comptime T: type, C_mo: Matrix(T), nbf: usize, ids: []const u32, gpa: Allocator) !Matrix(f64) {
    const off: usize = if (C_mo.nrow() == 2 * nbf) nbf else 0;

    var C = try Matrix(f64).init(nbf, ids.len, gpa);

    for (ids, 0..) |idx, j| for (0..nbf) |mu| {
        C.ptr(mu, j).* = @floatCast(C_mo.at(mu, idx));

        if (off > 0) C.ptr(mu, j).* += @floatCast(C_mo.at(off + mu, idx));
    };

    return C;
}

/// Evaluates volumetric density or MO fields plane-by-plane in parallel and streams one or more Gaussian cube files.
fn writeCubeBatch(comptime T: type, io: std.Io, paths: []const []const u8, box: GridBox, sys: MolecularSystem(T), field: CubeField, nthreads: usize, gpa: Allocator) !void {
    const ny, const nz, const nplane = .{ box.dims[1], box.dims[2], box.dims[1] * box.dims[2] };

    const ncol = if (field.ids == null) 1 else field.coef.ncol();

    var phi = try Matrix(f64).init(nplane, sys.nbf, gpa);
    defer phi.deinit(gpa);

    var work = try Matrix(f64).init(nplane, field.coef.ncol(), gpa);
    defer work.deinit(gpa);

    var pool = try CubeWriterPool.init(T, io, paths, box, sys, field.ids, gpa);
    defer pool.deinit(gpa);

    for (0..box.dims[0]) |ix| {
        const x = box.origin[0] + @as(f64, @floatFromInt(ix)) * box.spacing;

        libint.libint_evaluate_basis_plane(phi.data.ptr, x, box.origin[1], box.origin[2], box.spacing, ny, nz, sys.ptr, nthreads);

        gemm(f64, &work, phi, field.coef, 1, 0, false, false);

        if (field.ids == null) for (0..nplane) |p| {
            work.data[p] = rowDot(phi.row(p).data, work.row(p).data);
        };

        for (0..ny) |iy| for (pool.outputs, 0..) |*out, j| {
            try writeCubeRow(&out.writer.interface, work.data[iy * nz * ncol + j .. (iy + 1) * nz * ncol], if (paths.len == 1) 1 else ncol);
        };
    }

    for (pool.outputs) |*out| try out.writer.interface.flush();
}

/// Computes the inner product of two equal-length floating-point slices without CBLAS call overhead.
fn rowDot(a: []const f64, b: []const f64) f64 {
    var acc: f64 = 0.0;

    for (a, b) |x, y| acc += x * y;

    return acc;
}

/// Writes the standard Gaussian cube header, grid axes, nuclear coordinates in Bohr, and optional 1-based multi-MO indices.
fn writeCubeHeader(comptime T: type, w: *std.Io.Writer, box: GridBox, sys: MolecularSystem(T), mo_ids: ?[]const u32) !void {
    const nat: i64 = @intCast(sys.atoms.len);

    const multi = mo_ids != null and mo_ids.?.len > 1;

    try w.writeAll("ZINQ CUBE FILE\n");

    if (mo_ids) |ids| {
        if (ids.len == 1) try w.print("MO {d}\n", .{ids[0] + 1});

        if (ids.len > 1) try w.writeAll("MOLECULAR ORBITALS\n");
    }

    if (mo_ids == null) try w.writeAll("ELECTRON DENSITY (A.U.)\n");

    try w.print("{d:5} {d:12.6} {d:12.6} {d:12.6}\n", .{ if (multi) -nat else nat, box.origin[0], box.origin[1], box.origin[2] });

    try w.print("{d:5} {d:12.6} {d:12.6} {d:12.6}\n", .{ box.dims[0], box.spacing, 0, 0 });
    try w.print("{d:5} {d:12.6} {d:12.6} {d:12.6}\n", .{ box.dims[1], 0, box.spacing, 0 });
    try w.print("{d:5} {d:12.6} {d:12.6} {d:12.6}\n", .{ box.dims[2], 0, 0, box.spacing });

    for (sys.atoms, 0..) |z, i| {
        const c: [3]f64 = .{ @floatCast(sys.coors[3 * i + 0]), @floatCast(sys.coors[3 * i + 1]), @floatCast(sys.coors[3 * i + 2]) };

        try w.print("{d:5} {d:12.6} {d:12.6} {d:12.6} {d:12.6}\n", .{ z, @as(f64, @floatFromInt(z)), c[0], c[1], c[2] });
    }

    if (multi) {
        try w.print("{d:5}", .{mo_ids.?.len});

        for (mo_ids.?, 0..) |id, k| try w.print("{s}{d:5}", .{ if (k > 0 and k % 9 == 0) "\n      " else " ", id + 1 });

        try w.writeAll("\n");
    }
}

/// Writes one Gaussian cube record of strided scalar voxel values in 13.5e format, wrapped at six values per line.
fn writeCubeRow(w: *std.Io.Writer, values: []const f64, stride: usize) !void {
    var k: usize = 0;

    while (k * stride < values.len) : (k += 1) {
        try w.print("{e:13.5}", .{values[k * stride]});

        try w.writeByte(if ((k + 1) % 6 == 0 or (k + 1) * stride >= values.len) '\n' else ' ');
    }
}
