//! Redundant primitive internal coordinates (bonds, angles, linear bends, torsions) with the Wilson B-matrix and back-transformation.

const std = @import("std");

const Allocator = std.mem.Allocator;

const Matrix = @import("tensor.zig").Matrix;
const Vector = @import("tensor.zig").Vector;

const assembleMatrixFunction = @import("linear_algebra.zig").assembleMatrixFunction;
const dotSlice = @import("linear_algebra.zig").dotSlice;
const gemm = @import("linear_algebra.zig").gemm;
const gemv = @import("linear_algebra.zig").gemv;
const getBraggSlaterRadius = @import("molecular_grid.zig").getBraggSlaterRadius;
const syevd = @import("linear_algebra.zig").syevd;
const truncatedInv = @import("linear_algebra.zig").truncatedInv;

/// Atoms closer than this multiple of their summed Bragg-Slater radii are bonded.
const BOND_SCALE = 1.3;

/// Bond angles above this value (175 degrees) are replaced by two linear bends, since the angle derivative is singular at 180 degrees.
const LINEAR_ANGLE = 175.0 * std.math.pi / 180.0;

/// Eigenvalues of G = B B^T below this cutoff belong to redundant combinations and are discarded from the pseudoinverse.
const G_CUTOFF = 1e-8;

/// Largest number of iterations of the back-transformation before it falls back to the linear step.
const BACKTRANSFORM_ITERATIONS = 50;

/// RMS Cartesian change in bohr below which the iterative back-transformation of an internal step is converged.
const BACKTRANSFORM_THRESHOLD = 1e-7;

/// Primitive internal coordinate on up to four atoms with a fixed reference direction orthogonal to the axis for linear bends.
pub const Primitive = struct {
    kind: Kind,
    atoms: [4]usize,
    ref: [3]f64 = .{ 0, 0, 0 },
};

/// Redundant internal coordinate space holding the Wilson matrix B, the pseudoinverse of G = B B^T, its projector, and q at one geometry.
pub fn Space(comptime T: type) type {
    return struct {
        prims: []Primitive,

        B: Matrix(T),
        P: Matrix(T),
        q: Vector(T),

        Ginv: Matrix(T),

        rigid: usize = 0,

        /// Builds the primitives from the connectivity of the starting geometry and evaluates B, G^-, P, and q there.
        pub fn init(atoms: []const i32, coors: []const T, gpa: Allocator) !@This() {
            var self: @This() = undefined;

            self.prims = try build(T, atoms, coors, gpa);
            errdefer gpa.free(self.prims);

            const m, const n = .{ self.prims.len, coors.len };

            self.B = try Matrix(T).init(m, n, gpa);
            errdefer self.B.deinit(gpa);

            self.Ginv = try Matrix(T).init(m, m, gpa);
            errdefer self.Ginv.deinit(gpa);

            self.P = try Matrix(T).init(m, m, gpa);
            errdefer self.P.deinit(gpa);

            self.q = try Vector(T).init(m, gpa);
            errdefer self.q.deinit(gpa);

            try self.update(coors, gpa);

            return self;
        }

        /// Frees the primitives, the matrices, and the coordinate values.
        pub fn deinit(self: *@This(), gpa: Allocator) void {
            gpa.free(self.prims);

            self.B.deinit(gpa);
            self.P.deinit(gpa);
            self.q.deinit(gpa);

            self.Ginv.deinit(gpa);
        }

        /// Returns true when the rank of G, the trace of P, reaches the internal degrees of freedom: 3N - rigid, 0 for an atom.
        pub fn complete(self: @This(), coors: []const T) bool {
            const natom = coors.len / 3;

            if (natom < 2) return true;

            var rank: T = 0;

            for (0..self.prims.len) |j| rank += self.P.at(j, j);

            return @round(rank) + @as(T, @floatFromInt(self.rigid)) >= @as(T, @floatFromInt(3 * natom));
        }

        /// Projects an internal displacement onto the space realizable by Cartesian displacements, dq <- P dq with P = G G^-.
        pub fn project(self: @This(), dq: *Vector(T), gpa: Allocator) !void {
            var t = try dq.clone(gpa);
            defer t.deinit(gpa);

            gemv(T, dq, self.P, t, 1, 0, false);
        }

        /// Transforms the Cartesian gradient into the internal gradient g_q = G^- B g_x.
        pub fn gradient(self: @This(), gx: []const T, gq: *Vector(T), gpa: Allocator) !void {
            var t = try Vector(T).init(self.prims.len, gpa);
            defer t.deinit(gpa);

            gemv(T, &t, self.B, Vector(T).fromSlice(@constCast(gx)), 1, 0, false);

            gemv(T, gq, self.Ginv, t, 1, 0, false);
        }

        /// Writes the internal coordinate differences a - b, wrapping dihedral differences into (-pi, pi].
        pub fn difference(self: @This(), d: []T, a: []const T, b: []const T) void {
            for (self.prims, d, a, b) |p, *dj, aj, bj| {
                dj.* = if (p.kind == .dihedral or p.kind == .improper) wrapAngle(T, aj - bj) else aj - bj;
            }
        }

        /// Returns true when a bond angle opened beyond 175 degrees, where its B row turns singular and the primitives must be rebuilt.
        pub fn crossedLinear(self: @This()) bool {
            for (self.prims, self.q.data) |p, qj| if (p.kind == .angle and qj >= LINEAR_ANGLE) return true;

            return false;
        }

        /// Realizes dq by iterating x += B^T G^- (q0 + dq - q(x)) with B fixed at x0, returning false if it fell back to the linear step.
        pub fn displace(self: @This(), coors: []T, dq: Vector(T), gpa: Allocator) !bool {
            var r = try dq.clone(gpa);
            defer r.deinit(gpa);

            var t = try Vector(T).init(self.prims.len, gpa);
            defer t.deinit(gpa);

            var dx = try Vector(T).init(coors.len, gpa);
            defer dx.deinit(gpa);

            const x_lin = try gpa.alloc(T, coors.len);
            defer gpa.free(x_lin);

            var rms_old = std.math.inf(T);

            for (0..BACKTRANSFORM_ITERATIONS) |iter| {
                gemv(T, &t, self.Ginv, r, 1, 0, false);

                gemv(T, &dx, self.B, t, 1, 0, true);

                for (coors, dx.data) |*x, d| x.* += d;

                const rms = @sqrt(dotSlice(T, dx.data, dx.data) / @as(T, @floatFromInt(coors.len)));

                if (iter == 0) @memcpy(x_lin, coors);

                if (rms < BACKTRANSFORM_THRESHOLD) return true;

                if (rms > rms_old) break;

                rms_old = rms;

                for (self.prims, t.data) |p, *tj| tj.* = value(T, p, coors);

                self.difference(r.data, t.data, self.q.data);

                for (r.data, dq.data) |*rj, dqj| rj.* = dqj - rj.*;
            }

            @memcpy(coors, x_lin);

            return false;
        }

        /// Evaluates q, B, the pseudoinverse G^-, and the projector P = G G^- at the given geometry.
        pub fn update(self: *@This(), coors: []const T, gpa: Allocator) !void {
            const m = self.prims.len;

            for (self.prims, 0..) |p, i| {
                self.q.data[i] = value(T, p, coors);

                bRow(T, p, coors, self.B.rowSlice(i));
            }

            self.rigid = try projectRigid(T, coors, self.B, gpa);

            if (m == 0) return;

            var G = try Matrix(T).init(m, m, gpa);
            defer G.deinit(gpa);

            var U = try Matrix(T).init(m, m, gpa);
            defer U.deinit(gpa);

            var W = try Vector(T).init(m, gpa);
            defer W.deinit(gpa);

            gemm(T, &G, self.B, self.B, 1, 0, false, true);

            try syevd(T, &W, &U, G);

            try assembleMatrixFunction(T, &self.Ginv, U, W, truncatedInv(T), G_CUTOFF, gpa);

            try assembleMatrixFunction(T, &self.P, U, W, truncatedUnit(T), G_CUTOFF, gpa);
        }
    };
}

/// Kind of a primitive internal coordinate.
const Kind = enum { bond, angle, linear_bend, dihedral, improper };

/// Removes the rigid components from a Cartesian vector with the orthonormal rigid basis of rigidBasis, v <- (1 - E E^T) v.
pub fn removeRigid(comptime T: type, v: []T, basis: []const T, count: usize) void {
    for (0..count) |l| orthogonalize(T, v, basis[l * v.len .. (l + 1) * v.len]);
}

/// Writes the orthonormal infinitesimal translations and rotations about the centroid into basis (6 x 3N) and returns their number.
pub fn rigidBasis(comptime T: type, coors: []const T, basis: []T) usize {
    const n = coors.len;

    var center: [3]T = .{ 0, 0, 0 };

    for (0..n / 3) |i| center = add(T, center, scale(T, pos(T, coors, i), 3 / @as(T, @floatFromInt(n))));

    var count: usize = 0;

    for (0..6) |k| {
        const e = basis[count * n .. (count + 1) * n];

        for (0..n / 3) |i| {
            var axis: [3]T = .{ 0, 0, 0 };

            axis[k % 3] = 1;

            const v = if (k < 3) axis else cross(T, axis, sub(T, pos(T, coors, i), center));

            @memcpy(e[3 * i .. 3 * i + 3], &v);
        }

        for (0..count) |l| orthogonalize(T, e, basis[l * n .. (l + 1) * n]);

        const len = @sqrt(dotSlice(T, e, e));

        if (len < 1e-6) continue;

        for (e) |*x| x.* /= len;

        count += 1;
    }

    return count;
}

/// Builds bonds from Bragg-Slater radii, links fragments by their closest contacts, and adds angles, linear bends, and torsions.
fn build(comptime T: type, atoms: []const i32, coors: []const T, gpa: Allocator) ![]Primitive {
    const n = atoms.len;

    const adj = try gpa.alloc(bool, n * n);
    defer gpa.free(adj);

    const frag = try gpa.alloc(usize, n);
    defer gpa.free(frag);

    for (0..n) |i| for (0..n) |j| {
        const radii = getBraggSlaterRadius(T, @intCast(atoms[i])) + getBraggSlaterRadius(T, @intCast(atoms[j]));

        adj[i * n + j] = i != j and distance(T, coors, i, j) < BOND_SCALE * radii;
    };

    while (labelFragments(adj, frag) > 1) linkFragments(T, coors, adj, frag);

    var prims: std.ArrayList(Primitive) = .empty;
    errdefer prims.deinit(gpa);

    for (0..n) |a| for (a + 1..n) |b| if (adj[a * n + b]) try prims.append(gpa, .{ .kind = .bond, .atoms = .{ a, b, 0, 0 } });

    for (0..n) |b| for (0..n) |a| for (a + 1..n) |c| if (adj[b * n + a] and adj[b * n + c]) try appendAngle(T, &prims, coors, a, b, c, gpa);

    for (0..n) |b| for (b + 1..n) |c| if (adj[b * n + c]) try appendDihedrals(T, &prims, coors, adj, b, c, gpa);

    for (0..n) |b| try appendImproper(T, &prims, coors, adj, b, gpa);

    return prims.toOwnedSlice(gpa);
}

/// Evaluates a primitive: bond length, bond angle, linear bend w.(u + v), or signed dihedral or improper angle in (-pi, pi].
fn value(comptime T: type, p: Primitive, coors: []const T) T {
    const a, const b, const c, const d = positions(T, p, coors);

    return switch (p.kind) {
        .bond => norm(T, sub(T, a, b)),
        .angle => std.math.acos(std.math.clamp(dot(T, unit(T, sub(T, a, b)), unit(T, sub(T, c, b))), -1, 1)),
        .linear_bend => dot(T, ref(T, p), add(T, unit(T, sub(T, a, b)), unit(T, sub(T, c, b)))),
        .dihedral, .improper => blk: {
            const F, const G, const H = .{ sub(T, a, b), sub(T, b, c), sub(T, d, c) };

            const A, const Bv = .{ cross(T, F, G), cross(T, H, G) };

            break :blk std.math.atan2(dot(T, cross(T, Bv, A), G) / norm(T, G), dot(T, A, Bv));
        },
    };
}

/// Writes the Wilson B-matrix row dq/dx of a primitive, using the Blondel-Karplus dihedral derivatives, and zero at singular geometries.
fn bRow(comptime T: type, p: Primitive, coors: []const T, row: []T) void {
    @memset(row, 0);

    const a, const b, const c, const d = positions(T, p, coors);

    switch (p.kind) {
        .bond => {
            const u = unit(T, sub(T, a, b));

            scatter(T, row, p, .{ u, scale(T, u, -1), .{ 0, 0, 0 }, .{ 0, 0, 0 } }, 2);
        },
        .angle => {
            const Ru, const Rv = .{ norm(T, sub(T, a, b)), norm(T, sub(T, c, b)) };

            const u, const v = .{ scale(T, sub(T, a, b), 1 / Ru), scale(T, sub(T, c, b), 1 / Rv) };

            const cos = dot(T, u, v);
            const sin = @sqrt(@max(0, 1 - cos * cos));

            if (sin < 1e-8) return;

            const da = scale(T, sub(T, scale(T, u, cos), v), 1 / (Ru * sin));
            const dc = scale(T, sub(T, scale(T, v, cos), u), 1 / (Rv * sin));

            scatter(T, row, p, .{ da, scale(T, add(T, da, dc), -1), dc, .{ 0, 0, 0 } }, 3);
        },
        .linear_bend => {
            const w = ref(T, p);

            const Ru, const Rv = .{ norm(T, sub(T, a, b)), norm(T, sub(T, c, b)) };

            const u, const v = .{ scale(T, sub(T, a, b), 1 / Ru), scale(T, sub(T, c, b), 1 / Rv) };

            const da = scale(T, sub(T, w, scale(T, u, dot(T, w, u))), 1 / Ru);
            const dc = scale(T, sub(T, w, scale(T, v, dot(T, w, v))), 1 / Rv);

            scatter(T, row, p, .{ da, scale(T, add(T, da, dc), -1), dc, .{ 0, 0, 0 } }, 3);
        },
        .dihedral, .improper => {
            const F, const G, const H = .{ sub(T, a, b), sub(T, b, c), sub(T, d, c) };

            const A, const Bv, const g = .{ cross(T, F, G), cross(T, H, G), norm(T, G) };

            const A2, const B2 = .{ dot(T, A, A), dot(T, Bv, Bv) };

            if (A2 < 1e-12 or B2 < 1e-12) return;

            const dF, const dH = .{ scale(T, A, -g / A2), scale(T, Bv, g / B2) };

            const dG = sub(T, scale(T, A, dot(T, F, G) / (A2 * g)), scale(T, Bv, dot(T, H, G) / (B2 * g)));

            scatter(T, row, p, .{ dF, sub(T, dG, dF), sub(T, scale(T, dG, -1), dH), dH }, 4);
        },
    }
}

/// Appends the bond angle a-b-c, or two linear bends with orthogonal reference directions when the angle exceeds 175 degrees.
fn appendAngle(comptime T: type, prims: *std.ArrayList(Primitive), coors: []const T, a: usize, b: usize, c: usize, gpa: Allocator) !void {
    const angle: Primitive = .{ .kind = .angle, .atoms = .{ a, b, c, 0 } };

    if (value(T, angle, coors) < LINEAR_ANGLE) return prims.append(gpa, angle);

    const axis = unit(T, sub(T, pos(T, coors, c), pos(T, coors, a)));

    var e: [3]T = .{ 0, 0, 0 };

    e[std.mem.indexOfMin(T, &.{ @abs(axis[0]), @abs(axis[1]), @abs(axis[2]) })] = 1;

    const w1 = unit(T, sub(T, e, scale(T, axis, dot(T, e, axis))));

    for ([_][3]T{ w1, cross(T, axis, w1) }) |w| {
        try prims.append(gpa, .{ .kind = .linear_bend, .atoms = .{ a, b, c, 0 }, .ref = .{ w[0], w[1], w[2] } });
    }
}

/// Appends the dihedrals a-B-C-d around the bond b-c once per axis, where B and C end the linear chain through b-c, so its torsion is kept.
fn appendDihedrals(comptime T: type, prims: *std.ArrayList(Primitive), coors: []const T, adj: []const bool, b: usize, c: usize, gpa: Allocator) !void {
    const n = coors.len / 3;

    const left, const right = .{ chainEnd(T, coors, adj, c, b), chainEnd(T, coors, adj, b, c) };

    for (prims.items) |p| if (p.kind == .dihedral) {
        if (p.atoms[1] == left[1] and p.atoms[2] == right[1] or p.atoms[1] == right[1] and p.atoms[2] == left[1]) return;
    };

    for (0..n) |a| for (0..n) |d| {
        if (a == left[0] or d == right[0] or a == d or a == right[1] or d == left[1]) continue;

        if (!adj[left[1] * n + a] or !adj[right[1] * n + d]) continue;

        if (value(T, .{ .kind = .angle, .atoms = .{ a, left[1], left[0], 0 } }, coors) >= LINEAR_ANGLE) continue;

        if (value(T, .{ .kind = .angle, .atoms = .{ right[0], right[1], d, 0 } }, coors) >= LINEAR_ANGLE) continue;

        try prims.append(gpa, .{ .kind = .dihedral, .atoms = .{ a, left[1], right[1], d } });
    };
}

/// Appends the improper torsion a-b-c-d of a center b with exactly three neighbors, the out-of-plane motion that angles miss when planar.
fn appendImproper(comptime T: type, prims: *std.ArrayList(Primitive), coors: []const T, adj: []const bool, b: usize, gpa: Allocator) !void {
    const n = coors.len / 3;

    var nb: [3]usize = undefined;
    var count: usize = 0;

    for (0..n) |j| if (adj[b * n + j]) {
        if (count == 3) return;

        nb[count] = j;

        count += 1;
    };

    if (count != 3) return;

    const abc: Primitive = .{ .kind = .angle, .atoms = .{ nb[0], b, nb[1], 0 } };
    const bcd: Primitive = .{ .kind = .angle, .atoms = .{ b, nb[1], nb[2], 0 } };
    const abd: Primitive = .{ .kind = .angle, .atoms = .{ nb[1], b, nb[2], 0 } };

    if (value(T, abc, coors) >= LINEAR_ANGLE or value(T, bcd, coors) >= LINEAR_ANGLE or value(T, abd, coors) >= LINEAR_ANGLE) return;

    try prims.append(gpa, .{ .kind = .improper, .atoms = .{ nb[0], b, nb[1], nb[2] } });
}

/// Walks from the bond prev-cur across two-coordinate linear atoms and returns the last chain atom before the end and the end itself.
fn chainEnd(comptime T: type, coors: []const T, adj: []const bool, prev: usize, cur: usize) [2]usize {
    const n = coors.len / 3;

    var inner, var end = .{ prev, cur };

    for (0..n) |_| {
        var deg: usize, var next: usize = .{ 0, n };

        for (0..n) |x| if (adj[end * n + x]) {
            deg += 1;

            if (x != inner) next = x;
        };

        if (deg != 2 or next == n) return .{ inner, end };

        if (value(T, .{ .kind = .angle, .atoms = .{ inner, end, next, 0 } }, coors) < LINEAR_ANGLE) return .{ inner, end };

        inner, end = .{ end, next };
    }

    return .{ inner, end };
}

/// Labels the connected components of the bond graph by flood fill and returns their number.
fn labelFragments(adj: []const bool, frag: []usize) usize {
    const n = frag.len;

    @memset(frag, n);

    var count: usize = 0;

    for (0..n) |seed| if (frag[seed] == n) {
        frag[seed] = count;

        var changed = true;

        while (changed) {
            changed = false;

            for (0..n) |i| for (0..n) |j| if (frag[i] == count and adj[i * n + j] and frag[j] != count) {
                frag[j], changed = .{ count, true };
            };
        }

        count += 1;
    };

    return count;
}

/// Bonds the closest pair of atoms in different fragments, which joins two fragments through their strongest contact.
fn linkFragments(comptime T: type, coors: []const T, adj: []bool, frag: []const usize) void {
    const n = frag.len;

    var rmin, var imin, var jmin = .{ std.math.inf(T), @as(usize, 0), @as(usize, 0) };

    for (0..n) |i| for (0..n) |j| if (frag[i] != frag[j] and distance(T, coors, i, j) < rmin) {
        rmin, imin, jmin = .{ distance(T, coors, i, j), i, j };
    };

    adj[imin * n + jmin], adj[jmin * n + imin] = .{ true, true };
}

/// Removes infinitesimal rigid translations and rotations from every B row and returns the number of projected rigid modes.
fn projectRigid(comptime T: type, coors: []const T, B: Matrix(T), gpa: Allocator) !usize {
    const n = coors.len;

    const basis = try gpa.alloc(T, 6 * n);
    defer gpa.free(basis);

    const count = rigidBasis(T, coors, basis);

    for (0..B.nrow()) |i| for (0..count) |l| orthogonalize(T, B.rowSlice(i), basis[l * n .. (l + 1) * n]);

    return count;
}

/// Returns the scalar map w -> 1 for w above the cutoff and zero otherwise, the eigenvalue kernel of the projector G G^-.
fn truncatedUnit(comptime T: type) fn (T, T) T {
    return struct {
        fn f(w: T, cutoff: T) T {
            return if (w > cutoff) 1 else 0;
        }
    }.f;
}

/// Removes from a vector its component along a unit vector, v <- v - (v.e) e.
fn orthogonalize(comptime T: type, v: []T, e: []const T) void {
    const c = dotSlice(T, v, e);

    for (v, e) |*x, ej| x.* -= c * ej;
}

/// Adds the per-atom derivative vectors of a primitive into the B-matrix row at the Cartesian components of its atoms.
fn scatter(comptime T: type, row: []T, p: Primitive, grads: [4][3]T, count: usize) void {
    for (0..count) |k| for (0..3) |l| {
        row[3 * p.atoms[k] + l] += grads[k][l];
    };
}

/// Wraps an angle difference into the interval (-pi, pi].
fn wrapAngle(comptime T: type, x: T) T {
    return x - 2 * std.math.pi * @ceil((x - std.math.pi) / (2 * std.math.pi));
}

/// Returns the linear bend reference direction in the working precision.
fn ref(comptime T: type, p: Primitive) [3]T {
    return .{ @floatCast(p.ref[0]), @floatCast(p.ref[1]), @floatCast(p.ref[2]) };
}

/// Returns the position vectors of the four atom slots of a primitive.
fn positions(comptime T: type, p: Primitive, coors: []const T) [4][3]T {
    return .{ pos(T, coors, p.atoms[0]), pos(T, coors, p.atoms[1]), pos(T, coors, p.atoms[2]), pos(T, coors, p.atoms[3]) };
}

/// Returns the position vector of an atom from the flat coordinate array.
fn pos(comptime T: type, coors: []const T, i: usize) [3]T {
    return .{ coors[3 * i], coors[3 * i + 1], coors[3 * i + 2] };
}

/// Returns the distance between two atoms.
fn distance(comptime T: type, coors: []const T, i: usize, j: usize) T {
    return norm(T, sub(T, pos(T, coors, i), pos(T, coors, j)));
}

/// Returns the sum of two 3-vectors.
fn add(comptime T: type, a: [3]T, b: [3]T) [3]T {
    return .{ a[0] + b[0], a[1] + b[1], a[2] + b[2] };
}

/// Returns the difference of two 3-vectors.
fn sub(comptime T: type, a: [3]T, b: [3]T) [3]T {
    return .{ a[0] - b[0], a[1] - b[1], a[2] - b[2] };
}

/// Returns a 3-vector multiplied by a scalar.
fn scale(comptime T: type, a: [3]T, s: T) [3]T {
    return .{ s * a[0], s * a[1], s * a[2] };
}

/// Returns the dot product of two 3-vectors.
fn dot(comptime T: type, a: [3]T, b: [3]T) T {
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
}

/// Returns the cross product of two 3-vectors.
fn cross(comptime T: type, a: [3]T, b: [3]T) [3]T {
    return .{ a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0] };
}

/// Returns the Euclidean norm of a 3-vector.
fn norm(comptime T: type, a: [3]T) T {
    return @sqrt(dot(T, a, a));
}

/// Returns the unit vector along a 3-vector.
fn unit(comptime T: type, a: [3]T) [3]T {
    return scale(T, a, 1 / norm(T, a));
}
