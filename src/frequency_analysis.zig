//! Harmonic vibrational frequency analysis from molecular Hessians.

const std = @import("std");

const Allocator = std.mem.Allocator;

const Matrix = @import("tensor.zig").Matrix;
const MolecularSystem = @import("molecular_system.zig").MolecularSystem;
const Vector = @import("tensor.zig").Vector;

const centerOfMass = @import("rigid_body.zig").centerOfMass;
const gemm = @import("linear_algebra.zig").gemm;
const getMass = @import("constants.zig").getMass;
const inertiaTensor = @import("rigid_body.zig").inertiaTensor;
const isRotationalAxis = @import("rigid_body.zig").isRotationalAxis;
const printf = @import("read_write.zig").printf;
const rotationalAxes = @import("rigid_body.zig").rotationalAxes;
const syevd = @import("linear_algebra.zig").syevd;
const totalMass = @import("rigid_body.zig").totalMass;

const a0 = @import("constants.zig").a0;
const h = @import("constants.zig").h;
const kB = @import("constants.zig").kB;
const mu = @import("constants.zig").mu;
const R = @import("constants.zig").R;

const CAL2J = @import("constants.zig").CAL2J;
const AU2CM = @import("constants.zig").AU2CM;
const AU2K = @import("constants.zig").AU2K;
const CM2AU = @import("constants.zig").CM2AU;

/// Smallest harmonic wavenumber (cm^-1) counted as a vibration, separating the projected rigid-body modes from real vibrations.
pub const VIBRATION_MIN_CM = 1.0;

/// Largest reduced vibrational energy hbar omega / kT for which a mode is thermally populated, beyond which exp(-x) underflows.
const BOLTZMANN_EXPONENT_MAX = 100.0;

/// Norm below which a Gram-Schmidt orthogonalized rigid-body column is linearly dependent on the previous ones.
const COLUMN_NORM_MIN = 1e-6;

/// Largest distance in Bohr between a symmetry-transformed atom and its equivalent atom, tolerating slightly distorted geometries.
const SYMMETRY_TOLERANCE = 0.05;

/// Options for thermochemical analysis specifying the thermodynamic temperature and pressure.
pub const Options = struct {
    pressure: f64 = 101325.0,
    symmetry_number: ?u32 = null,
    temperature: f64 = 298.15,
};

/// Holds mass-weighted harmonic vibrational frequencies and corresponding normal mode eigenvectors.
pub fn NormalModes(comptime T: type) type {
    return struct {
        freqs: Vector(T),
        modes: Matrix(T),

        /// Deallocates memory associated with the normal mode frequencies and eigenvectors.
        pub fn deinit(self: *@This(), gpa: Allocator) void {
            self.freqs.deinit(gpa);
            self.modes.deinit(gpa);
        }
    };
}

/// Thermodynamic state functions derived from molecular partition functions under the RRHO approximation.
pub fn Thermochemistry(comptime T: type) type {
    return struct {
        N_symm: u32,

        E_thrm: T,
        E_zpve: T,
        G_corr: T,
        H_corr: T,
        M_mass: T,
        S_elec: T,
        S_rota: T,
        S_tran: T,
        S_vibr: T,
    };
}

/// Atomic masses, total mass, center of mass, and inertia tensor about the center of mass in amu and Bohr.
fn MassInertia(comptime T: type) type {
    return struct {
        masses: []T,

        total: T,

        com: [3]T,

        inertia: [9]T,

        /// Evaluates masses, center of mass, and the inertia tensor of a molecular geometry.
        fn init(sys: MolecularSystem(T), gpa: Allocator) !@This() {
            const masses = try gpa.alloc(T, sys.atoms.len);
            errdefer gpa.free(masses);

            for (sys.atoms, masses) |z, *m| m.* = try getMass(T, z);

            const com, const total = .{ centerOfMass(T, sys.coors, masses, 1), totalMass(T, masses, masses.len, 1) };

            return .{ .masses = masses, .total = total, .com = com, .inertia = inertiaTensor(T, sys.coors, masses, 1, com) };
        }

        /// Returns the position of atom a relative to the center of mass.
        fn relative(self: @This(), sys: MolecularSystem(T), a: usize) [3]T {
            return .{ sys.coors[3 * a] - self.com[0], sys.coors[3 * a + 1] - self.com[1], sys.coors[3 * a + 2] - self.com[2] };
        }
    };
}

/// Principal moments of inertia in ascending order and the principal axes as the columns of a row-major 3x3 matrix.
fn PrincipalAxes(comptime T: type) type {
    return struct {
        moments: [3]T,

        axes: [9]T,

        /// Diagonalizes the inertia tensor about the center of mass.
        fn init(inertia: [9]T) !@This() {
            var self: @This() = undefined;

            var I_copy = inertia;

            var moments, var axes = .{ Vector(T).fromSlice(&self.moments), Matrix(T).fromSlice(3, 3, &self.axes) };

            try syevd(T, &moments, &axes, Matrix(T).fromSlice(3, 3, &I_copy));

            return self;
        }

        /// Returns the velocity e_k x r of the point r under a unit angular velocity about principal axis k.
        fn rotation(self: @This(), k: usize, r: [3]T) [3]T {
            const e = [3]T{ self.axes[k], self.axes[3 + k], self.axes[6 + k] };

            return .{ e[1] * r[2] - e[2] * r[1], e[2] * r[0] - e[0] * r[2], e[0] * r[1] - e[1] * r[0] };
        }
    };
}

/// Calculates mass-weighted harmonic vibrational frequencies and projects out translations and rotations.
pub fn calculateHarmonicFrequencies(comptime T: type, hessian: Matrix(T), sys: MolecularSystem(T), gpa: Allocator) !Vector(T) {
    var nm = try calculateNormalModes(T, hessian, sys, gpa);
    defer nm.modes.deinit(gpa);

    return nm.freqs;
}

/// Calculates mass-weighted harmonic vibrational frequencies and normal modes with translations and rotations projected out.
pub fn calculateNormalModes(comptime T: type, hessian: Matrix(T), sys: MolecularSystem(T), gpa: Allocator) !NormalModes(T) {
    const n = 3 * sys.atoms.len;

    std.debug.assert(hessian.nrow() == n);

    const mi = try MassInertia(T).init(sys, gpa);
    defer gpa.free(mi.masses);

    var HM = try Matrix(T).init(n, n, gpa);
    defer HM.deinit(gpa);

    for (0..n) |r| for (0..n) |c| {
        HM.ptr(r, c).* = hessian.at(r, c) / @sqrt(mi.masses[r / 3] * mi.masses[c / 3]);
    };

    var U_tr = try Matrix(T).initZero(n, 6, gpa);
    defer U_tr.deinit(gpa);

    const pa = try PrincipalAxes(T).init(mi.inertia);

    var num_tr: usize = 0;

    for (0..6) |k| if (k < 3 or isRotationalAxis(T, pa.moments, k - 3)) {
        for (0..sys.atoms.len) |a| {
            const r, const sqm = .{ mi.relative(sys, a), @sqrt(mi.masses[a]) };

            const dir: [3]T = if (k < 3) .{ if (k == 0) 1 else 0, if (k == 1) 1 else 0, if (k == 2) 1 else 0 } else pa.rotation(k - 3, r);

            for (0..3) |c| U_tr.ptr(3 * a + c, num_tr).* = sqm * dir[c];
        }

        if (orthonormalizeColumn(T, &U_tr, num_tr)) num_tr += 1;
    };

    var P_mat = try Matrix(T).init(n, n, gpa);
    defer P_mat.deinit(gpa);

    for (0..n) |i| for (0..n) |j| {
        var sum: T = if (i == j) 1 else 0;

        for (0..num_tr) |k| sum -= U_tr.at(i, k) * U_tr.at(j, k);

        P_mat.ptr(i, j).* = sum;
    };

    var H_temp = try Matrix(T).init(n, n, gpa);
    defer H_temp.deinit(gpa);

    HM.symmetrize();

    gemm(T, &H_temp, P_mat, HM, 1, 0, false, false);
    gemm(T, &HM, H_temp, P_mat, 1, 0, false, false);

    var w = try Vector(T).init(n, gpa);
    errdefer w.deinit(gpa);

    var u = try Matrix(T).init(n, n, gpa);
    errdefer u.deinit(gpa);

    try syevd(T, &w, &u, HM);

    for (w.data) |*x| x.* = std.math.sign(x.*) * @sqrt(@abs(x.*));

    return .{ .freqs = w, .modes = u };
}

/// Evaluates thermodynamic state functions and partition functions under the ideal gas and RRHO approximations.
pub fn calculateThermochemistry(comptime T: type, opt: Options, sys: MolecularSystem(T), freqs: Vector(T), multiplicity: u32, gpa: Allocator) !Thermochemistry(T) {
    const temp, const pres = .{ opt.temperature, opt.pressure };

    if ((opt.symmetry_number orelse 1) == 0 or !std.math.isFinite(temp) or !(temp > 0) or !std.math.isFinite(pres) or !(pres > 0)) {
        return error.InvalidInput;
    }

    const mi = try MassInertia(T).init(sys, gpa);
    defer gpa.free(mi.masses);

    var I_tensor, var inertia_ev: [3]T, var inertia_vecs: [9]T = .{ mi.inertia, undefined, undefined };

    var ev, var evec = .{ Vector(T).fromSlice(&inertia_ev), Matrix(T).fromSlice(3, 3, &inertia_vecs) };

    try syevd(T, &ev, &evec, Matrix(T).fromSlice(3, 3, &I_tensor));

    const total_mass = mi.total;

    const conv_I = mu * a0 * a0;

    const I0 = inertia_ev[0] * conv_I;
    const I1 = inertia_ev[1] * conv_I;
    const I2 = inertia_ev[2] * conv_I;

    const N_symm = opt.symmetry_number orelse symmetryNumber(T, sys, mi, rotationalAxes(T, inertia_ev));

    var E_rot: T, var S_rota_over_kB: T, const sigma_rot: T = .{ 0, 0, @floatFromInt(N_symm) };

    if (sys.atoms.len > 1) {
        const is_linear = rotationalAxes(T, inertia_ev) < 3;

        if (is_linear) {
            E_rot, const I_lin = .{ temp / AU2K, (I1 + I2) / 2 };

            const q_rot = (8 * std.math.pi * std.math.pi * I_lin * kB * temp) / (h * h);

            if (q_rot > 0) S_rota_over_kB = @log(q_rot / sigma_rot) + 1;
        }

        if (!is_linear) {
            E_rot, const prefactor = .{ 1.5 * temp / AU2K, 8 * std.math.pi * std.math.pi * kB * temp / (h * h) };

            const q_rot = std.math.sqrt(std.math.pi) * std.math.sqrt(prefactor * prefactor * prefactor * I0 * I1 * I2);

            if (q_rot > 0) S_rota_over_kB = @log(q_rot / sigma_rot) + 1.5;
        }
    }

    const lambda_term = (2 * std.math.pi * total_mass * mu * kB * temp) / (h * h);

    var E_zpve: T, var E_vib: T, var S_vibr_over_kB: T = .{ 0, 0, 0 };

    const S_tran_over_kB = @log(std.math.pow(T, lambda_term, 1.5) * (kB * temp / pres)) + 2.5;

    for (0..freqs.length()) |i| {
        if (isVibration(T, freqs.at(i))) {
            const eps = AU2CM * freqs.at(i) * CM2AU;

            E_zpve += 0.5 * eps;

            const x = (eps * AU2K) / temp;

            if (x < BOLTZMANN_EXPONENT_MAX) {
                E_vib += eps / (@exp(x) - 1);

                S_vibr_over_kB += x / (@exp(x) - 1) - @log(1 - @exp(-x));
            }
        }
    }

    const S_elec_over_kB = @log(@as(T, @floatFromInt(@max(1, multiplicity))));

    const S_totl_over_kB = S_tran_over_kB + S_rota_over_kB + S_vibr_over_kB + S_elec_over_kB;

    const E_thrm = E_zpve + 1.5 * temp / AU2K + E_rot + E_vib;

    const H_corr = E_thrm + temp / AU2K;

    return .{
        .M_mass = total_mass,

        .N_symm = N_symm,
        .E_thrm = E_thrm,
        .E_zpve = E_zpve,
        .H_corr = H_corr,

        .G_corr = H_corr - (temp / AU2K) * S_totl_over_kB,

        .S_elec = S_elec_over_kB * R / CAL2J,
        .S_rota = S_rota_over_kB * R / CAL2J,
        .S_tran = S_tran_over_kB * R / CAL2J,
        .S_vibr = S_vibr_over_kB * R / CAL2J,
    };
}

/// Returns true if a mass-weighted harmonic frequency in sqrt(Eh/(amu a0^2)) is a real vibration above VIBRATION_MIN_CM.
pub fn isVibration(comptime T: type, freq: T) bool {
    return AU2CM * freq > VIBRATION_MIN_CM;
}

/// Formats and prints harmonic frequencies in wavenumbers (cm^-1) to the output stream.
pub fn printHarmonicFrequencies(comptime T: type, io: std.Io, freqs: Vector(T), method_str: []const u8) !void {
    try printf(io, "\n{s} HARMONIC VIBRATIONAL FREQUENCIES (cm^-1)\n", .{method_str});

    for (0..freqs.length()) |i| {
        try printf(io, "MODE {d:02}: {d:13.4}\n", .{ i + 1, AU2CM * freqs.at(i) });
    }
}

/// Formats and prints thermochemical properties and thermodynamic functions to the output stream.
pub fn printThermochemistry(comptime T: type, io: std.Io, opt: Options, th: Thermochemistry(T), energy: T, method_str: []const u8) !void {
    try printf(io, "\n{s} SYSTEM CONDITIONS\n", .{method_str});

    const fmt = "T_TEMP: {d:20.14} K\nP_PRES: {d:20.14} kPa\nM_MASS: {d:20.14} amu\n";

    try printf(io, fmt, .{ opt.temperature, opt.pressure / 1000, th.M_mass });

    try printf(io, "N_SYMM: {d:20}\n", .{th.N_symm});

    try printf(io, "\n{s} THERMAL CORRECTIONS\n", .{method_str});

    try printf(io, "E_ZPVE: {d:20.14} Eh\n", .{th.E_zpve});
    try printf(io, "E_THRM: {d:20.14} Eh\n", .{th.E_thrm});
    try printf(io, "H_CORR: {d:20.14} Eh\n", .{th.H_corr});
    try printf(io, "G_CORR: {d:20.14} Eh\n", .{th.G_corr});

    try printf(io, "\n{s} ENTROPIES (cal/(mol K))\n", .{method_str});

    try printf(io, "S_TRAN: {d:20.14}\n", .{th.S_tran});
    try printf(io, "S_ROTA: {d:20.14}\n", .{th.S_rota});
    try printf(io, "S_VIBR: {d:20.14}\n", .{th.S_vibr});
    try printf(io, "S_ELEC: {d:20.14}\n", .{th.S_elec});

    try printf(io, "S_TOTL: {d:20.14}\n", .{th.S_tran + th.S_rota + th.S_vibr + th.S_elec});

    try printf(io, "\n{s} SUM OF ELECTRONIC AND THERMAL ENERGIES\n", .{method_str});

    try printf(io, "E_ELEC: {d:20.14} Eh\n", .{energy});
    try printf(io, "E_ZERO: {d:20.14} Eh\n", .{energy + th.E_zpve});
    try printf(io, "E_TOTL: {d:20.14} Eh\n", .{energy + th.E_thrm});
    try printf(io, "H_TOTL: {d:20.14} Eh\n", .{energy + th.H_corr});
    try printf(io, "G_TOTL: {d:20.14} Eh\n", .{energy + th.G_corr});
}

/// Gram-Schmidt orthonormalizes column k against previous columns, returning false if it is linearly dependent.
fn orthonormalizeColumn(comptime T: type, U: *Matrix(T), k: usize) bool {
    for (0..k) |j| {
        var d: T = 0;

        for (0..U.nrow()) |r| d += U.at(r, k) * U.at(r, j);

        for (0..U.nrow()) |r| U.ptr(r, k).* -= d * U.at(r, j);
    }

    var norm: T = 0;

    for (0..U.nrow()) |r| norm += U.at(r, k) * U.at(r, k);

    norm = @sqrt(norm);

    for (0..U.nrow()) |r| U.ptr(r, k).* = if (norm > COLUMN_NORM_MIN) U.at(r, k) / norm else 0;

    return norm > COLUMN_NORM_MIN;
}

/// Returns the cross product u x v of two Cartesian vectors.
fn cross(comptime T: type, u: @Vector(3, T), v: @Vector(3, T)) @Vector(3, T) {
    return .{ u[1] * v[2] - u[2] * v[1], u[2] * v[0] - u[0] * v[2], u[0] * v[1] - u[1] * v[0] };
}

/// Returns the dot product u . v of two Cartesian vectors.
fn dot(comptime T: type, u: @Vector(3, T), v: @Vector(3, T)) T {
    return @reduce(.Add, u * v);
}

/// Returns the right-handed orthonormal frame spanned by u and the part of v orthogonal to u, which fixes a proper rotation.
fn frame(comptime T: type, u: @Vector(3, T), v: @Vector(3, T)) [3]@Vector(3, T) {
    const e1 = u / @as(@Vector(3, T), @splat(@sqrt(dot(T, u, u))));

    const w = v - @as(@Vector(3, T), @splat(dot(T, v, e1))) * e1;

    const e2 = w / @as(@Vector(3, T), @splat(@sqrt(dot(T, w, w))));

    return .{ e1, e2, cross(T, e1, e2) };
}

/// Returns true if the points u and v lie within SYMMETRY_TOLERANCE of each other.
fn isClose(comptime T: type, u: @Vector(3, T), v: @Vector(3, T)) bool {
    return dot(T, u - v, u - v) < SYMMETRY_TOLERANCE * SYMMETRY_TOLERANCE;
}

/// Returns true if the orthogonal map from frame F to frame G moves every atom onto an atom of the same element.
fn isSymmetryOperation(comptime T: type, sys: MolecularSystem(T), mi: MassInertia(T), F: [3]@Vector(3, T), G: [3]@Vector(3, T)) bool {
    for (0..sys.atoms.len) |i| {
        const image = transform(T, F, G, mi.relative(sys, i));

        var found = false;

        for (0..sys.atoms.len) |j| found = found or (sys.atoms[j] == sys.atoms[i] and isClose(T, image, mi.relative(sys, j)));

        if (!found) return false;
    }

    return true;
}

/// Returns the rotational symmetry number, the order of the proper rotation group, with 2 for centrosymmetric linear molecules.
fn symmetryNumber(comptime T: type, sys: MolecularSystem(T), mi: MassInertia(T), axes: usize) u32 {
    const I: [3]@Vector(3, T) = .{ .{ 1, 0, 0 }, .{ 0, 1, 0 }, .{ 0, 0, 1 } };

    if (axes < 3) return if (axes == 2 and isSymmetryOperation(T, sys, mi, I, .{ -I[0], -I[1], -I[2] })) 2 else 1;

    var r_a: @Vector(3, T), var r_b: @Vector(3, T), var a: usize, var b: usize = .{ @splat(0), @splat(0), 0, 0 };

    for (0..sys.atoms.len) |i| if (dot(T, mi.relative(sys, i), mi.relative(sys, i)) > dot(T, r_a, r_a)) {
        r_a, a = .{ mi.relative(sys, i), i };
    };

    for (0..sys.atoms.len) |i| {
        const r_a_x_r_i, const r_a_x_r_b = .{ cross(T, r_a, mi.relative(sys, i)), cross(T, r_a, r_b) };

        if (dot(T, r_a_x_r_i, r_a_x_r_i) > dot(T, r_a_x_r_b, r_a_x_r_b)) r_b, b = .{ mi.relative(sys, i), i };
    }

    const F = frame(T, r_a, r_b);

    var count: u32 = 0;

    for (0..sys.atoms.len) |c| if (sys.atoms[c] == sys.atoms[a]) for (0..sys.atoms.len) |d| if (sys.atoms[d] == sys.atoms[b]) {
        const r_c: @Vector(3, T), const r_d: @Vector(3, T) = .{ mi.relative(sys, c), mi.relative(sys, d) };

        const G = frame(T, r_c, r_d);

        const maps_ab = isClose(T, transform(T, F, G, r_a), r_c) and isClose(T, transform(T, F, G, r_b), r_d);

        if (maps_ab and isSymmetryOperation(T, sys, mi, F, G)) count += 1;
    };

    return @max(count, 1);
}

/// Applies the orthogonal map sum_k e'_k e_k^T, which takes the axes e_k of frame F to the axes e'_k of frame G, to the point r.
fn transform(comptime T: type, F: [3]@Vector(3, T), G: [3]@Vector(3, T), r: @Vector(3, T)) @Vector(3, T) {
    var image: @Vector(3, T) = @splat(0);

    for (F, G) |e, e_prime| image += @as(@Vector(3, T), @splat(dot(T, e, r))) * e_prime;

    return image;
}
