//! Calculates the total spin squared expectation value and spin contamination for open-shell wavefunctions.

const std = @import("std");

const Allocator = std.mem.Allocator;

const Matrix = @import("tensor.zig").Matrix;

const gemm = @import("linear_algebra.zig").gemm;
const printf = @import("read_write.zig").printf;

/// Holds spin-resolved blocks of a generalized single-particle density matrix.
pub fn SpinBlocks(comptime T: type) type {
    return struct {
        a: Matrix(T),
        b: Matrix(T),

        ab: Matrix(T),
        ba: Matrix(T),

        /// Extracts alpha, beta, and cross spin blocks from a generalized matrix.
        pub fn init(P: Matrix(T), nbf: usize, gpa: Allocator) !@This() {
            var a = try Matrix(T).init(nbf, nbf, gpa);
            errdefer a.deinit(gpa);

            var b = try Matrix(T).init(nbf, nbf, gpa);
            errdefer b.deinit(gpa);

            var ab = try Matrix(T).init(nbf, nbf, gpa);
            errdefer ab.deinit(gpa);

            var ba = try Matrix(T).init(nbf, nbf, gpa);
            errdefer ba.deinit(gpa);

            for (0..nbf) |mu| for (0..nbf) |nu| {
                a.ptr(mu, nu).* = P.at(mu + 0 * nbf, nu + 0 * nbf);
                b.ptr(mu, nu).* = P.at(mu + 1 * nbf, nu + 1 * nbf);

                ab.ptr(mu, nu).* = P.at(mu + 0 * nbf, nu + 1 * nbf);
                ba.ptr(mu, nu).* = P.at(mu + 1 * nbf, nu + 0 * nbf);
            };

            return .{ .a = a, .b = b, .ab = ab, .ba = ba };
        }

        /// Deallocates memory associated with the four spin-block matrices.
        pub fn deinit(self: *@This(), gpa: Allocator) void {
            self.a.deinit(gpa);
            self.b.deinit(gpa);

            self.ab.deinit(gpa);
            self.ba.deinit(gpa);
        }
    };
}

/// Evaluates the total spin squared expectation value <S^2> from the generalized density matrix.
pub fn spinSquaredFromDensity(comptime T: type, P: Matrix(T), S: Matrix(T), gpa: Allocator) !T {
    const nbf = if (S.shape[0] == P.shape[0]) S.shape[0] / 2 else S.shape[0];

    std.debug.assert(P.shape[0] == 2 * nbf);
    std.debug.assert(P.shape[1] == 2 * nbf);

    var blocks = try SpinBlocks(T).init(P, nbf, gpa);
    defer blocks.deinit(gpa);

    var S_spatial = try Matrix(T).init(nbf, nbf, gpa);
    defer S_spatial.deinit(gpa);

    for (0..nbf) |mu| for (0..nbf) |nu| {
        S_spatial.ptr(mu, nu).* = S.at(mu, nu);
    };

    var AS = try Matrix(T).init(nbf, nbf, gpa);
    defer AS.deinit(gpa);

    var BS = try Matrix(T).init(nbf, nbf, gpa);
    defer BS.deinit(gpa);

    var ABS = try Matrix(T).init(nbf, nbf, gpa);
    defer ABS.deinit(gpa);

    var BAS = try Matrix(T).init(nbf, nbf, gpa);
    defer BAS.deinit(gpa);

    gemm(T, &AS, blocks.a, S_spatial, 1, 0, false, false);
    gemm(T, &BS, blocks.b, S_spatial, 1, 0, false, false);

    gemm(T, &ABS, blocks.ab, S_spatial, 1, 0, false, false);
    gemm(T, &BAS, blocks.ba, S_spatial, 1, 0, false, false);

    var n_a: T = 0;
    var n_b: T = 0;

    var tr_abs: T = 0;
    var tr_bas: T = 0;

    var tr_asbs: T = 0;

    var tr_absbas: T = 0;

    for (0..nbf) |mu| {
        n_a += AS.at(mu, mu);
        n_b += BS.at(mu, mu);

        tr_abs += ABS.at(mu, mu);
        tr_bas += BAS.at(mu, mu);

        for (0..nbf) |nu| {
            tr_asbs += AS.at(mu, nu) * BS.at(nu, mu);

            tr_absbas += ABS.at(mu, nu) * BAS.at(nu, mu);
        }
    }

    const sx, const sz = .{ 0.5 * (tr_abs + tr_bas), 0.5 * (n_a - n_b) };

    return (sx * sx + sz * sz) + 0.5 * (n_a + n_b) - tr_asbs + tr_absbas;
}

/// Writes the spatial density P^aa + P^bb of a generalized density, or a copy of a spatial density, row-major into out.
pub fn foldSpinDensity(comptime T: type, out: []T, P: Matrix(T), nbf: usize) void {
    std.debug.assert(out.len == nbf * nbf);

    const off: usize = if (P.nrow() == 2 * nbf) nbf else 0;

    for (0..nbf) |mu| for (0..nbf) |nu| {
        out[mu * nbf + nu] = P.at(mu, nu) + (if (off > 0) P.at(off + mu, off + nu) else 0);
    };
}

/// Returns the exact total spin eigenvalue S(S+1) of a state with spin multiplicity 2S+1.
pub fn spinEigenvalue(multiplicity: u32) f64 {
    const s = 0.5 * @as(f64, @floatFromInt(multiplicity - 1));

    return s * (s + 1);
}

/// Formats and prints the calculated total spin expectation value and spin contamination to the output.
pub fn printTotalSpin(comptime T: type, io: std.Io, s2: T, multiplicity: u32, method_str: []const u8) !void {
    const s2_exact: T = @floatCast(spinEigenvalue(multiplicity));

    const fmt = "\n{s} <S^2> (CALCULATED): {d:20.14}\n{s} <S^2> (EIGENVALUE): {d:20.14}\n{s} SPIN CONTAMINATION: {d:20.14}\n";

    try printf(io, fmt, .{ method_str, s2, method_str, s2_exact, method_str, s2 - s2_exact });
}
