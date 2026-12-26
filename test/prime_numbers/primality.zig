//! Tests of the primality tests of general integers: a sieve, pseudoprimes, large integers, and the kind of the verdict.

const std = @import("std");
const zinq = @import("zinq");

const Algorithm = zinq.prime_numbers.PrimalityAlgorithm;
const Verdict = zinq.prime_numbers.Verdict;

const gpa = std.testing.allocator;

const solve = @import("../support.zig").solve;

/// Number of the smallest integers whose verdicts are compared with a sieve.
const SIEVE_LENGTH = 100000;

/// Both primality tests that are applicable to all integers.
const algorithms = [_]Algorithm{ .{ .miller_rabin = .{ .seed = 1 } }, .{ .trial_division = .{} } };

// The sieve needs no division, and every such small integer is decided by a proof.
test "Verdicts for All Integers below 100000 Match the Sieve of Eratosthenes" {
    var is_prime: [SIEVE_LENGTH]bool = @splat(true);

    is_prime[0], is_prime[1] = .{ false, false };

    for (2..std.math.sqrt(SIEVE_LENGTH) + 1) |i| if (is_prime[i]) {
        var multiple = i * i;

        while (multiple < SIEVE_LENGTH) : (multiple += i) is_prime[multiple] = false;
    };

    try std.testing.expectEqual(9592, std.mem.countScalar(bool, &is_prime, true));

    for (algorithms) |algorithm| for (is_prime, 0..) |prime, n| {
        var buffer: [8]u8 = undefined;

        const digits = try std.fmt.bufPrint(&buffer, "{d}", .{n});

        try expectVerdict(if (prime) .prime else .composite, digits, algorithm);
    };
}

// The last three numbers pass the test with the first four, nine, and twelve primes as bases, and only random bases recognize the last one.
test "Carmichael Numbers and Strong Pseudoprimes Are Recognized as Composite" {
    const composites = [_][]const u8{ "561", "1729", "3215031751", "3825123056546413051", "318665857834031151167461" };

    for (composites) |digits| for ([_]u64{ 1, 2, 3 }) |seed| {
        try expectVerdict(.composite, digits, .{ .miller_rabin = .{ .seed = seed } });
    };

    for (composites[0..4]) |digits| try expectVerdict(.composite, digits, .{ .trial_division = .{} });
}

// The program must not claim more than it has shown.
test "Primes Are Proven Below the Limit of the Fixed Bases and Only Probable Above It" {
    const primes = [_][]const u8{
        "18446744073709551557",
        "18446744073709551629",

        "318665857834031151167441",
        "318665857834031151167483",

        "170141183460469231731687303715884105727",
    };

    for (primes, [_]Verdict{ .prime, .prime, .prime, .probable_prime, .probable_prime }) |digits, verdict| {
        try expectVerdict(verdict, digits, algorithms[0]);
    }
}

// This is the first number of the RSA factoring challenge, whose factorization was a difficult problem.
test "Hundred-Digit Product of Two Primes Is Composite and Its Factors Are Probable Primes" {
    const factors = [_][]const u8{
        "37975227936943673922808872755445627854565536638199",
        "40094690950920881030683735292761468389214899724061",
    };

    for (factors) |digits| try expectVerdict(.probable_prime, digits, algorithms[0]);

    const product = "1522605027922533360535618378132637429718068114961380688657908494580122963258952897654000350692006139";

    try expectVerdict(.composite, product, algorithms[0]);
}

// The first number is a multiple of three, while a prime of this size would need billions of divisions.
test "Trial Division Finds a Small Divisor of a Large Integer and Proves a Ten-Digit Prime" {
    try expectVerdict(.composite, "18446744073709551621", .{ .trial_division = .{} });

    try expectVerdict(.prime, "2147483647", .{ .trial_division = .{} });
}

/// Expects the verdict of a primality test for a number given by its decimal digits.
fn expectVerdict(expected: Verdict, digits: []const u8, algorithm: Algorithm) !void {
    const opt = zinq.prime_numbers.CheckOptions{ .number = .{ .decimal = digits }, .algorithm = algorithm };

    var res = try solve(zinq.prime_numbers.Options{ .operation = .{ .check = opt } });
    defer res.deinit(gpa);

    try std.testing.expectEqual(expected, res.check);
}
