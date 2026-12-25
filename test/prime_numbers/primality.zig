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

// Compares the verdicts for all integers below 100000 with the sieve of Eratosthenes, which crosses out the multiples of every prime and needs no division. Zero and one are not primes, two is the only even one, and there are 9592 primes in total. Every such integer is decided by a proof, so none may be called a probable prime.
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

// Tests composite integers that look like primes. The Carmichael numbers 561 and 1729 satisfy the theorem of Fermat for every base without a common factor. The next numbers are the smallest composites that pass the Miller-Rabin test with the first four, nine, and twelve primes as bases, so they are recognized only if enough bases are used, and the last one only by the additional random bases. Trial division confirms all of them except the last, whose divisors are too large.
test "Carmichael Numbers and Strong Pseudoprimes Are Recognized as Composite" {
    const composites = [_][]const u8{ "561", "1729", "3215031751", "3825123056546413051", "318665857834031151167461" };

    for (composites) |digits| for ([_]u64{ 1, 2, 3 }) |seed| {
        try expectVerdict(.composite, digits, .{ .miller_rabin = .{ .seed = seed } });
    };

    for (composites[0..4]) |digits| try expectVerdict(.composite, digits, .{ .trial_division = .{} });
}

// Tests primes on both sides of the limit up to which the fixed bases are a proof, 318665857834031151167461. The largest prime below the limit must be reported as a proven prime and the smallest one above it as a probable prime, because the program must not claim more than it has shown. The largest prime below 2^64 and the smallest one above it are tested with different kinds of integer arithmetic and are both proven. The last number is the Mersenne prime 2^127 - 1.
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

// Tests a composite number with 100 digits without small divisors and its two prime factors with 50 digits. It is the first number of the RSA factoring challenge, whose factorization was a difficult problem, but the primality test must find quickly that it is composite without knowing the factors.
test "Hundred-Digit Product of Two Primes Is Composite and Its Factors Are Probable Primes" {
    const factors = [_][]const u8{
        "37975227936943673922808872755445627854565536638199",
        "40094690950920881030683735292761468389214899724061",
    };

    for (factors) |digits| try expectVerdict(.probable_prime, digits, algorithms[0]);

    const product = "1522605027922533360535618378132637429718068114961380688657908494580122963258952897654000350692006139";

    try expectVerdict(.composite, product, algorithms[0]);
}

// Tests a number just above 2^64 by trial division, where the divisors are found in arbitrary precision. It is the product of three and of a large integer, so it must be recognized at once, while a prime of this size would need billions of divisions. The prime 2^31 - 1 needs all divisors up to its square root.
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
