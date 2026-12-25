//! Tests of Mersenne numbers: the known exponents, agreement of all primality tests, and exact squares from the Fourier transform.

const std = @import("std");
const zinq = @import("zinq");

const Algorithm = zinq.prime_numbers.PrimalityAlgorithm;
const Verdict = zinq.prime_numbers.Verdict;

const gpa = std.testing.allocator;

const solve = @import("../support.zig").solve;

/// Exponents p below 1300 for which 2^p - 1 is prime.
const exponents = [_]u32{ 2, 3, 5, 7, 13, 17, 19, 31, 61, 89, 107, 127, 521, 607, 1279 };

// Tests 2^p - 1 for all exponents up to 1300 and compares the primes with the published list of Mersenne primes. All composite exponents give composite numbers, and most prime ones too, for example 11, whose number 2047 is 23 times 89. The exponents zero and one give the numbers zero and one, which are not primes.
test "Mersenne Numbers up to the Exponent 1300 Are Prime Only for the Known Exponents" {
    for (0..1300) |p| {
        const is_known = std.mem.indexOfScalar(u32, &exponents, @intCast(p)) != null;

        try std.testing.expectEqual(if (is_known) Verdict.prime else .composite, try check(@intCast(p), null));
    }
}

// Compares the Lucas-Lehmer test with the Miller-Rabin test and with trial division, which know nothing about the special form of the number. Trial division is limited to small exponents by its cost. Above the exponent 78, the Miller-Rabin test can only call the primes probable, while the Lucas-Lehmer test is a proof for every exponent.
test "Lucas-Lehmer, Miller-Rabin, and Trial Division Agree for Mersenne Numbers" {
    for (0..200) |p| {
        const expected = try check(@intCast(p), .{ .lucas_lehmer = .{} });

        const probable = if (expected == .prime and p > 78) Verdict.probable_prime else expected;

        try std.testing.expectEqual(probable, try check(@intCast(p), .{ .miller_rabin = .{ .seed = 1 } }));

        if (p < 45) try std.testing.expectEqual(expected, try check(@intCast(p), .{ .trial_division = .{} }));
    }
}

// Compares the test that squares by a floating-point Fourier transform with the one in exact integer arithmetic for exponents above 3000, where the transform is used by default. The exponents include the primes 3217, 4253, and 4423 and composite numbers without small divisors, whose verdict needs the whole sequence. A single wrong digit in thousands of squares would turn every prime into a composite number.
test "Lucas-Lehmer Tests with the Fourier Transform and with Exact Squares Agree" {
    for ([_]u32{ 3217, 4219, 4253, 4259, 4421, 4423 }, [_]bool{ true, false, true, false, false, true }) |p, is_prime| {
        for ([_]bool{ true, false }) |fft| {
            try std.testing.expectEqual(is_prime, try zinq.prime_numbers.lucasLehmer(p, .{ .fft = fft }, gpa));
        }
    }
}

// Tests the larger published exponents 9689, 9941, 11213, and 19937, for which the transform has more digits, and the two primes next to 19937, which do not give primes. The last prime number has 6002 decimal digits, so its verdict depends on almost twenty thousand exact squares.
test "Large Known Mersenne Primes Are Confirmed with the Fourier Transform" {
    for ([_]u32{ 9689, 9941, 11213, 19937 }) |p| try std.testing.expectEqual(.prime, try check(p, null));

    for ([_]u32{ 19927, 19949 }) |p| try std.testing.expectEqual(.composite, try check(p, null));
}

/// Returns the verdict for the number 2^p - 1.
fn check(p: u32, algorithm: ?Algorithm) !Verdict {
    const opt = zinq.prime_numbers.CheckOptions{ .number = .{ .mersenne = p }, .algorithm = algorithm };

    var res = try solve(zinq.prime_numbers.Options{ .operation = .{ .check = opt } });
    defer res.deinit(gpa);

    return res.check;
}
