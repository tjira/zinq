//! Tests of the prime factorization: known factors, the product of the factors, and large integers.

const std = @import("std");
const zinq = @import("zinq");

const Managed = std.math.big.int.Managed;
const Number = zinq.prime_numbers.Number;

const gpa = std.testing.allocator;

const solve = @import("../support.zig").solve;

// The power 2^64 does not fit into 64 bits while the other numbers do, so both kinds of integer arithmetic are used.
test "Factors of Fermat, Mersenne, and Other Numbers Match the Known Ones" {
    try expectFactors(.{ .decimal = "600851475143" }, &.{ .{ 71, 1 }, .{ 839, 1 }, .{ 1471, 1 }, .{ 6857, 1 } });

    try expectFactors(.{ .decimal = "4294967297" }, &.{ .{ 641, 1 }, .{ 6700417, 1 } });

    try expectFactors(.{ .mersenne = 59 }, &.{ .{ 179951, 1 }, .{ 3203431780337, 1 } });

    try expectFactors(.{ .decimal = "18446744073709551616" }, &.{.{ 2, 64 }});

    try expectFactors(.{ .decimal = "10000600009" }, &.{.{ 100003, 2 }});

    try expectFactors(.{ .decimal = "1000003" }, &.{.{ 1000003, 1 }});
}

// One is the empty product and zero is not a product of primes.
test "Zero and One Have No Prime Factors" {
    for ([_][]const u8{ "0", "1" }) |digits| try expectFactors(.{ .decimal = digits }, &.{});
}

// These properties together define the unique factorization.
test "Factors of All Integers up to 20000 Are Ascending Primes and Multiply to the Number" {
    for (2..20001) |n| {
        var buffer: [8]u8 = undefined;

        var res = try factorize(.{ .decimal = try std.fmt.bufPrint(&buffer, "{d}", .{n}) });
        defer res.deinit(gpa);

        var product: u64, var last: u64 = .{ 1, 1 };

        for (res.factorize.items) |factor| {
            const prime = try factor.prime.toInt(u64);

            try std.testing.expect(prime > last);

            for (2..std.math.sqrt(prime) + 1) |divisor| try std.testing.expect(prime % divisor != 0);

            product *= try std.math.powi(u64, prime, factor.multiplicity);

            last = prime;
        }

        try std.testing.expectEqual(n, product);
    }
}

// The multiplicity of the prime p is the sum of the integer parts of 100/p, 100/p^2, and so on.
test "Multiplicities of the Factors of 100! Follow the Formula of Legendre" {
    var factorial = try Managed.initSet(gpa, 1);
    defer factorial.deinit();

    for (2..101) |i| {
        var factor = try Managed.initSet(gpa, i);
        defer factor.deinit();

        try factorial.mul(&factorial, &factor);
    }

    const digits = try factorial.toString(gpa, 10, .lower);
    defer gpa.free(digits);

    var res = try factorize(.{ .decimal = digits });
    defer res.deinit(gpa);

    try std.testing.expectEqual(25, res.factorize.items.len);

    for (res.factorize.items) |factor| {
        const prime = try factor.prime.toInt(u64);

        var expected: u64, var power: u64 = .{ 0, prime };

        while (power <= 100) : (power *= prime) expected += 100 / power;

        try std.testing.expectEqual(expected, factor.multiplicity);
    }
}

/// Expects the given primes and multiplicities as the factors of a number.
fn expectFactors(number: Number, expected: []const [2]u64) !void {
    var res = try factorize(number);
    defer res.deinit(gpa);

    try std.testing.expectEqual(expected.len, res.factorize.items.len);

    for (expected, res.factorize.items) |pair, factor| {
        try std.testing.expectEqual(pair[0], try factor.prime.toInt(u64));

        try std.testing.expectEqual(pair[1], factor.multiplicity);
    }
}

/// Factorizes a number.
fn factorize(number: Number) !zinq.prime_numbers.Result {
    const opt = zinq.prime_numbers.FactorizeOptions{ .number = number };

    return try solve(zinq.prime_numbers.Options{ .operation = .{ .factorize = opt } });
}
