//! Tests that inconsistent prime number inputs are rejected with the message naming their cause and that valid ones are accepted.

const std = @import("std");
const zinq = @import("zinq");

const Operation = zinq.prime_numbers.Operation;

const gpa = std.testing.allocator;

// Validates inputs with the required options only and with explicit algorithms, seeds, and output files. All of them are consistent and must be accepted. This guards against checks that are too strict.
test "Minimal Inputs and Consistent Algorithm and Write Options Pass the Validation" {
    try zinq.validation.checkInvalidInput(zinq.prime_numbers.CheckOptions{ .number = .{ .decimal = "7" } });

    try zinq.validation.checkInvalidInput(zinq.prime_numbers.GenerateOptions{ .count = 1 });

    try zinq.validation.checkInvalidInput(zinq.prime_numbers.CheckOptions{
        .number = .{ .mersenne = 7 },
        .algorithm = .{ .lucas_lehmer = .{ .fft = false } },
    });

    try zinq.validation.checkInvalidInput(zinq.prime_numbers.GenerateOptions{
        .count = 5,
        .sequence = .{ .mersenne = .{} },
        .algorithm = .{ .lucas_lehmer = .{} },
        .write = .{ .primes = "primes.mat", .interval = 2 },
    });
}

// Rejects numbers that are not written as decimal digits. Signs, decimal points, spaces, and exponents are refused instead of being ignored, because another number than the intended one would be tested, and an empty text is not a number at all.
test "Numbers That Are Not Non-Negative Decimal Integers Are Rejected" {
    inline for (.{ "", "-7", "+7", "7.0", "1e3", " 7", "seven" }) |digits| {
        const message = "NUMBER '" ++ digits ++ "' IS NOT A NON-NEGATIVE DECIMAL INTEGER";

        try expectRejected(.{ .check = .{ .number = .{ .decimal = digits } } }, message);

        try expectRejected(.{ .factorize = .{ .number = .{ .decimal = digits } } }, message);

        try expectRejected(.{ .generate = .{ .count = 1, .sequence = .{ .all = .{ .start = digits } } } }, message);
    }
}

// Rejects the Lucas-Lehmer test for integers that are not Mersenne numbers, for which it is not defined, and a Miller-Rabin test without random bases, which would call large numbers probable primes without any probability.
test "Unsuitable Primality Tests Are Rejected" {
    const lucas_lehmer = zinq.prime_numbers.PrimalityAlgorithm{ .lucas_lehmer = .{} };

    const number = "LUCAS-LEHMER TEST REQUIRES A MERSENNE NUMBER";

    try expectRejected(.{ .check = .{ .number = .{ .decimal = "7" }, .algorithm = lucas_lehmer } }, number);

    try expectRejected(.{ .generate = .{ .count = 1, .algorithm = lucas_lehmer } }, "LUCAS-LEHMER TEST REQUIRES THE MERSENNE SEQUENCE");

    const no_rounds = zinq.prime_numbers.PrimalityAlgorithm{ .miller_rabin = .{ .rounds = 0 } };

    const rounds = "MILLER-RABIN ROUNDS MUST BE GREATER THAN 0";

    try expectRejected(.{ .check = .{ .number = .{ .decimal = "7" }, .algorithm = no_rounds } }, rounds);

    try expectRejected(.{ .generate = .{ .count = 1, .algorithm = no_rounds } }, rounds);
}

// Rejects sequences without any primes or with intervals of zero length, and an interval of output files without the name of the file. A directory that does not exist must be reported before the calculation, because the primes of a long search would otherwise be lost at its end.
test "Empty Sequences, Zero Intervals, and Missing Output Directories Are Rejected" {
    try expectRejected(.{ .generate = .{ .count = 0 } }, "PRIME NUMBER COUNT MUST BE GREATER THAN 0");

    try expectRejected(.{ .generate = .{ .count = 1, .log_interval = 0 } }, "LOG INTERVAL MUST BE GREATER THAN 0");

    const zero = "PRIME NUMBER WRITE INTERVAL MUST BE GREATER THAN 0";

    try expectRejected(.{ .generate = .{ .count = 1, .write = .{ .primes = "primes.mat", .interval = 0 } } }, zero);

    const pathless = "PRIME NUMBER WRITE INTERVAL REQUIRES AN OUTPUT PATH";

    try expectRejected(.{ .generate = .{ .count = 1, .write = .{ .interval = 1 } } }, pathless);

    const directory = "OUTPUT DIRECTORY 'missing' DOES NOT EXIST OR IS NOT WRITABLE";

    try expectRejected(.{ .generate = .{ .count = 1, .write = .{ .primes = "missing/primes.mat" } } }, directory);

    try expectRejected(.{ .factorize = .{ .number = .{ .decimal = "7" }, .write = .{ .factors = "missing/f.mat" } } }, directory);
}

// Searches for a Mersenne prime from an exponent above 4294967291, the largest prime that fits into 32 bits. There is no exponent left to test, so the search must end with an error instead of starting again from zero or running forever.
test "Search for Mersenne Primes Beyond the 32-Bit Exponents Is Rejected" {
    const message = "MERSENNE PRIME SEARCH EXCEEDED THE 32-BIT EXPONENT LIMIT";

    try expectRejected(.{ .generate = .{ .count = 1, .sequence = .{ .mersenne = .{ .start = 4294967292 } } } }, message);
}

/// Expects a prime number operation to fail with exactly the given message.
fn expectRejected(operation: Operation, message: []const u8) !void {
    var buffer: [512]u8 = undefined;

    var writer = std.Io.Writer.fixed(&buffer);

    zinq.read_write.log_capture = &writer;
    defer zinq.read_write.log_capture = null;

    var res = zinq.prime_numbers.run(std.testing.io, .{ .operation = operation }, false, gpa) catch |err| {
        try std.testing.expectEqual(error.InvalidInput, err);

        return try std.testing.expectEqualStrings(message, writer.buffered());
    };

    res.deinit(gpa);

    return error.TestUnexpectedResult;
}
