//! Tests that inconsistent prime number inputs are rejected with the message naming their cause and that valid ones are accepted.

const zinq = @import("zinq");

const expectFailure = @import("../support.zig").expectFailure;

// Guards against checks that are too strict.
test "Minimal Inputs and Consistent Algorithm and Write Options Pass the Validation" {
    try zinq.validation.checkInvalidInput(zinq.prime_numbers.CheckOptions{ .number = .{ .decimal = "7" } });

    try zinq.validation.checkInvalidInput(zinq.prime_numbers.GenerateOptions{ .count = 1 });

    const mersenne = zinq.prime_numbers.CheckOptions{
        .number = .{ .mersenne = 7 },
        .algorithm = .{ .lucas_lehmer = .{ .fft = false } },
    };

    try zinq.validation.checkInvalidInput(mersenne);

    const mersennes = zinq.prime_numbers.GenerateOptions{
        .count = 5,
        .sequence = .{ .mersenne = .{} },
        .algorithm = .{ .lucas_lehmer = .{} },
        .write = .{ .primes = "primes.mat", .interval = 2 },
    };

    try zinq.validation.checkInvalidInput(mersennes);
}

// Ignored characters would lead to a test of another number than the intended one.
test "Numbers That Are Not Non-Negative Decimal Integers Are Rejected" {
    inline for (.{ "", "-7", "+7", "7.0", "1e3", " 7", "seven" }) |digits| {
        const message = "NUMBER '" ++ digits ++ "' IS NOT A NON-NEGATIVE DECIMAL INTEGER";

        const operations = [_]zinq.prime_numbers.Operation{
            .{ .check = .{ .number = .{ .decimal = digits } } },
            .{ .factorize = .{ .number = .{ .decimal = digits } } },
            .{ .generate = .{ .count = 1, .sequence = .{ .all = .{ .start = digits } } } },
        };

        for (operations) |operation| try expectFailures(&.{.{ message, operation }});
    }
}

// The Lucas-Lehmer test is defined only for Mersenne numbers, and without random bases no probability could be given.
test "Unsuitable Primality Tests Are Rejected" {
    const lucas_lehmer = zinq.prime_numbers.PrimalityAlgorithm{ .lucas_lehmer = .{} };

    const no_rounds = zinq.prime_numbers.PrimalityAlgorithm{ .miller_rabin = .{ .rounds = 0 } };

    try expectFailures(&.{
        .{ "LUCAS-LEHMER TEST REQUIRES A MER", .{ .check = .{ .number = .{ .decimal = "7" }, .algorithm = lucas_lehmer } } },
        .{ "LUCAS-LEHMER TEST REQUIRES THE MERSENNE SEQUENCE", .{ .generate = .{ .count = 1, .algorithm = lucas_lehmer } } },
        .{ "MILLER-RABIN ROUNDS MUST BE GREATER", .{ .check = .{ .number = .{ .decimal = "7" }, .algorithm = no_rounds } } },

        .{ "MILLER-RABIN ROUNDS MUST BE GREATER THAN 0", .{ .generate = .{ .count = 1, .algorithm = no_rounds } } },
    });
}

// The primes of a long search would otherwise be lost at its end.
test "Empty Sequences, Zero Intervals, and Missing Output Directories Are Rejected" {
    try expectFailures(&.{
        .{ "PRIME NUMBER COUNT MUST BE GREATER THAN 0", .{ .generate = .{ .count = 0 } } },
        .{ "LOG INTERVAL MUST BE G", .{ .generate = .{ .count = 1, .log_interval = 0 } } },

        .{ "PRIME NUMBER WRITE INTERVAL MUST BE G", .{ .generate = .{ .count = 1, .write = .{ .primes = "primes.mat", .interval = 0 } } } },
        .{ "OUTPUT DIRECTORY 'missing' DOES NOT EXIST OR", .{ .generate = .{ .count = 1, .write = .{ .primes = "missing/primes.mat" } } } },
        .{ "OUTPUT DIRECTORY 'missing' D", .{ .factorize = .{ .number = .{ .decimal = "7" }, .write = .{ .factors = "missing/f.mat" } } } },

        .{ "PRIME NUMBER WRITE INTERVAL REQUIRES AN OUTPUT PATH", .{ .generate = .{ .count = 1, .write = .{ .interval = 1 } } } },
    });
}

// No exponent is left to test, so the search must not start again from zero or run forever.
test "Search for Mersenne Primes Beyond the 32-Bit Exponents Is Rejected" {
    try expectFailures(&.{
        .{ "MERSENNE PRIME SEARCH EXCEEDED THE ", .{ .generate = .{ .count = 1, .sequence = .{ .mersenne = .{ .start = 4294967292 } } } } },
    });
}

/// Expects prime number operations to fail, where each row has the message and the operation.
fn expectFailures(rows: []const struct { []const u8, zinq.prime_numbers.Operation }) !void {
    for (rows) |row| try expectFailure(zinq.prime_numbers.Options{ .operation = row[1] }, row[0]);
}
