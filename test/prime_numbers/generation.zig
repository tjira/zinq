//! Tests of the generation of consecutive primes: known positions, the start of the sequence, large integers, and written files.

const std = @import("std");
const zinq = @import("zinq");

const GenerateOptions = zinq.prime_numbers.GenerateOptions;

const gpa = std.testing.allocator;

const Files = @import("../support.zig").Files;
const solve = @import("../support.zig").solve;

// A single missing or additional prime would shift the sequence.
test "Ten-Thousandth and Hundred-Thousandth Primes Match the Known Ones" {
    try expectLast("104729", null, .{ .count = 10000 });

    try expectLast("104729", null, .{ .count = 10000, .algorithm = .{ .trial_division = .{} } });

    try expectLast("1299709", null, .{ .count = 100000 });
}

// The start itself belongs to the sequence when it is prime.
test "Sequence Begins with the Smallest Prime Not Below the Start" {
    const starts = [_][]const u8{ "0", "1", "2", "3", "4", "24", "25", "29", "30", "7920" };

    for (starts, [_][]const u8{ "2", "2", "2", "3", "5", "29", "29", "29", "31", "7927" }) |start, first| {
        try expectLast(first, null, .{ .count = 1, .sequence = .{ .all = .{ .start = start } } });
    }
}

// The arithmetic changes to arbitrary precision at the limit. A separate program confirmed the primes.
test "Sequence Continues Across the Limit of 64-Bit Integers" {
    const primes = [_][]const u8{ "18446744073709551557", "18446744073709551629", "18446744073709551653" };

    for (primes, 1..) |last, count| {
        try expectLast(last, null, .{ .count = @intCast(count), .sequence = .{ .all = .{ .start = "18446744073709551557" } } });
    }
}

// Up to the limit the fixed bases of the Miller-Rabin test are a proof.
test "First Probable Prime Is Reported Above the Limit of the Fixed Bases" {
    var opt = GenerateOptions{ .count = 1, .sequence = .{ .all = .{ .start = "318665857834031151167441" } } };

    try expectLast("318665857834031151167441", null, opt);

    opt.count = 3;

    try expectLast("318665857834031151167497", 2, opt);
}

// The Miller-Rabin test cannot prove that the tenth number 2^89 - 1 and the larger ones are prime.
test "Exponents of Mersenne Primes Match the Known Ones" {
    try expectLast("1279", null, .{ .count = 15, .sequence = .{ .mersenne = .{} } });

    try expectLast("1279", null, .{ .count = 1, .sequence = .{ .mersenne = .{ .start = 608 } } });

    try expectLast("127", 10, .{ .count = 12, .sequence = .{ .mersenne = .{} }, .algorithm = .{ .miller_rabin = .{} } });
}

// The names of the divided files contain the positions of their first and last prime.
test "Written Primes Are Complete in One File and Divided into Intervals" {
    var files = Files.init();
    defer files.deinit();

    const path = try files.path("primes.mat");

    const primes = [_]f64{ 2, 3, 5, 7, 11, 13, 17, 19, 23, 29 };

    try expectLast("29", null, .{ .count = 10, .write = .{ .primes = path } });

    try expectFile(&files, "primes.mat", &primes);

    try expectLast("29", null, .{ .count = 10, .write = .{ .primes = path, .interval = 4 } });

    try expectFile(&files, "primes_1-4.mat", primes[0..4]);
    try expectFile(&files, "primes_5-8.mat", primes[4..8]);

    try expectFile(&files, "primes_9-10.mat", primes[8..]);
}

/// Expects a file in the temporary directory to contain the primes in one column.
fn expectFile(files: *Files, name: []const u8, primes: []const f64) !void {
    const written = try files.read(try files.path(name));

    try std.testing.expectEqual([2]usize{ primes.len, 1 }, written.shape);

    try std.testing.expectEqualSlices(f64, primes, written.data);
}

/// Expects the digits of the last generated number and the position of the first one that is only a probable prime.
fn expectLast(digits: []const u8, first_probable: ?usize, opt: GenerateOptions) !void {
    var res = try solve(zinq.prime_numbers.Options{ .operation = .{ .generate = opt } });
    defer res.deinit(gpa);

    const last = try res.generate.last.toString(gpa, 10, .lower);
    defer gpa.free(last);

    try std.testing.expectEqualStrings(digits, last);

    try std.testing.expectEqual(first_probable, res.generate.first_probable);
}
