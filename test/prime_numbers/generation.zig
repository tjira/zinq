//! Tests of the generation of consecutive primes: known positions, the start of the sequence, large integers, and written files.

const std = @import("std");
const zinq = @import("zinq");

const GenerateOptions = zinq.prime_numbers.GenerateOptions;

const gpa = std.testing.allocator;

// Generates the first 10000 primes with both algorithms and the first 100000 with the faster one. The last ones are known to be 104729 and 1299709, and because a single missing or additional prime would shift the sequence, they confirm all the primes before them.
test "Ten-Thousandth and Hundred-Thousandth Primes Match the Known Ones" {
    try expectLast("104729", null, .{ .count = 10000 });

    try expectLast("104729", null, .{ .count = 10000, .algorithm = .{ .trial_division = .{} } });

    try expectLast("1299709", null, .{ .count = 100000 });
}

// Generates the first prime of sequences with different starts. The start itself belongs to the sequence when it is prime, and otherwise the next larger prime must be found, also from zero, one, and even numbers.
test "Sequence Begins with the Smallest Prime Not Below the Start" {
    const starts = [_][]const u8{ "0", "1", "2", "3", "4", "24", "25", "29", "30", "7920" };

    for (starts, [_][]const u8{ "2", "2", "2", "3", "5", "29", "29", "29", "31", "7927" }) |start, first| {
        try expectLast(first, null, .{ .count = 1, .sequence = .{ .all = .{ .start = start } } });
    }
}

// Generates primes across the largest 64-bit integer, where the arithmetic changes to arbitrary precision. The largest prime below 2^64 is 2^64 - 59 and the next ones are 2^64 + 13 and 2^64 + 37, which a separate Python program confirmed. No prime may be lost at the change.
test "Sequence Continues Across the Limit of 64-Bit Integers" {
    const primes = [_][]const u8{ "18446744073709551557", "18446744073709551629", "18446744073709551653" };

    for (primes, 1..) |last, count| {
        try expectLast(last, null, .{ .count = @intCast(count), .sequence = .{ .all = .{ .start = "18446744073709551557" } } });
    }
}

// Generates primes across the limit up to which the fixed bases of the Miller-Rabin test are a proof. The first prime is below the limit and proven, and the next ones are above it, so the result must report that the primes from the second one on are only probable.
test "First Probable Prime Is Reported Above the Limit of the Fixed Bases" {
    var opt = GenerateOptions{ .count = 1, .sequence = .{ .all = .{ .start = "318665857834031151167441" } } };

    try expectLast("318665857834031151167441", null, opt);

    opt.count = 3;

    try expectLast("318665857834031151167497", 2, opt);
}

// Generates the exponents of the first Mersenne primes with the Lucas-Lehmer test and with the Miller-Rabin test. The 15th exponent is 1279, and a search started above 607 must find it first. The Miller-Rabin test cannot prove that the tenth number 2^89 - 1 and the larger ones are prime.
test "Exponents of Mersenne Primes Match the Known Ones" {
    try expectLast("1279", null, .{ .count = 15, .sequence = .{ .mersenne = .{} } });

    try expectLast("1279", null, .{ .count = 1, .sequence = .{ .mersenne = .{ .start = 608 } } });

    try expectLast("127", 10, .{ .count = 12, .sequence = .{ .mersenne = .{} }, .algorithm = .{ .miller_rabin = .{} } });
}

// Writes ten primes to a single file and divided into files of four primes. The names of the divided files contain the positions of their first and last prime, the last file holds only the remaining two, and the files together must contain the same primes as the single one.
test "Written Primes Are Complete in One File and Divided into Intervals" {
    var tmp = std.testing.tmpDir(.{});
    defer tmp.cleanup();

    const path = try std.fmt.allocPrint(gpa, ".zig-cache/tmp/{s}/primes.mat", .{tmp.sub_path});
    defer gpa.free(path);

    const primes = [_]f64{ 2, 3, 5, 7, 11, 13, 17, 19, 23, 29 };

    try expectLast("29", null, .{ .count = 10, .write = .{ .primes = path } });

    try expectFile(tmp, "primes.mat", &primes);

    try expectLast("29", null, .{ .count = 10, .write = .{ .primes = path, .interval = 4 } });

    try expectFile(tmp, "primes_1-4.mat", primes[0..4]);
    try expectFile(tmp, "primes_5-8.mat", primes[4..8]);

    try expectFile(tmp, "primes_9-10.mat", primes[8..]);
}

/// Expects a file in the temporary directory to contain the primes in one column.
fn expectFile(tmp: std.testing.TmpDir, name: []const u8, primes: []const f64) !void {
    const path = try std.fmt.allocPrint(gpa, ".zig-cache/tmp/{s}/{s}", .{ tmp.sub_path, name });
    defer gpa.free(path);

    var written = try zinq.read_write.readMatrix(f64, std.testing.io, path, gpa);
    defer written.deinit(gpa);

    try std.testing.expectEqual([2]usize{ primes.len, 1 }, written.shape);

    try std.testing.expectEqualSlices(f64, primes, written.data);
}

/// Expects the digits of the last generated number and the position of the first one that is only a probable prime.
fn expectLast(digits: []const u8, first_probable: ?usize, opt: GenerateOptions) !void {
    var res = try zinq.prime_numbers.run(std.testing.io, .{ .operation = .{ .generate = opt } }, false, gpa);
    defer res.deinit(gpa);

    const last = try res.generate.last.toString(gpa, 10, .lower);
    defer gpa.free(last);

    try std.testing.expectEqualStrings(digits, last);

    try std.testing.expectEqual(first_probable, res.generate.first_probable);
}
