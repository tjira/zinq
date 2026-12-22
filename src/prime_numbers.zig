//! Tests, factorizes, and generates prime numbers by trial division and by the Lucas-Lehmer test of Mersenne numbers.

const std = @import("std");

const Allocator = std.mem.Allocator;
const Managed = std.math.big.int.Managed;
const Matrix = @import("tensor.zig").Matrix;
const Stopwatch = @import("read_write.zig").Stopwatch;

const checkInvalidInput = @import("validation.zig").checkInvalidInput;
const formatElapsed = @import("read_write.zig").formatElapsed;
const printf = @import("read_write.zig").printf;
const suffixPath = @import("read_write.zig").suffixPath;
const writeMatrix = @import("read_write.zig").writeMatrix;

/// Binary logarithm of the ratio (2p)^2/k_max bounding the factors 2kp+1 of 2^p-1 that are tried before a Lucas-Lehmer test.
const SMALL_FACTOR_SHIFT = 13;

/// Configuration options for testing, factorizing, or generating prime numbers.
pub const Options = struct {
    operation: Operation,
};

/// Parameters for testing the primality of a single integer, with the algorithm chosen by the kind of number when unset.
pub const CheckOptions = struct {
    algorithm: ?PrimalityAlgorithm = null,
    number: Number,
};

/// Parameters and output destinations for the prime factorization of an integer.
pub const FactorizeOptions = struct {
    algorithm: FactorizationAlgorithm = .{ .trial_division = .{} },
    number: Number,
    write: FactorizeWrite = .{},
};

/// Parameters and output destinations for generating consecutive primes, with the algorithm chosen by the sequence when unset.
pub const GenerateOptions = struct {
    algorithm: ?PrimalityAlgorithm = null,
    count: u32,
    log_interval: u32 = 1,
    sequence: Sequence = .{ .all = .{} },
    write: GenerateWrite = .{},
};

/// Options for the sequence of all primes not smaller than the starting integer.
pub const AllSequenceOptions = struct {
    start: []const u8 = "2",
};

/// Options for the Lucas-Lehmer test of Mersenne numbers.
pub const LucasLehmerOptions = struct {};

/// Options for the sequence of Mersenne primes 2^p-1 with exponents p not smaller than the starting one.
pub const MersenneSequenceOptions = struct {
    start: u32 = 2,
};

/// Options for trial division by two and all odd integers up to the square root.
pub const TrialDivisionOptions = struct {};

/// Method splitting an integer into its prime factors.
pub const FactorizationAlgorithm = union(enum) {
    trial_division: TrialDivisionOptions,
};

/// Output file path for the distinct prime factors and their multiplicities.
pub const FactorizeWrite = struct {
    factors: ?[]const u8 = null,
};

/// Output file path for the generated primes or Mersenne exponents, optionally split into files of interval primes each.
pub const GenerateWrite = struct {
    interval: ?u32 = null,
    primes: ?[]const u8 = null,
};

/// Integer specified by its decimal digits or as the Mersenne number 2^p-1 of exponent p.
pub const Number = union(enum) {
    decimal: []const u8,
    mersenne: u32,

    /// Returns the integer value, which has to be representable by 64 bits.
    pub fn value(self: @This()) !u64 {
        return switch (self) {
            .decimal => |digits| try parseInteger(digits),
            .mersenne => |p| try mersenneNumber(p),
        };
    }
};

/// Tagged union specifying the prime number operation to execute.
pub const Operation = union(enum) {
    check: CheckOptions,
    factorize: FactorizeOptions,
    generate: GenerateOptions,
};

/// Primality test deciding whether an integer has no nontrivial divisor.
pub const PrimalityAlgorithm = union(enum) {
    lucas_lehmer: LucasLehmerOptions,
    trial_division: TrialDivisionOptions,
};

/// Family of primes to generate in ascending order.
pub const Sequence = union(enum) {
    all: AllSequenceOptions,
    mersenne: MersenneSequenceOptions,
};

/// Decomposes an integer into rows of distinct ascending prime factors and their multiplicities, empty for integers below two.
pub fn factorize(number: u64, gpa: Allocator) !Matrix(u64) {
    var factors: std.ArrayList(u64) = .empty;
    defer factors.deinit(gpa);

    var n, var divisor = .{ number, @as(u64, 2) };

    while (n > 1) {
        divisor = smallestDivisor(n, divisor);

        var multiplicity: u64 = 0;

        while (n % divisor == 0) : (n /= divisor) multiplicity += 1;

        try factors.appendSlice(gpa, &.{ divisor, multiplicity });
    }

    const rows = factors.items.len / 2;

    return Matrix(u64).fromSlice(rows, 2, try factors.toOwnedSlice(gpa));
}

/// Decides whether the Mersenne number 2^p-1 is prime with the given primality test.
pub fn isMersennePrime(p: u32, algorithm: PrimalityAlgorithm, gpa: Allocator) !bool {
    return switch (algorithm) {
        .lucas_lehmer => isPrime(p) and !hasSmallFactor(p) and try lucasLehmer(p, gpa),
        .trial_division => isPrime(try mersenneNumber(p)),
    };
}

/// Decides whether an integer is prime by trial division.
pub fn isPrime(number: u64) bool {
    return number > 1 and smallestDivisor(number, 2) == number;
}

/// Lucas-Lehmer test of M=2^p-1 for prime p, iterating s=s^2-2 mod M from s=4, where M is prime when s vanishes after p-2 steps.
pub fn lucasLehmer(p: u32, gpa: Allocator) !bool {
    if (p == 2) return true;

    var M = try Managed.initSet(gpa, 1);
    defer M.deinit();

    try M.shiftLeft(&M, p);

    try M.addScalar(&M, -1);

    var s = try Managed.initSet(gpa, 4);
    defer s.deinit();

    var square = try Managed.init(gpa);
    defer square.deinit();

    for (0..p - 2) |_| {
        try square.sqr(&s);

        try s.truncate(&square, .unsigned, p);

        try square.shiftRight(&square, p);

        try s.add(&s, &square);

        if (s.order(M) != .lt) try s.sub(&s, &M);

        try s.addScalar(&s, -2);

        if (!s.isPositive()) try s.add(&s, &M);
    }

    return s.eqlZero();
}

/// Returns the smallest exponent p not below start for which the Mersenne number 2^p-1 is prime.
pub fn nextMersenneExponent(start: u64, algorithm: PrimalityAlgorithm, gpa: Allocator) !u64 {
    var p = try nextPrime(start);

    while (p <= std.math.maxInt(u32)) : (p = try nextPrime(p + 1)) {
        if (try isMersennePrime(@intCast(p), algorithm, gpa)) return p;
    }

    std.log.err("MERSENNE PRIME SEARCH EXCEEDED THE 32-BIT EXPONENT LIMIT", .{});

    return error.InvalidInput;
}

/// Returns the smallest prime not below start.
pub fn nextPrime(start: u64) !u64 {
    if (start <= 2) return 2;

    var candidate = start | 1;

    while (!isPrime(candidate)) {
        candidate = std.math.add(u64, candidate, 2) catch {
            std.log.err("PRIME NUMBER SEARCH EXCEEDED THE 64-BIT INTEGER LIMIT", .{});

            return error.InvalidInput;
        };
    }

    return candidate;
}

/// Executes the requested prime number operation, printing its progress and exporting the requested files.
pub fn run(io: std.Io, opt: Options, log: bool, gpa: Allocator) !void {
    switch (opt.operation) {
        .check => |check_opt| _ = try runCheck(io, check_opt, log, gpa),
        .factorize => |fact_opt| try runFactorize(io, fact_opt, log, gpa),
        .generate => |gen_opt| try runGenerate(io, gen_opt, log, gpa),
    }
}

/// Tests the primality of a single integer, prints the verdict, and returns it.
pub fn runCheck(io: std.Io, opt: CheckOptions, log: bool, gpa: Allocator) !bool {
    try checkInvalidInput(opt);

    var sw = Stopwatch.init(io, log);

    const algorithm = opt.algorithm orelse defaultPrimality(opt.number == .mersenne);

    const number: ?u64 = if (algorithm == .trial_division) try opt.number.value() else null;

    if (log) try printf(io, "\nTEST PRIMALITY USING {s}", .{algorithmLabel(algorithm)});

    try sw.begin(": ");

    const is_prime = if (number) |n| isPrime(n) else try isMersennePrime(opt.number.mersenne, algorithm, gpa);

    try sw.end();

    if (log) {
        try printf(io, "\n", .{});

        try printNumber(io, opt.number);

        try printf(io, " IS {s}A PRIME NUMBER\n", .{if (is_prime) "" else "NOT "});
    }

    return is_prime;
}

/// Factorizes an integer, prints its prime factors with multiplicities, and exports them.
pub fn runFactorize(io: std.Io, opt: FactorizeOptions, log: bool, gpa: Allocator) !void {
    const number = try opt.number.value();

    if (opt.write.factors) |path| try checkOutputDirectory(io, path);

    var sw = Stopwatch.init(io, log);

    if (log) try printf(io, "\nFACTORIZE NUMBER USING {s}", .{switch (opt.algorithm) {
        .trial_division => algorithmLabel(.trial_division),
    }});

    try sw.begin(": ");

    var factors = switch (opt.algorithm) {
        .trial_division => try factorize(number, gpa),
    };
    defer factors.deinit(gpa);

    try sw.end();

    if (log and factors.nrow() == 0) try printf(io, "\nNUMBER {d} HAS NO PRIME FACTORS\n", .{number});

    if (log and factors.nrow() > 0) {
        try printf(io, "\n{s:20} {s:12}\n", .{ "PRIME FACTOR", "MULTIPLICITY" });

        for (0..factors.nrow()) |i| try printf(io, "{d:20} {d:12}\n", .{ factors.at(i, 0), factors.at(i, 1) });
    }

    if (opt.write.factors) |path| try writeMatrix(u64, io, path, factors);
}

/// Generates consecutive primes or Mersenne exponents, exporting every completed interval and the primes found before a failed search.
pub fn runGenerate(io: std.Io, opt: GenerateOptions, log: bool, gpa: Allocator) !void {
    try checkInvalidInput(opt);

    if (opt.write.primes) |path| try checkOutputDirectory(io, path);

    const start = std.Io.Timestamp.now(io, .real);

    const split = opt.write.interval != null;

    const capacity = if (opt.write.primes == null) 0 else @min(opt.write.interval orelse opt.count, opt.count);

    var primes = try Matrix(u64).init(capacity, 1, gpa);
    defer primes.deinit(gpa);

    var next = switch (opt.sequence) {
        .all => |all| try parseInteger(all.start),
        .mersenne => |mersenne| mersenne.start,
    };

    const algorithm = opt.algorithm orelse defaultPrimality(opt.sequence == .mersenne);

    if (log) try printf(io, "\nGENERATE PRIME NUMBERS USING {s}\n", .{algorithmLabel(algorithm)});

    const label = if (opt.sequence == .all) "PRIME NUMBER" else "MERSENNE EXPONENT";

    if (log) try printf(io, "\n{s:10} {s:20} {s}\n", .{ "INDEX", label, "TIME" });

    for (1..@as(usize, opt.count) + 1) |i| {
        const prime = nextInSequence(opt.sequence, next, algorithm, gpa) catch |err| {
            const pending = if (capacity == 0) 0 else (i - 1) % capacity;

            if (pending > 0) try writePrimes(io, opt.write.primes.?, primes.takeRows(pending), i - 1, split, gpa);

            return err;
        };

        next = prime + 1;

        if (log and (i == 1 or i % opt.log_interval == 0 or i == opt.count)) {
            var buf: [32]u8 = undefined;

            try printf(io, "{d:10} {d:20} {s}\n", .{ i, prime, formatElapsed(&buf, start.untilNow(io, .real)) });
        }

        if (opt.write.primes) |path| {
            const row = (i - 1) % capacity;

            primes.set(row, 0, prime);

            if (row + 1 == capacity or i == opt.count) try writePrimes(io, path, primes.takeRows(row + 1), i, split, gpa);
        }
    }
}

/// Returns the printed name of a primality test or factorization algorithm.
fn algorithmLabel(tag: std.meta.Tag(PrimalityAlgorithm)) []const u8 {
    return switch (tag) {
        .lucas_lehmer => "LUCAS-LEHMER",
        .trial_division => "TRIAL DIVISION",
    };
}

/// Verifies before a long computation that the directory of an output file exists and is writable.
fn checkOutputDirectory(io: std.Io, path: []const u8) !void {
    const directory = std.fs.path.dirname(path) orelse ".";

    std.Io.Dir.cwd().access(io, directory, .{ .write = true }) catch {
        std.log.err("OUTPUT DIRECTORY '{s}' DOES NOT EXIST OR IS NOT WRITABLE", .{directory});

        return error.InvalidInput;
    };
}

/// Returns the default primality test, Lucas-Lehmer for Mersenne numbers and trial division for all other integers.
fn defaultPrimality(is_mersenne: bool) PrimalityAlgorithm {
    return if (is_mersenne) .{ .lucas_lehmer = .{} } else .{ .trial_division = .{} };
}

/// Searches 2^p-1 of prime p for a proper factor q, which has the form 2kp+1 with q=1 or q=7 mod 8 and satisfies 2^p=1 mod q.
fn hasSmallFactor(p: u32) bool {
    const limit = if (p < 32) (@as(u64, 1) << @intCast(p)) - 1 else std.math.maxInt(u31);

    const step = 2 * @as(u64, p);

    const last = @min(limit - 1, step *| (step *| step >> SMALL_FACTOR_SHIFT));

    var q = step + 1;

    while (q <= last) : (q += step) {
        if ((q % 8 == 1 or q % 8 == 7) and powerOfTwoModulo(p, q) == 1) return true;
    }

    return false;
}

/// Returns the Mersenne number 2^p-1, which is representable by 64 bits for exponents up to 64.
fn mersenneNumber(p: u32) !u64 {
    if (p > 64) {
        std.log.err("MERSENNE NUMBER WITH EXPONENT {d} EXCEEDS THE 64-BIT LIMIT OF TRIAL DIVISION", .{p});

        return error.InvalidInput;
    }

    return if (p == 0) 0 else @as(u64, std.math.maxInt(u64)) >> @intCast(64 - p);
}

/// Returns the smallest member of the sequence not below start, a prime or the exponent of a Mersenne prime.
fn nextInSequence(sequence: Sequence, start: u64, algorithm: PrimalityAlgorithm, gpa: Allocator) !u64 {
    return switch (sequence) {
        .all => try nextPrime(start),
        .mersenne => try nextMersenneExponent(start, algorithm, gpa),
    };
}

/// Parses the decimal digits of a non-negative integer representable by 64 bits.
fn parseInteger(digits: []const u8) !u64 {
    for (digits) |digit| if (!std.ascii.isDigit(digit)) {
        std.log.err("NUMBER '{s}' IS NOT A NON-NEGATIVE DECIMAL INTEGER", .{digits});

        return error.InvalidInput;
    };

    return std.fmt.parseInt(u64, digits, 10) catch |err| {
        if (err == error.Overflow) {
            std.log.err("NUMBER '{s}' EXCEEDS THE 64-BIT LIMIT OF TRIAL DIVISION", .{digits});
        } else {
            std.log.err("NUMBER '{s}' IS NOT A NON-NEGATIVE DECIMAL INTEGER", .{digits});
        }

        return error.InvalidInput;
    };
}

/// Returns 2^p mod q for p>0 and q<2^31 by binary exponentiation from the leading bit of p, where 2(q-1)^2 fits into 64 bits.
fn powerOfTwoModulo(p: u32, q: u64) u64 {
    var power, var bits = .{ @as(u64, 1), @bitReverse(p) >> @intCast(@clz(p)) };

    for (0..32 - @clz(p)) |_| {
        power = (power * power << @intCast(bits & 1)) % q;

        bits >>= 1;
    }

    return power;
}

/// Prints an integer in the decimal or Mersenne notation in which it was specified.
fn printNumber(io: std.Io, number: Number) !void {
    switch (number) {
        .decimal => |digits| try printf(io, "{s}", .{digits}),
        .mersenne => |p| try printf(io, "2^{d}-1", .{p}),
    }
}

/// Returns the smallest prime divisor of n>1, given that n has no prime divisor below the prime from.
fn smallestDivisor(n: u64, from: u64) u64 {
    if (n % 2 == 0) return 2;

    var divisor = @max(from, 3);

    while (divisor <= n / divisor) : (divisor += 2) {
        if (n % divisor == 0) return divisor;
    }

    return n;
}

/// Writes primes ending at the 1-based index last, inserting their index range before the file extension for split exports.
fn writePrimes(io: std.Io, path: []const u8, primes: Matrix(u64), last: usize, split: bool, gpa: Allocator) !void {
    if (!split) return try writeMatrix(u64, io, path, primes);

    const split_path = try suffixPath(gpa, path, "{d}-{d}", .{ last + 1 - primes.nrow(), last });
    defer gpa.free(split_path);

    try writeMatrix(u64, io, split_path, primes);
}
