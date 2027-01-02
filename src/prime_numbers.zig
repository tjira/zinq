//! Tests, factorizes, and generates prime numbers by the Miller-Rabin and Lucas-Lehmer tests and by trial division.

const std = @import("std");

const Allocator = std.mem.Allocator;
const Complex = std.math.Complex;
const Managed = std.math.big.int.Managed;

const FileOutput = @import("read_write.zig").FileOutput;
const Integer = @import("integer_arithmetic.zig").Integer;
const Modular = @import("integer_arithmetic.zig").Modular;
const Stopwatch = @import("read_write.zig").Stopwatch;

const checkInvalidInput = @import("validation.zig").checkInvalidInput;
const fftRoots = @import("fourier_transform.zig").fftRoots;
const fftUnordered = @import("fourier_transform.zig").fftUnordered;
const formatElapsed = @import("read_write.zig").formatElapsed;
const printf = @import("read_write.zig").printf;
const resolveSeed = @import("random.zig").resolveSeed;
const seededPrng = @import("random.zig").seededPrng;
const suffixPath = @import("read_write.zig").suffixPath;

/// First 12 primes, which as Miller-Rabin bases decide primality of all integers below 3.18e23.
const MILLER_RABIN_BASES = [_]u64{ 2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37 };

/// Smallest composite number that passes the Miller-Rabin test with the first four bases 2, 3, 5, and 7.
const MILLER_RABIN_FOUR_BASE_LIMIT = 3215031751;

/// Smallest composite number that passes the Miller-Rabin test with all fixed bases.
const MILLER_RABIN_PROOF_LIMIT = 318665857834031151167461;

/// Smallest exponent p for which the Lucas-Lehmer test squares by the fast Fourier transform.
const FFT_MIN_EXPONENT = 3000;

/// Proven upper bound of the rounding error of a digit of the square, below which rounding always yields the exact integer.
const MAX_ROUNDING_ERROR = 0.25;

/// Ratio of the largest trial divisor to the number of bits of an arbitrary precision integer before its Miller-Rabin test.
const PRESIEVE_FACTOR = 2;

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

/// Options for the sequence of all primes p from the starting integer on, optionally only those passing a filter.
const AllSequenceOptions = struct {
    filter: ?Filter = null,
    start: []const u8 = "2",
};

/// Options for the Lucas-Lehmer test of Mersenne numbers, which squares large integers by a fast Fourier transform or exactly.
const LucasLehmerOptions = struct {
    fft: bool = true,
};

/// Options for the sequence of Mersenne primes 2^p-1 with exponents p not smaller than the starting one.
const MersenneSequenceOptions = struct {
    start: u32 = 2,
};

/// Options for the Miller-Rabin test, whose random bases are used only above 3.18e23, where the fixed bases are not a proof.
const MillerRabinOptions = struct {
    rounds: u32 = 40,
    seed: u64 = 0,
};

/// Options for trial division by two and all odd integers up to the square root.
const TrialDivisionOptions = struct {};

/// Method splitting an integer into its prime factors.
pub const FactorizationAlgorithm = union(enum) {
    trial_division: TrialDivisionOptions,
};

/// Output file path for the distinct prime factors and their multiplicities.
const FactorizeWrite = struct {
    factors: ?[]const u8 = null,
};

/// Output file path for the generated primes or Mersenne exponents, optionally split into files of interval primes each.
const GenerateWrite = struct {
    interval: ?u32 = null,
    primes: ?[]const u8 = null,
};

/// Partner of a prime p that must also be prime, p+gap for a given gap or 2p+1 for Sophie Germain primes.
pub const Filter = union(enum) {
    gap: u32,
    sophie,
};

/// Integer specified by its decimal digits or as the Mersenne number 2^p-1 of exponent p.
pub const Number = union(enum) {
    decimal: []const u8,
    mersenne: u32,

    /// Returns the arbitrary precision integer value owned by the caller.
    pub fn value(self: @This(), gpa: Allocator) !Managed {
        return switch (self) {
            .decimal => |digits| try parseInteger(digits, gpa),
            .mersenne => |p| try mersenneNumber(p, gpa),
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
    miller_rabin: MillerRabinOptions,
    trial_division: TrialDivisionOptions,
};

/// Verdict of a primality test, ascending distinct prime factors, or the end of a generated sequence, by the executed operation.
pub const Result = union(enum) {
    check: Verdict,

    factorize: std.ArrayList(Factor),

    generate: Generation,

    /// Frees the factors or the last generated number.
    pub fn deinit(self: *@This(), gpa: Allocator) void {
        switch (self.*) {
            .check => {},
            .factorize => |*factors| freeFactors(factors, gpa),
            .generate => |*generation| generation.deinit(),
        }
    }
};

/// Family of primes to generate in ascending order.
pub const Sequence = union(enum) {
    all: AllSequenceOptions,
    mersenne: MersenneSequenceOptions,
};

/// Outcome of a primality test, separating proven primes from integers that only passed a probabilistic test.
pub const Verdict = enum {
    composite,
    probable_prime,
    prime,
};

/// Prime factor of an integer and the number of times it divides it.
const Factor = struct {
    prime: Managed,

    multiplicity: u64,

    /// Frees the prime factor.
    pub fn deinit(self: *@This()) void {
        self.prime.deinit();
    }
};

/// Last of the generated primes or Mersenne exponents and the 1-based index of the first one that is only a probable prime, if any.
const Generation = struct {
    last: Managed,

    first_probable: ?usize = null,

    /// Frees the last generated number.
    pub fn deinit(self: *@This()) void {
        self.last.deinit();
    }
};

/// Matrix of exact integers formatted row by row until it is written to a file with its dimensions.
const IntegerRows = struct {
    text: std.Io.Writer.Allocating,

    nrow: usize = 0,

    /// Creates an empty matrix.
    fn init(gpa: Allocator) @This() {
        return .{ .text = .init(gpa) };
    }

    /// Frees the formatted rows.
    fn deinit(self: *@This()) void {
        self.text.deinit();
    }

    /// Appends a row with an integer and optionally a second column.
    fn append(self: *@This(), number: *const Managed, second: ?u64, gpa: Allocator) !void {
        if (number.toInt(u64) catch null) |small| {
            try self.text.writer.print("{d:20}", .{small});
        } else {
            const digits = try number.toString(gpa, 10, .lower);
            defer gpa.free(digits);

            try self.text.writer.print("{s:20}", .{digits});
        }

        if (second) |value| try self.text.writer.print(" {d:20}", .{value});

        try self.text.writer.writeByte('\n');

        self.nrow += 1;
    }

    /// Writes the rows with the given number of columns to a file and removes them from the matrix.
    fn flush(self: *@This(), io: std.Io, path: []const u8, ncol: usize) !void {
        var out: FileOutput = undefined;

        try out.open(io, path);
        defer out.close();

        try out.writer.interface.print("{d} {d}\n", .{ self.nrow, ncol });

        try out.writer.interface.writeAll(self.text.written());

        try out.writer.interface.flush();

        self.text.clearRetainingCapacity();

        self.nrow = 0;
    }
};

/// Lucas-Lehmer test of M=2^p-1 for prime p, iterating s=s^2-2 mod M from s=4, where M is prime when s vanishes after p-2 steps.
pub fn lucasLehmer(p: u32, opt: LucasLehmerOptions, gpa: Allocator) !bool {
    if (p == 2) return true;

    if (opt.fft and p >= FFT_MIN_EXPONENT) return try lucasLehmerFft(p, gpa);

    var M = try mersenneNumber(p, gpa);
    defer M.deinit();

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

/// Executes the requested prime number operation, printing its progress and exporting the requested files.
pub fn run(io: std.Io, opt: Options, log: bool, gpa: Allocator) !Result {
    return switch (opt.operation) {
        .check => |check_opt| .{ .check = try runCheck(io, check_opt, log, gpa) },
        .factorize => |fact_opt| .{ .factorize = try runFactorize(io, fact_opt, log, gpa) },
        .generate => |gen_opt| .{ .generate = try runGenerate(io, gen_opt, log, gpa) },
    };
}

/// Tests the primality of a single integer, prints the verdict, and returns it.
pub fn runCheck(io: std.Io, opt: CheckOptions, log: bool, gpa: Allocator) !Verdict {
    try checkInvalidInput(opt);

    const algorithm = opt.algorithm orelse defaultPrimality(opt.number == .mersenne);

    var prng = primalityPrng(io, algorithm);

    var number = if (algorithm == .lucas_lehmer) try Managed.init(gpa) else try opt.number.value(gpa);
    defer number.deinit();

    var sw = Stopwatch.init(io, log);

    if (log) try printf(io, "\nTEST PRIMALITY USING {s}", .{algorithmLabel(algorithm)});

    try sw.begin(": ");

    const verdict = switch (algorithm) {
        .lucas_lehmer => try testMersenne(opt.number.mersenne, algorithm, prng.random(), gpa),
        .miller_rabin, .trial_division => try testNumber(&number, algorithm, prng.random(), gpa),
    };

    try sw.end();

    if (log) {
        try printf(io, "\n", .{});

        try printNumber(io, opt.number);

        try printf(io, " IS {s} NUMBER\n", .{switch (verdict) {
            .composite => "NOT A PRIME",
            .probable_prime => "A PROBABLE PRIME",
            .prime => "A PRIME",
        }});
    }

    return verdict;
}

/// Factorizes an integer, printing every prime factor with its multiplicity as soon as it is found, and exports and returns them.
fn runFactorize(io: std.Io, opt: FactorizeOptions, log: bool, gpa: Allocator) !std.ArrayList(Factor) {
    var n = try opt.number.value(gpa);
    defer n.deinit();

    if (opt.write.factors) |path| try checkOutputDirectory(io, path);

    const start = std.Io.Timestamp.now(io, .real);

    if (log) try printf(io, "\nFACTORIZE NUMBER USING {s}\n", .{switch (opt.algorithm) {
        .trial_division => algorithmLabel(.{ .trial_division = .{} }),
    }});

    const has_factors = (n.toInt(u64) catch 2) > 1;

    if (log and !has_factors) try printf(io, "\nNUMBER {d} HAS NO PRIME FACTORS\n", .{try n.toInt(u64)});

    if (log and has_factors) try printf(io, "\n{s:10} {s:12} {s:14} {s}\n", .{ "INDEX", "MULTIPLICITY", "TIME", "PRIME FACTOR" });

    var rows = IntegerRows.init(gpa);
    defer rows.deinit();

    var factors: std.ArrayList(Factor) = .empty;
    errdefer freeFactors(&factors, gpa);

    var from: u64 = 2;

    while (true) {
        try factors.ensureUnusedCapacity(gpa, 1);

        const factor = try nextFactorOfNumber(&n, from, gpa) orelse break;

        factors.appendAssumeCapacity(factor);

        from = factor.prime.toInt(u64) catch from;

        if (log) {
            const digits = try factor.prime.toString(gpa, 10, .lower);
            defer gpa.free(digits);

            var buf: [32]u8 = undefined;

            const elapsed = formatElapsed(&buf, start.untilNow(io, .real));

            try printf(io, "{d:10} {d:12} {s:14} {s}\n", .{ factors.items.len, factor.multiplicity, elapsed, digits });
        }

        if (opt.write.factors != null) try rows.append(&factor.prime, factor.multiplicity, gpa);
    }

    if (opt.write.factors) |path| try rows.flush(io, path, 2);

    return factors;
}

/// Generates consecutive primes or Mersenne exponents, exporting finished intervals and those found before a failure, and returns the last.
fn runGenerate(io: std.Io, opt: GenerateOptions, log: bool, gpa: Allocator) !Generation {
    try checkInvalidInput(opt);

    if (opt.write.primes) |path| try checkOutputDirectory(io, path);

    const start = std.Io.Timestamp.now(io, .real);

    const algorithm = opt.algorithm orelse defaultPrimality(opt.sequence == .mersenne);

    var prng = primalityPrng(io, algorithm);

    var number = switch (opt.sequence) {
        .all => |all| try parseInteger(all.start, gpa),
        .mersenne => |mersenne| try Managed.initSet(gpa, mersenne.start),
    };

    errdefer number.deinit();

    var rows = IntegerRows.init(gpa);
    defer rows.deinit();

    if (log) try printf(io, "\nGENERATE PRIME NUMBERS USING {s}\n", .{algorithmLabel(algorithm)});

    const label = if (opt.sequence == .all) "PRIME NUMBER" else "MERSENNE EXPONENT";

    if (log) try printf(io, "\n{s:10} {s:14} {s}\n", .{ "INDEX", "TIME", label });

    var first_probable: ?usize = null;

    for (1..@as(usize, opt.count) + 1) |i| {
        const verdict = nextInSequence(opt.sequence, &number, algorithm, prng.random(), gpa) catch |err| {
            if (rows.nrow > 0) try writePrimes(io, opt.write, &rows, i - 1, gpa);

            return err;
        };

        if (verdict == .probable_prime and first_probable == null) first_probable = i;

        if (log and (i == 1 or i % opt.log_interval == 0 or i == opt.count)) {
            const digits = try number.toString(gpa, 10, .lower);
            defer gpa.free(digits);

            var buf: [32]u8 = undefined;

            try printf(io, "{d:10} {s:14} {s}\n", .{ i, formatElapsed(&buf, start.untilNow(io, .real)), digits });
        }

        if (opt.write.primes != null) {
            try rows.append(&number, null, gpa);

            if (rows.nrow == opt.write.interval orelse opt.count or i == opt.count) try writePrimes(io, opt.write, &rows, i, gpa);
        }

        if (i < opt.count) try number.addScalar(&number, 1);
    }

    if (log) if (first_probable) |i| try printf(io, "\nPRIMES FROM INDEX {d} ON ARE PROBABLE PRIMES\n", .{i});

    return .{ .last = number, .first_probable = first_probable };
}

/// Decides whether the Mersenne number 2^p-1 is prime with the given primality test.
fn testMersenne(p: u32, algorithm: PrimalityAlgorithm, random: std.Random, gpa: Allocator) !Verdict {
    if (algorithm == .lucas_lehmer) {
        const is_candidate = try millerRabin(u64, &@as(u64, p), .{}, random, gpa) == .prime and !hasSmallFactor(p);

        return if (is_candidate and try lucasLehmer(p, algorithm.lucas_lehmer, gpa)) .prime else .composite;
    }

    var M = try mersenneNumber(p, gpa);
    defer M.deinit();

    return try testNumber(&M, algorithm, random, gpa);
}

/// Tests the primality of n with an algorithm applicable to general integers, which excludes the Lucas-Lehmer test.
fn testPrimality(comptime T: type, n: *const T, algorithm: PrimalityAlgorithm, random: std.Random, gpa: Allocator) !Verdict {
    return switch (algorithm) {
        .lucas_lehmer => unreachable,
        .miller_rabin => |opt| try millerRabin(T, n, opt, random, gpa),
        .trial_division => if (!Integer(T).isBelow(n, 2) and try smallestDivisor(T, n, 2) == null) .prime else .composite,
    };
}

/// Miller-Rabin test of n=2^s*d+1, a proof with fixed bases below 3.18e23 and otherwise probabilistic with additional random bases.
fn millerRabin(comptime T: type, n: *const T, opt: MillerRabinOptions, random: std.Random, gpa: Allocator) !Verdict {
    if (Integer(T).isBelow(n, 2)) return .composite;

    for (MILLER_RABIN_BASES) |prime| {
        if (Integer(T).remainder(n, prime) == 0) return if (Integer(T).isBelow(n, prime + 1)) .prime else .composite;
    }

    if (T == Managed and hasDivisorBelow(T, n, PRESIEVE_FACTOR * Integer(T).bitLength(n))) return .composite;

    var mod = try Modular(T).init(n, gpa);
    defer mod.deinit();

    var minus_one = try Integer(T).clone(n);
    defer Integer(T).deinit(&minus_one);

    try Integer(T).decrement(&minus_one);

    var base = try Integer(T).init(0, gpa);
    defer Integer(T).deinit(&base);

    const nbase: usize = if (Integer(T).isBelow(n, MILLER_RABIN_FOUR_BASE_LIMIT)) 4 else MILLER_RABIN_BASES.len;

    for (MILLER_RABIN_BASES[0..nbase]) |prime| {
        try Integer(T).set(&base, prime);

        if (!try passesBase(T, &mod, &base, &minus_one, gpa)) return .composite;
    }

    if (Integer(T).isBelow(n, MILLER_RABIN_PROOF_LIMIT)) return .prime;

    for (0..opt.rounds) |_| {
        try Integer(T).randomize(&base, &minus_one, random);

        if (!try passesBase(T, &mod, &base, &minus_one, gpa)) return .composite;
    }

    return .probable_prime;
}

/// Divides the smallest prime factor, which is not below from, out of n and returns it, or returns null once n is reduced below two.
fn nextFactor(comptime T: type, n: *T, from: u64, gpa: Allocator) !?Factor {
    if (Integer(T).isBelow(n, 2)) return null;

    const divisor = try smallestDivisor(T, n, from) orelse {
        const prime = try Integer(T).toBig(n, gpa);

        try Integer(T).set(n, 1);

        return .{ .prime = prime, .multiplicity = 1 };
    };

    var multiplicity: u64 = 0;

    while (Integer(T).remainder(n, divisor) == 0) : (multiplicity += 1) try Integer(T).divide(n, divisor);

    return .{ .prime = try Managed.initSet(gpa, divisor), .multiplicity = multiplicity };
}

/// Advances n to the smallest prime not below it by testing all odd candidates, reporting an overflow of the 64-bit range.
fn nextPrime(comptime T: type, n: *T, algorithm: PrimalityAlgorithm, random: std.Random, gpa: Allocator) !Verdict {
    if (Integer(T).isBelow(n, 3)) {
        try Integer(T).set(n, 2);

        return .prime;
    }

    if (!Integer(T).bit(n, 0)) try Integer(T).add(n, 1);

    while (true) : (try Integer(T).add(n, 2)) {
        const verdict = try testPrimality(T, n, algorithm, random, gpa);

        if (verdict != .composite) return verdict;
    }
}

/// Returns the printed name of a primality test or factorization algorithm.
fn algorithmLabel(algorithm: PrimalityAlgorithm) []const u8 {
    return switch (algorithm) {
        .lucas_lehmer => |opt| if (opt.fft) "LUCAS-LEHMER (FFT)" else "LUCAS-LEHMER",
        .miller_rabin => "MILLER-RABIN",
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

/// Returns the default primality test, Lucas-Lehmer for Mersenne numbers and Miller-Rabin for all other integers.
fn defaultPrimality(is_mersenne: bool) PrimalityAlgorithm {
    return if (is_mersenne) .{ .lucas_lehmer = .{} } else .{ .miller_rabin = .{} };
}

/// Frees the prime factors and their list.
fn freeFactors(factors: *std.ArrayList(Factor), gpa: Allocator) void {
    for (factors.items) |*factor| factor.deinit();

    factors.deinit(gpa);
}

/// Returns whether an odd integer from three up to the limit divides an integer n larger than the limit.
fn hasDivisorBelow(comptime T: type, n: *const T, limit: u64) bool {
    var divisor: u64 = 3;

    while (divisor < limit) : (divisor += 2) if (Integer(T).remainder(n, divisor) == 0) return true;

    return false;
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

/// Lucas-Lehmer test with s split into n digits, whose cyclic convolution with weights 2^(ceil(pi/n)-pi/n) is the square mod 2^p-1.
fn lucasLehmerFft(p: u32, gpa: Allocator) !bool {
    const n = transformLength(p);

    const buffer = try gpa.alloc(Complex(f64), 2 * n);
    defer gpa.free(buffer);

    const bits = try gpa.alloc(u6, n);
    defer gpa.free(bits);

    const z, const roots = .{ buffer[0 .. n / 2], buffer[n / 2 .. n] };

    const digits, const factors = .{ std.mem.bytesAsSlice(f64, std.mem.sliceAsBytes(z)), buffer[n..] };

    fftRoots(f64, roots);

    for (factors, bits, 0..) |*factor, *bit, i| {
        const excess = (n - p * i % n) % n;

        const weight = std.math.exp2(@as(f64, @floatFromInt(excess)) / @as(f64, @floatFromInt(n)));

        factor.* = .init(weight, 2 / (weight * @as(f64, @floatFromInt(n))));

        bit.* = @intCast((p - excess + n - 1) / n);
    }

    @memset(digits, 0);

    digits[0] = 4;

    for (0..p - 2) |_| {
        for (digits, factors) |*digit, factor| digit.* *= factor.re;

        fftUnordered(f64, z, roots, -1, .strict);

        squareSpectrum(z, roots);

        fftUnordered(f64, z, roots, 1, .strict);

        var rounding_error: f64 = 0;

        for (digits, factors) |*digit, factor| {
            const value = digit.* * factor.im;

            digit.* = @round(value);

            {
                @setFloatMode(.optimized);

                rounding_error = @max(rounding_error, @abs(value - digit.*));
            }
        }

        if (rounding_error > MAX_ROUNDING_ERROR) {
            std.log.err("ROUNDING ERROR {d} EXCEEDS THE PROVEN BOUND DUE TO A HARDWARE OR SOFTWARE FAULT", .{rounding_error});

            return error.RoundingErrorExceeded;
        }

        var carry: i64, var i: usize = .{ -2, 0 };

        while (i < n or carry != 0) : (i += 1) {
            const digit, const bit = .{ &digits[i % n], bits[i % n] };

            const sum = @as(i64, @intFromFloat(digit.*)) + carry;

            carry = (sum + (@as(i64, 1) << (bit - 1))) >> bit;

            digit.* = @floatFromInt(sum - (carry << bit));
        }
    }

    return std.mem.allEqual(f64, digits, 0);
}

/// Returns the Mersenne number 2^p-1 owned by the caller.
fn mersenneNumber(p: u32, gpa: Allocator) !Managed {
    var M = try Managed.initSet(gpa, 1);
    errdefer M.deinit();

    try M.shiftLeft(&M, p);

    try M.addScalar(&M, -1);

    return M;
}

/// Divides the smallest prime factor out of a number, using 64-bit arithmetic whenever the number fits.
fn nextFactorOfNumber(number: *Managed, from: u64, gpa: Allocator) !?Factor {
    var small = number.toInt(u64) catch return try nextFactor(Managed, number, from, gpa);

    const factor = try nextFactor(u64, &small, from, gpa);

    try number.set(small);

    return factor;
}

/// Advances number to the smallest member of the sequence not below it, a prime or the exponent of a Mersenne prime.
fn nextInSequence(sequence: Sequence, number: *Managed, algorithm: PrimalityAlgorithm, random: std.Random, gpa: Allocator) !Verdict {
    return switch (sequence) {
        .all => |all| try nextPrimeWithPartner(number, all.filter, algorithm, random, gpa),
        .mersenne => try nextMersenneExponent(number, algorithm, random, gpa),
    };
}

/// Advances number to the smallest prime not below it, using 64-bit arithmetic whenever the prime fits.
fn nextPrimeOfNumber(number: *Managed, algorithm: PrimalityAlgorithm, random: std.Random, gpa: Allocator) !Verdict {
    if (number.toInt(u64) catch null) |value| {
        var small = value;

        if (nextPrime(u64, &small, algorithm, random, gpa) catch null) |verdict| {
            try number.set(small);

            return verdict;
        }

        try number.set(@as(u128, 1) << 64);
    }

    return try nextPrime(Managed, number, algorithm, random, gpa);
}

/// Advances number to the smallest exponent p not below it for which the Mersenne number 2^p-1 is prime.
fn nextMersenneExponent(number: *Managed, algorithm: PrimalityAlgorithm, random: std.Random, gpa: Allocator) !Verdict {
    var p = try number.toInt(u64);

    while (true) : (p += 1) {
        _ = try nextPrime(u64, &p, .{ .miller_rabin = .{} }, random, gpa);

        if (p > std.math.maxInt(u32)) break;

        const verdict = try testMersenne(@intCast(p), algorithm, random, gpa);

        if (verdict == .composite) continue;

        try number.set(p);

        return verdict;
    }

    std.log.err("MERSENNE PRIME SEARCH EXCEEDED THE 32-BIT EXPONENT LIMIT", .{});

    return error.InvalidInput;
}

/// Advances number to the smallest prime p not below it whose partner given by the filter, if any, is also prime, with a verdict for both.
fn nextPrimeWithPartner(number: *Managed, filter: ?Filter, algorithm: PrimalityAlgorithm, random: std.Random, gpa: Allocator) !Verdict {
    var partner = try Managed.init(gpa);
    defer partner.deinit();

    while (true) : (try number.addScalar(number, 1)) {
        const verdict = try nextPrimeOfNumber(number, algorithm, random, gpa);

        switch (filter orelse return verdict) {
            .gap => |gap| try partner.addScalar(number, gap),
            .sophie => {
                try partner.add(number, number);

                try partner.addScalar(&partner, 1);
            },
        }

        const partner_verdict = try testNumber(&partner, algorithm, random, gpa);

        if (partner_verdict != .composite) return if (verdict == .prime) partner_verdict else verdict;
    }
}

/// Checks the Miller-Rabin condition b^d=1 or b^(2^r*d)=-1 mod n for some r<s with n-1=2^s*d and odd d.
fn passesBase(comptime T: type, mod: *Modular(T), base: *const T, minus_one: *const T, gpa: Allocator) !bool {
    const s = Integer(T).trailingZeros(minus_one);

    var d = try Integer(T).clone(minus_one);
    defer Integer(T).deinit(&d);

    try Integer(T).shiftRight(&d, s);

    var x = try Integer(T).init(1, gpa);
    defer Integer(T).deinit(&x);

    try mod.power(&x, base, &d);

    if (Integer(T).isBelow(&x, 2) or Integer(T).equal(&x, minus_one)) return true;

    for (1..s) |_| {
        try mod.square(&x);

        if (Integer(T).equal(&x, minus_one)) return true;
    }

    return false;
}

/// Parses the decimal digits of a non-negative integer owned by the caller.
fn parseInteger(digits: []const u8, gpa: Allocator) !Managed {
    const is_valid = for (digits) |digit| {
        if (!std.ascii.isDigit(digit)) break false;
    } else digits.len > 0;

    if (!is_valid) {
        std.log.err("NUMBER '{s}' IS NOT A NON-NEGATIVE DECIMAL INTEGER", .{digits});

        return error.InvalidInput;
    }

    var number = try Managed.init(gpa);
    errdefer number.deinit();

    try number.setString(10, digits);

    return number;
}

/// Returns the generator of the random Miller-Rabin bases, seeded by the options of the test.
fn primalityPrng(io: std.Io, algorithm: PrimalityAlgorithm) std.Random.DefaultPrng {
    return seededPrng(resolveSeed(io, if (algorithm == .miller_rabin) algorithm.miller_rabin.seed else 0));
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

/// Returns the smallest prime divisor of n>1 up to its square root or null for prime n, given no prime divisor below the prime from.
fn smallestDivisor(comptime T: type, n: *const T, from: u64) !?u64 {
    if (!Integer(T).bit(n, 0)) return if (Integer(T).isBelow(n, 3)) null else 2;

    const limit = try Integer(T).sqrt(n);

    var divisor = @max(from, 3);

    while (divisor <= limit) : (divisor = try std.math.add(u64, divisor, 2)) {
        if (Integer(T).remainder(n, divisor) == 0) return divisor;
    }

    return null;
}

/// Squares a real sequence given by the bit-reversed spectrum z of its even elements plus i times its odd elements.
fn squareSpectrum(z: []Complex(f64), roots: []const Complex(f64)) void {
    const n, const shift = .{ z.len, @as(u6, @intCast(@bitSizeOf(usize) - @ctz(z.len))) };

    z[1] = z[1].mul(z[1]);

    for (roots[n / 2 ..], 0..) |root, k| {
        const a, const b = .{ &z[@bitReverse(k) >> shift], &z[@bitReverse((n - k) % n) >> shift] };

        const u, const v = .{ a.*, b.* };

        const odd = u.sub(v.conjugate());

        const shifted = Complex(f64).init((1 + root.re) / 4, root.im / 4).mul(odd.mul(odd));

        a.*, b.* = .{ u.mul(u).sub(shifted), v.mul(v).sub(shifted.conjugate()) };
    }
}

/// Tests the primality of a number, using 64-bit arithmetic whenever the number fits.
fn testNumber(number: *const Managed, algorithm: PrimalityAlgorithm, random: std.Random, gpa: Allocator) !Verdict {
    const small = number.toInt(u64) catch return try testPrimality(Managed, number, algorithm, random, gpa);

    return try testPrimality(u64, &small, algorithm, random, gpa);
}

/// Writes primes ending at the 1-based index last, inserting their index range before the file extension for split exports.
fn writePrimes(io: std.Io, write: GenerateWrite, primes: *IntegerRows, last: usize, gpa: Allocator) !void {
    if (write.interval == null) return try primes.flush(io, write.primes.?, 1);

    const split_path = try suffixPath(gpa, write.primes.?, "{d}-{d}", .{ last + 1 - primes.nrow, last });
    defer gpa.free(split_path);

    try primes.flush(io, split_path, 1);
}

/// Returns the smallest n=2^m with the proven rounding error m*n*4^b/2^46 of the square of n digits with b=ceil(p/n) bits below 1/4.
fn transformLength(p: u32) usize {
    var n: usize = 64;

    while (@ctz(n) * n >= std.math.shr(usize, 1 << 44, 2 * ((p + n - 1) / n))) n *= 2;

    return n;
}
