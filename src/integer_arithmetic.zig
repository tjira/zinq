//! Uniform arithmetic of 64-bit and arbitrary precision integers, which lets number-theoretic algorithms be written once for both.

const std = @import("std");

const Allocator = std.mem.Allocator;
const Limb = std.math.big.Limb;
const Managed = std.math.big.int.Managed;

/// Returns the elementary operations on non-negative integers of type u64 or Managed, selected at compile time.
pub fn Integer(comptime T: type) type {
    if (T != u64 and T != Managed) @compileError("TYPE '" ++ @typeName(T) ++ "' UNSUPPORTED");

    return struct {
        /// Creates an integer with the given value, which the caller frees.
        pub fn init(value: u64, gpa: Allocator) !T {
            return if (T == Managed) try Managed.initSet(gpa, value) else value;
        }

        /// Frees the integer.
        pub fn deinit(x: *T) void {
            if (T == Managed) x.deinit();
        }

        /// Adds a value to x, reporting an overflow of the 64-bit range.
        pub fn add(x: *T, value: u64) !void {
            if (T == Managed) try x.addScalar(x, value) else x.* = try std.math.add(u64, x.*, value);
        }

        /// Returns whether bit i of x is set.
        pub fn bit(x: *const T, i: usize) bool {
            const limb = if (T == Managed) x.limbs[i / @bitSizeOf(Limb)] else x.*;

            return (limb >> @intCast(i % @bitSizeOf(@TypeOf(limb)))) & 1 == 1;
        }

        /// Returns the number of bits of x without leading zeros.
        pub fn bitLength(x: *const T) usize {
            return if (T == Managed) x.bitCountAbs() else 64 - @clz(x.*);
        }

        /// Returns a copy of x, which the caller frees.
        pub fn clone(x: *const T) !T {
            return if (T == Managed) try x.clone() else x.*;
        }

        /// Subtracts one from a positive x.
        pub fn decrement(x: *T) !void {
            if (T == Managed) try x.addScalar(x, -1) else x.* -= 1;
        }

        /// Replaces x by the quotient x/d of an exact division.
        pub fn divide(x: *T, d: u64) !void {
            if (T != Managed) {
                x.* /= d;

                return;
            }

            var divisor = try Managed.initSet(x.allocator, d);
            defer divisor.deinit();

            var rest = try Managed.init(x.allocator);
            defer rest.deinit();

            try x.divTrunc(&rest, x, &divisor);
        }

        /// Returns whether x and y are equal.
        pub fn equal(x: *const T, y: *const T) bool {
            return if (T == Managed) x.eql(y.*) else x.* == y.*;
        }

        /// Returns whether x is smaller than the limit.
        pub fn isBelow(x: *const T, limit: u128) bool {
            return if (T == Managed) (x.toInt(u128) catch return false) < limit else x.* < limit;
        }

        /// Assigns a uniformly distributed integer 1<x<end by rejection sampling of integers with the bit length of end.
        pub fn randomize(x: *T, end: *const T, random: std.Random) !void {
            if (T != Managed) {
                x.* = random.intRangeLessThan(u64, 2, end.*);

                return;
            }

            const nlimb = end.len();

            try x.ensureCapacity(nlimb);

            while (true) {
                for (x.limbs[0..nlimb]) |*limb| limb.* = random.int(Limb);

                x.limbs[nlimb - 1] >>= @intCast(@clz(end.limbs[nlimb - 1]));

                x.setMetadata(true, nlimb);

                x.normalize(nlimb);

                if (x.order(end.*) == .lt and !isBelow(x, 2)) return;
            }
        }

        /// Returns the remainder x mod d, using the faster 64-bit division of half limbs for divisors below 2^32.
        pub fn remainder(x: *const T, d: u64) u64 {
            if (T != Managed) return x.* % d;

            var r: u64, var i = .{ 0, x.len() };

            while (i > 0) {
                i -= 1;

                const limb: u64 = x.limbs[i];

                if (d <= std.math.maxInt(u32)) {
                    r = ((r << 32) | (limb >> 32)) % d;
                    r = ((r << 32) | (limb & std.math.maxInt(u32))) % d;
                } else {
                    r = @intCast(((@as(u128, r) << 64) | limb) % d);
                }
            }

            return r;
        }

        /// Assigns a value to x.
        pub fn set(x: *T, value: u64) !void {
            if (T == Managed) try x.set(value) else x.* = value;
        }

        /// Divides x by 2^shift, discarding the remainder.
        pub fn shiftRight(x: *T, shift: usize) !void {
            if (T == Managed) try x.shiftRight(x, shift) else x.* >>= @intCast(shift);
        }

        /// Returns the integer part of the square root of x, saturated at the largest 64-bit integer.
        pub fn sqrt(x: *const T) !u64 {
            if (T != Managed) return std.math.sqrt(x.*);

            var root = try Managed.init(x.allocator);
            defer root.deinit();

            try root.sqrt(x);

            return root.toInt(u64) catch std.math.maxInt(u64);
        }

        /// Returns the arbitrary precision representation of x, which the caller frees.
        pub fn toBig(x: *const T, gpa: Allocator) !Managed {
            return if (T == Managed) try x.cloneWithDifferentAllocator(gpa) else try Managed.initSet(gpa, x.*);
        }

        /// Returns the exponent of the largest power of two that divides a positive x.
        pub fn trailingZeros(x: *const T) usize {
            return if (T == Managed) x.toConst().ctz(x.bitCountAbs()) else @ctz(x.*);
        }
    };
}

/// Returns the residue arithmetic modulo a fixed integer n of type u64 or Managed with reusable storage for intermediate results.
pub fn Modular(comptime T: type) type {
    return struct {
        n: *const T,

        prod: T,
        quot: T,

        /// Prepares the arithmetic modulo n, which has to outlive this instance.
        pub fn init(n: *const T, gpa: Allocator) !@This() {
            var prod = try Integer(T).init(0, gpa);
            errdefer Integer(T).deinit(&prod);

            return .{ .n = n, .prod = prod, .quot = try Integer(T).init(0, gpa) };
        }

        /// Frees the storage of the intermediate results.
        pub fn deinit(self: *@This()) void {
            Integer(T).deinit(&self.prod);
            Integer(T).deinit(&self.quot);
        }

        /// Replaces the residue x by the product xy mod n.
        pub fn multiply(self: *@This(), x: *T, y: *const T) !void {
            if (T == Managed) {
                try self.prod.mul(x, y);

                try self.quot.divTrunc(x, &self.prod, self.n);
            } else if (self.n.* <= std.math.maxInt(u32)) {
                x.* = x.* * y.* % self.n.*;
            } else {
                x.* = @intCast(@as(u128, x.*) * y.* % self.n.*);
            }
        }

        /// Replaces x by base^exponent mod n using binary exponentiation from the leading bit of the exponent.
        pub fn power(self: *@This(), x: *T, base: *const T, exponent: *const T) !void {
            try Integer(T).set(x, 1);

            var i = Integer(T).bitLength(exponent);

            while (i > 0) {
                i -= 1;

                try self.square(x);

                if (Integer(T).bit(exponent, i)) try self.multiply(x, base);
            }
        }

        /// Replaces the residue x by its square x^2 mod n.
        pub fn square(self: *@This(), x: *T) !void {
            if (T != Managed) return try self.multiply(x, x);

            try self.prod.sqr(x);

            try self.quot.divTrunc(x, &self.prod, self.n);
        }
    };
}
