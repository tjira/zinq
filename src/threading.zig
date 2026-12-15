//! Resolves thread counts from the input or the 'OMP_NUM_THREADS' environment variable and applies them to OpenBLAS and OpenMP.

const builtin = @import("builtin");
const std = @import("std");

const cblas = @import("cimport.zig").cblas;

/// Thread count for inputs that leave 'nthreads' unset, set once at startup from 'OMP_NUM_THREADS' and otherwise serial.
pub var default_count: u32 = 1;

/// Origin of the default thread count, reported at startup so the effective parallelism is always visible.
pub const DefaultSource = enum {
    builtin,
    environment,
    invalid_environment,
};

/// Sets the default thread count from the first nesting level of 'OMP_NUM_THREADS', keeping one thread when absent or invalid.
pub fn initDefault(environ_map: *const std.process.Environ.Map) DefaultSource {
    const value = environ_map.get("OMP_NUM_THREADS") orelse return .builtin;

    var levels = std.mem.splitScalar(u8, value, ',');

    const count = std.fmt.parseInt(u32, std.mem.trim(u8, levels.first(), " \t"), 10) catch return .invalid_environment;

    if (count == 0) return .invalid_environment;

    default_count = count;

    return .environment;
}

/// Returns the thread count requested by the input, falling back to the default resolved from the environment at startup.
pub fn resolveThreads(nthreads: ?u32) u32 {
    return nthreads orelse default_count;
}

/// Sets the BLAS and OpenMP thread counts equal and within the OpenMP thread limit, since OpenBLAS stalls on a smaller team.
pub fn setBlasThreads(nthreads: u32) void {
    if (comptime builtin.os.tag != .linux) return cblas.openblas_set_num_threads(@intCast(nthreads));

    const count = @min(nthreads, @as(u32, @intCast(@max(1, cblas.omp_get_thread_limit()))));

    cblas.openblas_set_num_threads(@intCast(count));

    cblas.omp_set_num_threads(@intCast(count));
}
