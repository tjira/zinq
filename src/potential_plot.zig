//! Computes potential energy surfaces on a multidimensional grid for plotting and interpolation.

const std = @import("std");

const Allocator = std.mem.Allocator;

const Grid = @import("spatial_grid.zig").Grid;
const Matrix = @import("tensor.zig").Matrix;
const Potential = @import("potential.zig").Potential;
const PotentialOptions = @import("potential.zig").Options;
const Stopwatch = @import("read_write.zig").Stopwatch;

const checkInvalidInput = @import("validation.zig").checkInvalidInput;
const syevdBatch = @import("linear_algebra.zig").syevdBatch;
const writeMatrixHjoin = @import("read_write.zig").writeMatrixHjoin;

/// Configuration options for evaluating and exporting potential energy matrices on a grid.
pub const Options = struct {
    adiabatic: bool = false,
    grid: GridOptions,
    potential: PotentialOptions,
    time: f64 = 0,
    write: Write = .{},
};

/// Spatial domain boundaries and grid point resolution for potential surface evaluation.
const GridOptions = struct {
    bounds: []const [2]f64,
    npoint: u32,
};

/// Result containing the grid points and the potential energy matrix evaluated on them, one row per point.
pub fn Result(comptime T: type) type {
    return struct {
        r: Matrix(T),
        U: Matrix(T),

        /// Deallocates memory allocated for the evaluated potential energy matrix.
        pub fn deinit(self: *@This(), gpa: Allocator) void {
            self.r.deinit(gpa);
            self.U.deinit(gpa);
        }
    };
}

/// File paths for saving potential energy grid values.
const Write = struct {
    potential: ?[]const u8 = null,
};

/// Evaluates the potential on a grid, diagonalizes if adiabatic, and writes the output.
pub fn run(comptime T: type, io: std.Io, opt: Options, log: bool, gpa: Allocator) !Result(T) {
    try checkInvalidInput(opt);

    var sw = Stopwatch.init(io, log);

    var pot = try Potential(T).init(io, opt.potential, gpa);
    defer pot.deinit(gpa);

    if (pot.ndim() != opt.grid.bounds.len) {
        std.log.err("POTENTIAL DIMENSION {d} DOES NOT MATCH THE {d} DIMENSIONS OF THE GRID", .{ pot.ndim(), opt.grid.bounds.len });

        return error.InvalidInput;
    }

    var grid = try Grid(T).init(opt.grid.bounds, opt.grid.npoint, false, false, gpa);
    defer grid.deinit(gpa);

    const nstate, const nrow = .{ pot.nstate(), grid.nrow() };

    var U = try Matrix(T).initZero(nrow, nstate * nstate, gpa);
    errdefer U.deinit(gpa);

    var W = if (opt.adiabatic) try Matrix(T).init(nrow, nstate, gpa) else null;
    defer if (opt.adiabatic) W.?.deinit(gpa);

    var C = if (opt.adiabatic) try Matrix(T).init(nrow, nstate * nstate, gpa) else null;
    defer if (opt.adiabatic) C.?.deinit(gpa);

    try sw.lap("\nMATRIX ALLOCATION: ");

    try pot.evaluateBatch(T, &U, grid.r.?, opt.time);

    try sw.lap("COMPUTE POTENTIAL: ");

    if (opt.adiabatic) {
        try syevdBatch(T, &W.?, &C.?, U);

        U.zero();

        for (0..nrow) |i| for (0..nstate) |j| {
            U.ptr(i, j * nstate + j).* = W.?.at(i, j);
        };

        try sw.lap("SOLVE EIGENVALUES: ");
    }

    if (opt.write.potential) |path| {
        try writeMatrixHjoin(T, io, path, grid.r.?, null, U, null);

        try sw.lap("POTENTIAL WRITTEN: ");
    }

    return .{ .r = try grid.r.?.clone(gpa), .U = U };
}
