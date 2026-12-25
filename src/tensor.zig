//! Multi-dimensional array (tensor, matrix, vector) containers for numerical physics and linear algebra.

const std = @import("std");

const Allocator = std.mem.Allocator;

const Precision = @import("value.zig").Precision;
const Stopwatch = @import("read_write.zig").Stopwatch;
const Value = @import("value.zig").Value;

const checkInvalidInput = @import("validation.zig").checkInvalidInput;
const fillDistribution = @import("random.zig").fillDistribution;
const gemm = @import("linear_algebra.zig").gemm;
const isDualMatrix = @import("value.zig").isDualMatrix;
const printMatrix = @import("read_write.zig").printMatrix;
const printTensor = @import("read_write.zig").printTensor;
const printf = @import("read_write.zig").printf;
const readMatrix = @import("read_write.zig").readMatrix;
const readTensor = @import("read_write.zig").readTensor;
const readTensorRank = @import("read_write.zig").readTensorRank;
const resolveSeed = @import("random.zig").resolveSeed;
const resolveThreads = @import("threading.zig").resolveThreads;
const seededPrng = @import("random.zig").seededPrng;
const setBlasThreads = @import("threading.zig").setBlasThreads;
const syevd = @import("linear_algebra.zig").syevd;
const writeMatrix = @import("read_write.zig").writeMatrix;
const writeTensor = @import("read_write.zig").writeTensor;

/// Largest difference of opposite elements of a symmetric matrix relative to its largest element, allowing for rounded input files.
const SYMMETRY_TOLERANCE = 1e-6;

/// Configuration options for executing tensor and matrix transformations from data files.
pub const Options = struct {
    operation: Operation,
    precision: Precision = .f64,
};

/// Parameters, logging preferences, and output destinations for symmetric eigendecomposition.
pub const EigOptions = struct {
    matrix: MatrixSource,
    log: EigLog = .{},
    nthreads: ?u32 = null,
    write: EigWrite = .{},
};

/// Parameters, logging preferences, and output destinations for matrix formatting.
pub const FormatOptions = struct {
    complex: bool = false,
    log: FormatLog = .{},
    matrix: []const u8,
    write: FormatWrite = .{},
};

/// Parameters and output destinations for matrix-matrix multiplication.
pub const MatmulOptions = struct {
    a: MatrixSource,
    b: MatrixSource,
    alpha: f64 = 1,
    log: MatmulLog = .{},
    nthreads: ?u32 = null,
    trans_a: bool = false,
    trans_b: bool = false,
    write: MatmulWrite = .{},
};

/// Parameters, distribution type, and output destinations for random matrix generation.
pub const RandomOptions = struct {
    distribution: RandomDistribution = .{ .normal = .{} },
    log: RandomLog = .{},
    seed: u64 = 0,
    shape: [2]usize,
    symmetric: bool = false,
    write: RandomWrite = .{},
};

/// Flags for printing computed eigenvalues and eigenvectors to terminal output.
pub const EigLog = struct {
    eigenvalues: bool = false,
    eigenvectors: bool = false,
};

/// Output target file paths for saving computed eigenvalues and eigenvectors.
pub const EigWrite = struct {
    eigenvalues: ?[]const u8 = null,
    eigenvectors: ?[]const u8 = null,
};

/// Flags for printing formatted matrices to terminal output.
pub const FormatLog = struct {
    matrix: bool = false,
};

/// Output target file paths for saving formatted matrices.
pub const FormatWrite = struct {
    matrix: ?[]const u8 = null,
};

/// Flags for printing computed matrix multiplication quantities to terminal output.
pub const MatmulLog = struct {
    product: bool = false,
};

/// Output target file paths for saving matrix multiplication products.
pub const MatmulWrite = struct {
    product: ?[]const u8 = null,
};

/// Source specification for loading matrix operators from disk or generating them procedurally.
pub const MatrixSource = union(enum) {
    file: []const u8,
    random: RandomOptions,
};

/// Mean and standard deviation parameters for Gaussian random number generation.
pub const NormalDistribution = struct {
    mean: f64 = 0,
    std: f64 = 1,
};

/// Tagged union specifying the linear algebra operation to execute.
pub const Operation = union(enum) {
    eig: EigOptions,
    format: FormatOptions,
    matmul: MatmulOptions,
    random: RandomOptions,
};

/// Probability distribution specifier for pseudorandom number sampling.
pub const RandomDistribution = union(enum) {
    normal: NormalDistribution,
    uniform: UniformDistribution,
};

/// Flags for printing generated random matrices to terminal output.
pub const RandomLog = struct {
    matrix: bool = false,
};

/// Output target file paths for saving generated random matrices.
pub const RandomWrite = struct {
    matrix: ?[]const u8 = null,
};

/// Interval bounds for uniform pseudorandom number generation.
pub const UniformDistribution = struct {
    max: f64 = 1,
    min: f64 = 0,
};

/// Returns a 2D matrix type representing linear operators or grids in coordinate space.
pub fn Matrix(comptime T: type) type {
    return struct {
        data: []T,
        shape: [2]usize,

        /// Shared element-wise container operations bound to this type.
        const C = Common(@This(), T);

        /// Allocates memory for a matrix of size rows * cols.
        pub fn init(rows: usize, cols: usize, gpa: std.mem.Allocator) !@This() {
            return .{ .data = try gpa.alloc(T, try std.math.mul(usize, rows, cols)), .shape = .{ rows, cols } };
        }

        /// Frees the allocated memory of the container.
        pub const deinit = C.deinit;

        /// Adds a scaled container of the same shape in-place.
        pub const addScaled = C.addScaled;

        /// Flattens the container into a 1D vector view.
        pub const asVector = C.asVector;

        /// Creates a deep copy of the container.
        pub const clone = C.clone;

        /// Copies the elements of a container of the same shape.
        pub const copyFrom = C.copyFrom;

        /// Divides all elements by a scalar in-place.
        pub const divs = C.divs;

        /// Fills all elements with a uniform scalar value.
        pub const fill = C.fill;

        /// Returns the maximum absolute value of the elements.
        pub const maxAbs = C.maxAbs;

        /// Multiplies all elements by a scalar in-place.
        pub const muls = C.muls;

        /// Computes the root-mean-square value of the elements.
        pub const rms = C.rms;

        /// Sets all elements to zero.
        pub const zero = C.zero;

        /// Adds a scalar to every diagonal element of a square matrix, shifting all its eigenvalues by alpha.
        pub fn addDiagonal(self: *@This(), alpha: T) void {
            std.debug.assert(self.shape[0] == self.shape[1]);

            for (0..self.shape[0]) |i| self.ptr(i, i).* += alpha;
        }

        /// Promotes the 2D matrix to a rank-2 tensor representation.
        pub fn asTensor(self: @This()) Tensor(T, 2) {
            return .{ .data = self.data, .shape = self.shape };
        }

        /// Returns the matrix element at row i and column j.
        pub fn at(self: @This(), i: usize, j: usize) T {
            std.debug.assert(i < self.shape[0] and j < self.shape[1]);

            return self.data[i * self.shape[1] + j];
        }

        /// Wraps an existing slice into a 2D matrix view of size rows * cols.
        pub fn fromSlice(rows: usize, cols: usize, data: []T) @This() {
            std.debug.assert(data.len == rows * cols);

            return .{ .data = data, .shape = .{ rows, cols } };
        }

        /// Allocates a matrix and initializes all elements to zero.
        pub fn initZero(rows: usize, cols: usize, gpa: std.mem.Allocator) !@This() {
            var A = try @This().init(rows, cols, gpa);

            A.zero();

            return A;
        }

        /// Returns the number of columns in the matrix.
        pub fn ncol(self: @This()) usize {
            return self.shape[1];
        }

        /// Returns the number of rows in the matrix.
        pub fn nrow(self: @This()) usize {
            return self.shape[0];
        }

        /// Returns a pointer to the matrix element at row i and column j.
        pub fn ptr(self: *@This(), i: usize, j: usize) *T {
            std.debug.assert(i < self.shape[0] and j < self.shape[1]);

            return &self.data[i * self.shape[1] + j];
        }

        /// Reshapes the 2D matrix into a new 2D matrix view of dimensions rows by cols.
        pub fn reshape(self: @This(), rows: usize, cols: usize) @This() {
            return fromSlice(rows, cols, self.data);
        }

        /// Returns a 1D vector view of the specified row.
        pub fn row(self: @This(), i: usize) Vector(T) {
            return Vector(T).fromSlice(self.rowSlice(i));
        }

        /// Reshapes the specified row vector into a 2D matrix view of dimensions rows by cols.
        pub fn rowMatrix(self: @This(), i: usize, rows: usize, cols: usize) Matrix(T) {
            return fromSlice(rows, cols, self.rowSlice(i));
        }

        /// Returns a slice view of the specified row.
        pub fn rowSlice(self: @This(), i: usize) []T {
            std.debug.assert(i < self.shape[0]);

            return self.data[i * self.shape[1] .. (i + 1) * self.shape[1]];
        }

        /// Assigns scalar matrix element at row i and column j.
        pub fn set(self: *@This(), i: usize, j: usize, val: T) void {
            self.ptr(i, j).* = val;
        }

        /// Returns a submatrix view spanning a contiguous range of rows from start to start + count.
        pub fn sliceRows(self: @This(), start: usize, count: usize) @This() {
            std.debug.assert(start + count <= self.shape[0]);

            return fromSlice(count, self.shape[1], self.data[start * self.shape[1] .. (start + count) * self.shape[1]]);
        }

        /// Symmetrizes a square matrix in-place by averaging off-diagonal elements.
        pub fn symmetrize(self: *@This()) void {
            std.debug.assert(self.shape[0] == self.shape[1]);

            for (0..self.shape[0]) |i| for (i + 1..self.shape[1]) |j| {
                const avg = Value(T).init(self.at(i, j)).add(Value(T).init(self.at(j, i))).divs(2).val;

                self.ptr(i, j).*, self.ptr(j, i).* = .{ avg, avg };
            };
        }

        /// Returns a submatrix view consisting of the first n rows.
        pub fn takeRows(self: @This(), n: usize) @This() {
            return self.sliceRows(0, n);
        }

        /// Returns the trace of a square matrix, the sum of its diagonal elements.
        pub fn trace(self: @This()) T {
            std.debug.assert(self.shape[0] == self.shape[1]);

            var sum: T = 0;

            for (0..self.shape[0]) |i| sum += self.at(i, i);

            return sum;
        }
    };
}

/// Generic container holding computed multi-dimensional tensors or matrices.
pub fn Result(comptime T: type) type {
    return struct {
        tensors: []Matrix(T),

        complex: ?Matrix(std.math.Complex(T)) = null,

        /// Deallocates memory associated with the result tensors.
        pub fn deinit(self: *@This(), gpa: Allocator) void {
            freeMatrices(T, self.tensors, gpa);

            if (self.complex) |*M| M.deinit(gpa);
        }
    };
}

/// Returns a multi-dimensional array type of rank N for physics tensors.
pub fn Tensor(comptime T: type, comptime N: usize) type {
    return struct {
        data: []T,
        shape: [N]usize,

        /// Shared element-wise container operations bound to this type.
        const C = Common(@This(), T);

        /// Allocates memory for a tensor with the given multi-index shape.
        pub fn init(shape: [N]usize, gpa: std.mem.Allocator) !@This() {
            var size: usize = 1;

            for (shape) |dim| size = try std.math.mul(usize, size, dim);

            return .{ .data = try gpa.alloc(T, size), .shape = shape };
        }

        /// Frees the allocated memory of the container.
        pub const deinit = C.deinit;

        /// Adds a scaled container of the same shape in-place.
        pub const addScaled = C.addScaled;

        /// Flattens the container into a 1D vector view.
        pub const asVector = C.asVector;

        /// Creates a deep copy of the container.
        pub const clone = C.clone;

        /// Fills all elements with a uniform scalar value.
        pub const fill = C.fill;

        /// Sets all elements to zero.
        pub const zero = C.zero;

        /// Reshapes the N-dimensional tensor into a 2D matrix with the leading half of the axes as rows.
        pub fn asMatrix(self: @This()) Matrix(T) {
            const half = (N + 1) / 2;

            const rows = shapeSize(half, self.shape[0..half].*);

            const cols = shapeSize(N - half, self.shape[half..].*);

            return .{ .data = self.data, .shape = .{ rows, cols } };
        }

        /// Promotes the tensor to a tensor representation to satisfy the tensor interface.
        pub fn asTensor(self: @This()) @This() {
            return self;
        }

        /// Returns the tensor element at the specified multi-index coordinate.
        pub fn at(self: @This(), indx: [N]usize) T {
            return self.data[self.offset(indx)];
        }

        /// Wraps an existing memory buffer into an N-dimensional tensor view of the given shape.
        pub fn fromSlice(shape: [N]usize, data: []T) @This() {
            std.debug.assert(data.len == shapeSize(N, shape));

            return .{ .data = data, .shape = shape };
        }

        /// Allocates a tensor and initializes all elements to zero.
        pub fn initZero(shape: [N]usize, gpa: std.mem.Allocator) !@This() {
            var U = try @This().init(shape, gpa);

            U.zero();

            return U;
        }

        /// Reshapes the N-dimensional tensor into a 2D matrix view of dimensions rows by cols.
        pub fn matrixView(self: @This(), rows: usize, cols: usize) Matrix(T) {
            return Matrix(T).fromSlice(rows, cols, self.data);
        }

        /// Returns a pointer to the tensor element at the specified multi-index coordinate.
        pub fn ptr(self: *@This(), indx: [N]usize) *T {
            return &self.data[self.offset(indx)];
        }

        /// Assigns scalar tensor element at multi-dimensional coordinate indx.
        pub fn set(self: *@This(), indx: [N]usize, val: T) void {
            self.ptr(indx).* = val;
        }

        /// Returns a sub-tensor view along the leading dimension at the specified index.
        pub fn slice(self: @This(), i: usize) if (N > 1) Tensor(T, N - 1) else void {
            if (comptime N <= 1) @compileError("TENSOR RANK MUST BE GREATER THAN 1 TO SLICE");

            std.debug.assert(i < self.shape[0]);

            const sub_shape: [N - 1]usize = self.shape[1..].*;

            const sub_size = shapeSize(N - 1, sub_shape);

            return .{ .data = self.data[i * sub_size .. (i + 1) * sub_size], .shape = sub_shape };
        }

        /// Computes the row-major linear offset of a multi-index.
        fn offset(self: @This(), indx: [N]usize) usize {
            var idx: usize, var str: usize = .{ 0, 1 };

            inline for (0..N) |k| {
                const j = N - 1 - k;

                std.debug.assert(indx[j] < self.shape[j]);

                idx, str = .{ idx + indx[j] * str, str * self.shape[j] };
            }

            return idx;
        }
    };
}

/// Returns a 1D vector type representing physical coordinates or state vectors.
pub fn Vector(comptime T: type) type {
    return struct {
        data: []T,
        shape: [1]usize,

        /// Shared element-wise container operations bound to this type.
        const C = Common(@This(), T);

        /// Allocates memory for a vector of the specified size.
        pub fn init(size: usize, gpa: std.mem.Allocator) !@This() {
            return .{ .data = try gpa.alloc(T, size), .shape = .{size} };
        }

        /// Frees the allocated memory of the container.
        pub const deinit = C.deinit;

        /// Creates a deep copy of the container.
        pub const clone = C.clone;

        /// Copies the elements of a container of the same shape.
        pub const copyFrom = C.copyFrom;

        /// Divides all elements by a scalar in-place.
        pub const divs = C.divs;

        /// Fills all elements with a uniform scalar value.
        pub const fill = C.fill;

        /// Multiplies all elements by a scalar in-place.
        pub const muls = C.muls;

        /// Sets all elements to zero.
        pub const zero = C.zero;

        /// Promotes the 1D vector to a 2D column matrix (N x 1).
        pub fn asMatrix(self: @This()) Matrix(T) {
            return .{ .data = self.data, .shape = .{ self.shape[0], 1 } };
        }

        /// Promotes the 1D vector to a rank-1 tensor representation.
        pub fn asTensor(self: @This()) Tensor(T, 1) {
            return .{ .data = self.data, .shape = self.shape };
        }

        /// Returns the vector element at index i.
        pub fn at(self: @This(), i: usize) T {
            return self.data[i];
        }

        /// Wraps an existing slice into a 1D vector view.
        pub fn fromSlice(data: []T) @This() {
            return .{ .data = data, .shape = .{data.len} };
        }

        /// Allocates a vector and initializes all elements to zero.
        pub fn initZero(size: usize, gpa: std.mem.Allocator) !@This() {
            var v = try @This().init(size, gpa);

            v.zero();

            return v;
        }

        /// Returns the number of elements in the vector.
        pub fn length(self: @This()) usize {
            return self.shape[0];
        }

        /// Returns a pointer to the vector element at index i.
        pub fn ptr(self: *@This(), i: usize) *T {
            return &self.data[i];
        }

        /// Assigns scalar vector element at linear coordinate i.
        pub fn set(self: *@This(), i: usize, val: T) void {
            self.data[i] = val;
        }

        /// Returns a subvector view spanning a contiguous range of elements from start to start + len.
        pub fn slice(self: @This(), start: usize, len: usize) @This() {
            return fromSlice(self.data[start .. start + len]);
        }
    };
}

/// Element-wise operations shared by all dense containers storing a flat data slice and a shape array.
fn Common(comptime Self: type, comptime T: type) type {
    return struct {
        /// Frees the allocated memory of the container.
        pub fn deinit(self: *Self, gpa: std.mem.Allocator) void {
            gpa.free(self.data);
        }

        /// Adds a scaled container of the same shape in-place, self = self + alpha * other.
        pub fn addScaled(self: *Self, other: Self, alpha: T) void {
            std.debug.assert(std.mem.eql(usize, &self.shape, &other.shape));

            for (self.data, other.data) |*x, y| x.* += alpha * y;
        }

        /// Flattens the container into a 1D vector view.
        pub fn asVector(self: Self) Vector(T) {
            return Vector(T).fromSlice(self.data);
        }

        /// Creates a deep copy of the container using the provided allocator.
        pub fn clone(self: Self, gpa: std.mem.Allocator) !Self {
            return .{ .data = try gpa.dupe(T, self.data), .shape = self.shape };
        }

        /// Copies the elements of a container of the same shape into this one.
        pub fn copyFrom(self: *Self, src: Self) void {
            std.debug.assert(std.mem.eql(usize, &self.shape, &src.shape));

            @memcpy(self.data, src.data);
        }

        /// Divides all elements by a scalar in-place.
        pub fn divs(self: *Self, scalar: T) void {
            for (self.data) |*x| x.* = Value(T).init(x.*).div(Value(T).init(scalar)).val;
        }

        /// Fills all elements with a uniform scalar value.
        pub fn fill(self: *Self, scalar: T) void {
            @memset(self.data, scalar);
        }

        /// Returns the maximum absolute value of the elements.
        pub fn maxAbs(self: Self) T {
            var max_val: T = 0;

            for (self.data) |x| {
                if (std.math.isNan(x)) return x;

                max_val = @max(max_val, @abs(x));
            }

            return max_val;
        }

        /// Multiplies all elements by a scalar in-place.
        pub fn muls(self: *Self, scalar: T) void {
            for (self.data) |*x| x.* = Value(T).init(x.*).mul(Value(T).init(scalar)).val;
        }

        /// Computes the root-mean-square value of the elements.
        pub fn rms(self: Self) T {
            if (self.data.len == 0) return 0;

            const scale = maxAbs(self);

            if (scale == 0 or !std.math.isFinite(scale)) return scale;

            var sum_sq: T = 0;

            for (self.data) |x| sum_sq += (x / scale) * (x / scale);

            return scale * @sqrt(sum_sq / @as(T, @floatFromInt(self.data.len)));
        }

        /// Sets all elements to zero.
        pub fn zero(self: *Self) void {
            @memset(self.data, std.mem.zeroes(T));
        }
    };
}

/// Copies the dst-shaped block of a real or dual matrix src starting at row row_off and column col_off into dst.
pub fn copyBlock(dst: anytype, src: anytype, row_off: usize, col_off: usize) void {
    if (comptime isDualMatrix(@TypeOf(src))) {
        copyBlock(&dst.val, src.val, row_off, col_off);

        return copyBlock(&dst.der, src.der, row_off, col_off);
    }

    std.debug.assert(row_off + dst.nrow() <= src.nrow() and col_off + dst.ncol() <= src.ncol());

    for (0..dst.nrow()) |i| @memcpy(dst.rowSlice(i), src.rowSlice(row_off + i)[col_off .. col_off + dst.ncol()]);
}

/// Copies a real or dual matrix src into the src-shaped block of dst starting at row row_off and column col_off, the inverse of copyBlock.
pub fn pasteBlock(dst: anytype, src: anytype, row_off: usize, col_off: usize) void {
    if (comptime isDualMatrix(@TypeOf(src))) {
        pasteBlock(&dst.val, src.val, row_off, col_off);

        return pasteBlock(&dst.der, src.der, row_off, col_off);
    }

    std.debug.assert(row_off + src.nrow() <= dst.nrow() and col_off + src.ncol() <= dst.ncol());

    for (0..src.nrow()) |i| @memcpy(dst.rowSlice(row_off + i)[col_off .. col_off + src.ncol()], src.rowSlice(i));
}

/// Frees every matrix in an owned slice and the slice itself when it is non-empty.
pub fn freeMatrices(comptime T: type, mats: []Matrix(T), gpa: Allocator) void {
    for (mats) |*m| m.deinit(gpa);

    if (mats.len > 0) gpa.free(mats);
}

/// Frees every vector of a heap-allocated slice and the slice itself, treating the empty slice as unallocated.
pub fn freeVectors(comptime T: type, vecs: []Vector(T), gpa: Allocator) void {
    for (vecs) |*v| v.deinit(gpa);

    if (vecs.len > 0) gpa.free(vecs);
}

/// Allocates n zero-initialized matrices of shape rows by cols, freeing the partial set on failure.
pub fn initMatrices(comptime T: type, n: usize, rows: usize, cols: usize, gpa: Allocator) ![]Matrix(T) {
    const mats = try gpa.alloc(Matrix(T), n);

    errdefer gpa.free(mats);

    var done: usize = 0;

    errdefer for (mats[0..done]) |*m| m.deinit(gpa);

    while (done < n) : (done += 1) mats[done] = try Matrix(T).initZero(rows, cols, gpa);

    return mats;
}

/// Executes tensor or matrix operations specified by options and writes results to files.
pub fn run(comptime T: type, io: std.Io, opt: Options, log: bool, gpa: Allocator) !Result(T) {
    switch (opt.operation) {
        .eig => |eig_opt| return try runEig(T, io, eig_opt, log, gpa),
        .format => |form_opt| return try runFormat(T, io, form_opt, log, gpa),
        .matmul => |matmul_opt| return try runMatmul(T, io, matmul_opt, log, gpa),
        .random => |rand_opt| return try runRandom(T, io, rand_opt, log, gpa),
    }
}

/// Computes eigenvalues and eigenvectors of a symmetric matrix from an input file.
pub fn runEig(comptime T: type, io: std.Io, opt: EigOptions, log: bool, gpa: Allocator) !Result(T) {
    try checkInvalidInput(opt);

    setBlasThreads(resolveThreads(opt.nthreads));

    var sw = Stopwatch.init(io, log);

    try sw.begin("\nINITIALIZE MATRIX: ");

    var A = try initMatrix(T, io, opt.matrix, gpa);
    defer A.deinit(gpa);

    if (A.nrow() != A.ncol()) {
        std.log.err("EIGENVALUE DECOMPOSITION REQUIRES A SQUARE MATRIX", .{});

        return error.InvalidInput;
    }

    if (asymmetricElement(T, A)) |ij| {
        const fmt = "EIGENVALUE DECOMPOSITION REQUIRES A SYMMETRIC MATRIX BUT ELEMENT ({d}, {d}) DIFFERS FROM ELEMENT ({d}, {d})";

        std.log.err(fmt, .{ ij[0], ij[1], ij[1], ij[0] });

        return error.InvalidInput;
    }

    try sw.end();

    var W = try Vector(T).init(A.nrow(), gpa);
    errdefer W.deinit(gpa);

    var U = try Matrix(T).init(A.nrow(), A.ncol(), gpa);
    errdefer U.deinit(gpa);

    try sw.begin("\nCOMPUTE EIG: ");

    try syevd(T, &W, &U, A);

    try sw.end();

    if (opt.write.eigenvalues != null or opt.write.eigenvectors != null) {
        try sw.begin("\nWRITE MATRIX: ");

        if (opt.write.eigenvalues) |path| try writeMatrix(T, io, path, W.asMatrix());
        if (opt.write.eigenvectors) |path| try writeMatrix(T, io, path, U);

        try sw.end();
    }

    try logMatrix(T, io, opt.log.eigenvalues, "\nEIGENVALUES:\n", W.asMatrix());

    try logMatrix(T, io, opt.log.eigenvectors, "\nEIGENVECTORS:\n", U);

    return try wrapResult(T, &.{ W.asMatrix(), U }, gpa);
}

/// Formats an input tensor from a file to standardized representation and saves it.
pub fn runFormat(comptime T: type, io: std.Io, opt: FormatOptions, log: bool, gpa: Allocator) !Result(T) {
    switch (try readTensorRank(io, opt.matrix)) {
        inline 1...5 => |N| {
            if (opt.complex) return try runFormatRank(T, std.math.Complex(T), N, io, opt, log, gpa);

            return try runFormatRank(T, T, N, io, opt, log, gpa);
        },
        else => |rank| {
            std.log.err("TENSOR OF RANK {d} IS NOT SUPPORTED, THE RANK MUST BE BETWEEN 1 AND 5", .{rank});

            return error.UnsupportedRank;
        },
    }
}

/// Executes matrix-matrix multiplication on input files using BLAS GEMM and exports the product.
pub fn runMatmul(comptime T: type, io: std.Io, opt: MatmulOptions, log: bool, gpa: Allocator) !Result(T) {
    try checkInvalidInput(opt);

    setBlasThreads(resolveThreads(opt.nthreads));

    var sw = Stopwatch.init(io, log);

    try sw.begin("\nINITIALIZE MATRICES: ");

    var A = try initMatrix(T, io, opt.a, gpa);
    defer A.deinit(gpa);

    var B = try initMatrix(T, io, opt.b, gpa);
    defer B.deinit(gpa);

    try sw.end();

    const k_a, const k_b = .{ if (opt.trans_a) A.nrow() else A.ncol(), if (opt.trans_b) B.ncol() else B.nrow() };

    if (k_a != k_b) {
        std.log.err("INNER MATRIX DIMENSIONS {d} AND {d} DO NOT MATCH FOR MULTIPLICATION", .{ k_a, k_b });

        return error.InvalidInput;
    }

    var C = try Matrix(T).initZero(if (opt.trans_a) A.ncol() else A.nrow(), if (opt.trans_b) B.nrow() else B.ncol(), gpa);
    errdefer C.deinit(gpa);

    try sw.begin("\nCOMPUTE MATMUL: ");

    gemm(T, &C, A, B, @floatCast(opt.alpha), 0, opt.trans_a, opt.trans_b);

    try sw.end();

    if (opt.write.product) |path| {
        try sw.begin("\nWRITE PRODUCT: ");

        try writeMatrix(T, io, path, C);

        try sw.end();
    }

    try logMatrix(T, io, opt.log.product, "\nPRODUCT:\n", C);

    return try wrapResult(T, &.{C}, gpa);
}

/// Generates a random matrix with specified dimensions and probability distribution.
pub fn runRandom(comptime T: type, io: std.Io, opt: RandomOptions, log: bool, gpa: Allocator) !Result(T) {
    if (opt.symmetric and opt.shape[0] != opt.shape[1]) {
        std.log.err("SYMMETRIC MATRIX GENERATION REQUIRES A SQUARE MATRIX", .{});

        return error.InvalidInput;
    }

    var A = try Matrix(T).init(opt.shape[0], opt.shape[1], gpa);
    errdefer A.deinit(gpa);

    var sw = Stopwatch.init(io, log);

    try sw.begin("\nINITIALIZE RANDOM MATRIX: ");

    var rng = seededPrng(resolveSeed(io, opt.seed));

    fillDistribution(T, rng.random(), opt.distribution, A.data);

    try sw.end();

    if (opt.symmetric) {
        try sw.begin("\nSYMMETRIZE RANDOM MATRIX: ");

        A.symmetrize();

        try sw.end();
    }

    if (opt.write.matrix) |path| {
        try sw.begin("\nWRITE MATRIX: ");

        try writeMatrix(T, io, path, A);

        try sw.end();
    }

    try logMatrix(T, io, opt.log.matrix, "\nMATRIX:\n", A);

    return try wrapResult(T, &.{A}, gpa);
}

/// Returns the row and column of the first element of a square matrix, both counted from one, that differs from its opposite one.
fn asymmetricElement(comptime T: type, A: Matrix(T)) ?[2]usize {
    const limit = SYMMETRY_TOLERANCE * A.maxAbs();

    for (0..A.nrow()) |i| for (i + 1..A.ncol()) |j| {
        if (!(@abs(A.at(i, j) - A.at(j, i)) <= limit)) return .{ i + 1, j + 1 };
    };

    return null;
}

/// Loads a matrix operator from a storage file or generates it using random distributions.
fn initMatrix(comptime T: type, io: std.Io, source: MatrixSource, gpa: Allocator) !Matrix(T) {
    switch (source) {
        .file => |path| return try readMatrix(T, io, path, gpa),
        .random => |rand_opt| {
            const res = try runRandom(T, io, rand_opt, false, gpa);
            defer gpa.free(res.tensors);

            return res.tensors[0];
        },
    }
}

/// Prints a labelled matrix to standard output when the corresponding log flag is enabled.
fn logMatrix(comptime T: type, io: std.Io, enabled: bool, comptime label: []const u8, A: Matrix(T)) !void {
    if (!enabled) return;

    try printf(io, label, .{});

    try printMatrix(T, io, A);
}

/// Reads an N-dimensional real or complex tensor, rewrites it in standardized format, and optionally prints it.
fn runFormatRank(comptime T: type, comptime E: type, comptime N: usize, io: std.Io, opt: FormatOptions, log: bool, gpa: Allocator) !Result(T) {
    var sw = Stopwatch.init(io, log);

    try sw.begin("\nREAD TENSOR: ");

    var A = try readTensor(E, N, io, opt.matrix, gpa);
    errdefer A.deinit(gpa);

    try sw.end();

    if (opt.write.matrix) |path| {
        try sw.begin("\nSAVE TENSOR: ");

        try writeTensor(E, N, io, path, A);

        try sw.end();
    }

    if (opt.log.matrix) {
        try printf(io, "\nTENSOR:\n", .{});

        try printTensor(E, N, io, A);
    }

    if (E != T) return .{ .tensors = &.{}, .complex = A.asMatrix() };

    return try wrapResult(T, &.{A.asMatrix()}, gpa);
}

/// Computes the number of elements of a tensor with the given shape.
fn shapeSize(comptime N: usize, shape: [N]usize) usize {
    var size: usize = 1;

    inline for (0..N) |i| size *= shape[i];

    return size;
}

/// Moves owned matrices into a newly allocated result container.
fn wrapResult(comptime T: type, mats: []const Matrix(T), gpa: Allocator) !Result(T) {
    return .{ .tensors = try gpa.dupe(Matrix(T), mats) };
}
