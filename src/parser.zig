//! Parses command-line arguments into JSON input runs or direct subcommands and dispatches them.

const std = @import("std");

const Allocator = std.mem.Allocator;
const ArrayList = std.ArrayList;
const StringHashMap = std.StringHashMap;

const electronic_structure = @import("electronic_structure.zig");
const fourier_transform = @import("fourier_transform.zig");
const hartree_fock = @import("hartree_fock.zig");
const line_plot = @import("line_plot.zig");
const main = @import("main.zig");
const molecular_integrals = @import("molecular_integrals.zig");
const moller_plesset = @import("moller_plesset.zig");
const prime_numbers = @import("prime_numbers.zig");
const tensor = @import("tensor.zig");
const threading = @import("threading.zig");
const viewer = @import("viewer.zig");

const Precision = @import("value.zig").Precision;
const System = @import("molecular_system.zig").System;

const printf = @import("read_write.zig").printf;

/// Maps input configuration paths and execution flags to the Hamiltonian state space.
pub const Parser = struct {
    action: Action,

    /// Help message for the main parser, detailing usage, options, and subcommands.
    pub const help_main =
        \\
        \\USAGE: zinq [INPUTS/SUBCOMMANDS] [OPTIONS]
        \\
        \\INPUTS:
        \\  file          JSON INPUT FILE DESCRIBING SIMULATION PARAMETERS (DEFAULT: input.json)
        \\
        \\OPTIONS:
        \\  -h, --help    PRINT THIS HELP MESSAGE AND EXIT
        \\
        \\SUBCOMMANDS:
        \\  eig           CALCULATE EIGENVALUES AND EIGENVECTORS OF SYMMETRIC MATRIX
        \\  factor        FACTORIZE INTEGER INTO PRIME FACTORS
        \\  fft           PERFORM FAST FOURIER TRANSFORM ON TENSOR DATA
        \\  hf            RUN HARTREE-FOCK METHOD DIRECTLY ON MOLECULAR COORDINATES
        \\  isprime       TEST PRIMALITY OF INTEGER OR MERSENNE NUMBER
        \\  mform         FORMAT INPUT MATRIX OR TENSOR FILE TO STANDARDIZED ZINQ NOTATION
        \\  mm            PERFORM MATRIX MULTIPLICATION ON INPUT MATRIX FILES
        \\  molint        CALCULATE MOLECULAR INTEGRALS DIRECTLY ON MOLECULAR COORDINATES
        \\  mp            RUN MOLLER-PLESSET PERTURBATION THEORY ON MOLECULAR COORDINATES
        \\  plot          PLOT COLUMNS OF MATRIX FILES AS LINES IN A WINDOW
        \\  primes        GENERATE CONSECUTIVE PRIME NUMBERS OR MERSENNE EXPONENTS
        \\  randn         GENERATE PSEUDORANDOM GAUSSIAN MATRICES
        \\  view          OPEN GRAPHICAL MOLECULAR AND TENSOR VIEWER
        \\
    ;

    /// Help message for the symmetric matrix eigendecomposition subcommand, detailing usage and options.
    pub const help_eig =
        \\
        \\USAGE: zinq eig [ARGUMENTS] [OPTIONS]
        \\
        \\OPTIONS:
        \\  -e, --eigenvalues     OUTPUT FILE PATH TO SAVE EIGENVALUES
        \\  -v, --eigenvectors    OUTPUT FILE PATH TO SAVE EIGENVECTORS
        \\  -n, --nthreads        NUMBER OF THREADS (DEFAULT: 'OMP_NUM_THREADS' OR 1)
        \\  -p, --precision       FLOATING-POINT PRECISION 'f32' OR 'f64' (DEFAULT: f64)
        \\  --random              GENERATE RANDOM SYMMETRIC MATRIX OF GIVEN SIZE
        \\  --print               PRINT EIGENVALUES AND EIGENVECTORS TO TERMINAL
        \\  -h, --help            PRINT THIS HELP MESSAGE AND EXIT
        \\
        \\ARGUMENTS:
        \\  file / dim            INPUT SYMMETRIC MATRIX FILE OR RANDOM MATRIX DIMENSION
        \\
    ;

    /// Help message for the prime factorization subcommand, detailing usage, options, and arguments.
    pub const help_factor =
        \\
        \\USAGE: zinq factor [ARGUMENTS] [OPTIONS]
        \\
        \\OPTIONS:
        \\  -a, --algorithm       FACTORIZATION ALGORITHM 'trial-division' (DEFAULT: trial-division)
        \\  -o, --output          OUTPUT FILE PATH TO SAVE PRIME FACTORS AND MULTIPLICITIES
        \\  --mersenne            FACTORIZE THE MERSENNE NUMBER 2^p-1 OF GIVEN EXPONENT p
        \\  -h, --help            PRINT THIS HELP MESSAGE AND EXIT
        \\
        \\ARGUMENTS:
        \\  number                NON-NEGATIVE INTEGER OR MERSENNE EXPONENT
        \\
    ;

    /// Help message for the discrete Fourier transform subcommand, detailing usage, options, and arguments.
    pub const help_fft =
        \\
        \\USAGE: zinq fft [ARGUMENTS] [OPTIONS]
        \\
        \\OPTIONS:
        \\  -o, --output          OUTPUT FILE PATH TO SAVE RESULT TENSOR
        \\  -p, --precision       FLOATING-POINT PRECISION 'f32' OR 'f64' (DEFAULT: f64)
        \\  -s, --seed            SPECIFY PSEUDORANDOM SEED (DEFAULT: 0)
        \\  --complex             TREAT INPUT OR GENERATED TENSOR AS COMPLEX
        \\  --inverse             PERFORM INVERSE FOURIER TRANSFORM
        \\  --random              GENERATE RANDOM TENSOR OF GIVEN SHAPE
        \\  --print               PRINT RESULT TENSOR TO TERMINAL
        \\  -h, --help            PRINT THIS HELP MESSAGE AND EXIT
        \\
        \\ARGUMENTS:
        \\  file / shape...       INPUT TENSOR FILE OR RANDOM TENSOR SHAPE DIMENSIONS
        \\
    ;

    /// Help message for the Hartree-Fock subcommand, detailing usage, options, and arguments.
    pub const help_hf =
        \\
        \\USAGE: zinq hf [ARGUMENTS] [OPTIONS]
        \\
        \\OPTIONS:
        \\  -a, --aux-basis       SPECIFY AUXILIARY BASIS SET FOR DENSITY FITTING
        \\  -b, --basis           SPECIFY BASIS SET (DEFAULT: STO-3G)
        \\  -s, --multiplicity    SPECIFY MULTIPLICITY (DEFAULT: 1)
        \\  -c, --charge          SPECIFY CHARGE (DEFAULT: 0)
        \\  --direct              ENABLE INTEGRAL DIRECT HARTREE-FOCK
        \\  --generalized         ENABLE GENERALIZED HARTREE-FOCK
        \\  --optimize            OPTIMIZE MOLECULAR GEOMETRY USING BFGS
        \\  -h, --help            PRINT THIS HELP MESSAGE AND EXIT
        \\
        \\ARGUMENTS:
        \\  file                  XYZ FILE DESCRIBING MOLECULE
        \\
    ;

    /// Help message for the primality test subcommand, detailing usage, options, and arguments.
    pub const help_isprime =
        \\
        \\USAGE: zinq isprime [ARGUMENTS] [OPTIONS]
        \\
        \\OPTIONS:
        \\  -a, --algorithm       'miller-rabin', 'trial-division', OR 'lucas-lehmer' (DEFAULT: miller-rabin, lucas-lehmer WITH --mersenne)
        \\  --mersenne            TEST THE MERSENNE NUMBER 2^p-1 OF GIVEN EXPONENT p
        \\  -h, --help            PRINT THIS HELP MESSAGE AND EXIT
        \\
        \\ARGUMENTS:
        \\  number                NON-NEGATIVE INTEGER OR MERSENNE EXPONENT
        \\
    ;

    /// Help message for the matrix and tensor formatting subcommand, detailing usage, options, and arguments.
    pub const help_mform =
        \\
        \\USAGE: zinq mform [ARGUMENTS] [OPTIONS]
        \\
        \\OPTIONS:
        \\  -o, --output          OUTPUT FILE PATH TO SAVE FORMATTED TENSOR
        \\  -p, --precision       FLOATING-POINT PRECISION 'f32' OR 'f64' (DEFAULT: f64)
        \\  --complex             TREAT TENSOR DATA AS COMPLEX NUMBERS
        \\  --print               PRINT FORMATTED TENSOR TO TERMINAL
        \\  -h, --help            PRINT THIS HELP MESSAGE AND EXIT
        \\
        \\ARGUMENTS:
        \\  file                  INPUT MATRIX OR TENSOR FILE
        \\
    ;

    /// Help message for the matrix multiplication subcommand, detailing usage, options, and arguments.
    pub const help_mm =
        \\
        \\USAGE: zinq mm [ARGUMENTS] [OPTIONS]
        \\
        \\OPTIONS:
        \\  -o, --output          OUTPUT FILE PATH TO SAVE RESULT MATRIX
        \\  -a, --alpha           SCALAR MULTIPLIER ALPHA (DEFAULT: 1)
        \\  -n, --nthreads        NUMBER OF THREADS (DEFAULT: 'OMP_NUM_THREADS' OR 1)
        \\  -p, --precision       FLOATING-POINT PRECISION 'f32' OR 'f64' (DEFAULT: f64)
        \\  --random              GENERATE RANDOM MATRICES OF GIVEN SHAPE
        \\  --trans-a             TRANSPOSE FIRST MATRIX A
        \\  --trans-b             TRANSPOSE SECOND MATRIX B
        \\  --print               PRINT RESULT MATRIX TO TERMINAL
        \\  -h, --help            PRINT THIS HELP MESSAGE AND EXIT
        \\
        \\ARGUMENTS:
        \\  file_a / shape        FIRST INPUT MATRIX FILE OR RANDOM MATRIX SHAPE
        \\  file_b / shape        SECOND INPUT MATRIX FILE OR RANDOM MATRIX SHAPE
        \\
    ;

    /// Help message for the molecular integrals subcommand, detailing usage, options, and arguments.
    pub const help_molint =
        \\
        \\USAGE: zinq molint [ARGUMENTS] [OPTIONS]
        \\
        \\OPTIONS:
        \\  -a, --aux-basis       SPECIFY AUXILIARY BASIS SET FOR DENSITY FITTING
        \\  -b, --basis           SPECIFY BASIS SET (DEFAULT: STO-3G)
        \\  -c, --charge          SPECIFY CHARGE (DEFAULT: 0)
        \\  -n, --nthreads        NUMBER OF THREADS (DEFAULT: 'OMP_NUM_THREADS' OR 1)
        \\  -s, --multiplicity    SPECIFY MULTIPLICITY (DEFAULT: 1)
        \\  --coulomb             CALCULATE COULOMB REPULSION INTEGRALS
        \\  --coulomb-2c          CALCULATE 2-CENTER COULOMB METRIC INTEGRALS
        \\  --coulomb-2c-d1       CALCULATE 2-CENTER COULOMB METRIC DERIVATIVES
        \\  --coulomb-3c          CALCULATE 3-CENTER COULOMB REPULSION INTEGRALS
        \\  --coulomb-3c-d1       CALCULATE 3-CENTER COULOMB DERIVATIVES
        \\  --coulomb-d1          CALCULATE COULOMB REPULSION DERIVATIVES
        \\  --coulomb-ri          CALCULATE RESOLUTION-OF-IDENTITY FITTING TENSOR
        \\  --coulomb-ri-d1       CALCULATE RESOLUTION-OF-IDENTITY FITTING TENSOR DERIVATIVES
        \\  --generalized         ENABLE SPIN-ORBITAL BASIS CALCULATION
        \\  --hamiltonian         CALCULATE CORE HAMILTONIAN INTEGRALS
        \\  --hamiltonian-d1      CALCULATE CORE HAMILTONIAN DERIVATIVES
        \\  --kinetic             CALCULATE KINETIC ENERGY INTEGRALS
        \\  --kinetic-d1          CALCULATE KINETIC ENERGY DERIVATIVES
        \\  --nuclear             CALCULATE NUCLEAR ATTRACTION INTEGRALS
        \\  --nuclear-d1          CALCULATE NUCLEAR ATTRACTION DERIVATIVES
        \\  --output              WRITE CALCULATED INTEGRALS TO FILES
        \\  --overlap             CALCULATE OVERLAP INTEGRALS
        \\  --overlap-d1          CALCULATE OVERLAP DERIVATIVES
        \\  --print               PRINT CALCULATED INTEGRALS TO TERMINAL
        \\  -h, --help            PRINT THIS HELP MESSAGE AND EXIT
        \\
        \\ARGUMENTS:
        \\  file                  XYZ FILE DESCRIBING MOLECULE
        \\
    ;

    /// Help message for the Moller-Plesset subcommand, detailing usage, options, and arguments.
    pub const help_mp =
        \\
        \\USAGE: zinq mp [ARGUMENTS] [OPTIONS]
        \\
        \\OPTIONS:
        \\  -a, --aux-basis       SPECIFY AUXILIARY BASIS SET FOR DENSITY FITTING
        \\  -b, --basis           SPECIFY BASIS SET (DEFAULT: STO-3G)
        \\  -o, --order           SPECIFY PERTURBATION ORDER (DEFAULT: 2)
        \\  -s, --multiplicity    SPECIFY MULTIPLICITY (DEFAULT: 1)
        \\  -c, --charge          SPECIFY CHARGE (DEFAULT: 0)
        \\  --direct              ENABLE INTEGRAL DIRECT HARTREE-FOCK
        \\  --generalized         ENABLE GENERALIZED PERTURBATION THEORY
        \\  --optimize            OPTIMIZE MOLECULAR GEOMETRY USING BFGS
        \\  -h, --help            PRINT THIS HELP MESSAGE AND EXIT
        \\
        \\ARGUMENTS:
        \\  file                  XYZ FILE DESCRIBING MOLECULE
        \\
    ;

    /// Help message for the line plot subcommand, detailing usage, options, and arguments.
    pub const help_plot =
        \\
        \\USAGE: zinq plot [ARGUMENTS] [OPTIONS] [+ [ARGUMENTS] [OPTIONS]]...
        \\
        \\OPTIONS:
        \\  -a, --animate         COLUMNS PER FRAME OF EVERY FILE (DEFAULT: 0 FOR STILL LINES)
        \\  -l, --legends         COMMA-SEPARATED LINE LABELS, EMPTY ONES KEEP DEFAULT (DEFAULT: FILE NAMES AND COLUMNS)
        \\  -o, --output          SAVE PLOT TO '.png' FILE INSTEAD OF SHOWING WINDOW
        \\  -t, --title           PLOT TITLE
        \\  --alphas              OPACITIES OF LINES BETWEEN 0 AND 1 (DEFAULT: 1)
        \\  --colors              COLORS OF LINES AS NAMES OR HEXADECIMAL DIGITS 'RRGGBB' (DEFAULT: 8 COLORS IN TURN)
        \\  --dpi                 RESOLUTION OF SAVED PLOT IN DOTS PER INCH (DEFAULT: 600)
        \\  --fps                 FRAMES PER SECOND OF ANIMATION (DEFAULT: 60)
        \\  --layout              NUMBERS OF ROWS AND COLUMNS OF PLOTS 'ROWS,COLUMNS' (DEFAULT: ONE ROW)
        \\  --markers             MARKERS OF POINTS AS 'circle', 'square', 'diamond', 'up', 'down', 'left', 'right', 'cross',
        \\                        'plus', 'asterisk', OR 'none' (DEFAULT: none)
        \\  --offsets             NUMBERS ADDED TO LINES AFTER SCALING (DEFAULT: 0)
        \\  --scales              FACTORS MULTIPLYING LINES (DEFAULT: 1)
        \\  --size                SIZE OF SAVED IMAGE IN CENTIMETERS 'WIDTH,HEIGHT' (DEFAULT: 8.5,6.4 PER PLOT)
        \\  --styles              STYLES OF LINES AS 'solid', 'dashed', 'dotted', OR 'dashdot' (DEFAULT: solid)
        \\  --theme               BACKGROUND OF SAVED PLOT, 'light' OR 'dark' (DEFAULT: light)
        \\  --widths              WIDTHS OF LINES IN PIXELS (DEFAULT: 2)
        \\  --xlabel              X AXIS LABEL
        \\  --ylabel              Y AXIS LABEL
        \\  --xlim                X AXIS LIMITS 'MIN,MAX' (DEFAULT: FITTED TO DATA)
        \\  --ylim                Y AXIS LIMITS 'MIN,MAX' (DEFAULT: FITTED TO DATA)
        \\  --xlog                USE LOGARITHMIC X AXIS
        \\  --ylog                USE LOGARITHMIC Y AXIS
        \\  -h, --help            PRINT THIS HELP MESSAGE AND EXIT
        \\
        \\ARGUMENTS:
        \\  file[:columns]...     MATRIX FILES WITH X IN FIRST COLUMN AND LIST OF OTHER COLUMNS COUNTED FROM 0 (DEFAULT: ALL)
        \\  +                     START NEXT PLOT WITH ITS OWN FILES AND OPTIONS
        \\
        \\ELEMENTS OF LISTS EXCEPT LEGENDS ARE SEPARATED BY COMMAS OR SPACES
        \\OPTIONS --dpi, --fps, --layout, --output, --size, AND --theme HOLD FOR ALL PLOTS AND ARE GIVEN ONLY ONCE
        \\
    ;

    /// Help message for the prime number generation subcommand, detailing usage, options, and arguments.
    pub const help_primes =
        \\
        \\USAGE: zinq primes [ARGUMENTS] [OPTIONS]
        \\
        \\OPTIONS:
        \\  -a, --algorithm       'miller-rabin', 'trial-division', OR 'lucas-lehmer' (DEFAULT: miller-rabin, lucas-lehmer WITH --mersenne)
        \\  -g, --gap             EVEN GAP g SELECTING ONLY PRIMES p FOR WHICH p+g IS ALSO PRIME (DEFAULT: ALL PRIMES)
        \\  -i, --interval        NUMBER OF PRIMES PER OUTPUT FILE (DEFAULT: SINGLE FILE)
        \\  -l, --log-interval    NUMBER OF PRIMES BETWEEN PRINTED LINES (DEFAULT: 1)
        \\  -o, --output          OUTPUT FILE PATH TO SAVE PRIMES OR MERSENNE EXPONENTS
        \\  -s, --start           SMALLEST INTEGER OR MERSENNE EXPONENT TO CONSIDER (DEFAULT: 2)
        \\  --mersenne            GENERATE EXPONENTS OF MERSENNE PRIMES
        \\  --sophie              GENERATE SOPHIE GERMAIN PRIMES p FOR WHICH 2p+1 IS ALSO PRIME
        \\  -h, --help            PRINT THIS HELP MESSAGE AND EXIT
        \\
        \\ARGUMENTS:
        \\  count                 NUMBER OF PRIMES TO GENERATE
        \\
    ;

    /// Help message for standard normal random matrix generator subcommand, detailing options and arguments.
    pub const help_randn =
        \\
        \\USAGE: zinq randn [ARGUMENTS] [OPTIONS]
        \\
        \\OPTIONS:
        \\  -o, --output          OUTPUT FILE PATH TO SAVE GENERATED MATRIX
        \\  -p, --precision       FLOATING-POINT PRECISION 'f32' OR 'f64' (DEFAULT: f64)
        \\  -s, --seed            SPECIFY PSEUDORANDOM SEED (DEFAULT: 0)
        \\  --symmetric           SYMMETRIZE GENERATED MATRIX
        \\  --print               PRINT GENERATED MATRIX TO TERMINAL
        \\  -h, --help            PRINT THIS HELP MESSAGE AND EXIT
        \\
        \\ARGUMENTS:
        \\  rows                  NUMBER OF MATRIX ROWS
        \\  cols                  NUMBER OF MATRIX COLUMNS
        \\
    ;

    /// Help message for the interactive graphical viewer subcommand, detailing usage and options.
    pub const help_view =
        \\
        \\USAGE: zinq view [ARGUMENTS] [OPTIONS]
        \\
        \\OPTIONS:
        \\  -h, --help            PRINT THIS HELP MESSAGE AND EXIT
        \\
        \\ARGUMENTS:
        \\  file                  OPTIONAL INPUT MOLECULE OR TRAJECTORY IN XYZ OR CUBE FORMAT (.xyz, .cube)
        \\
    ;

    /// Initializes the parser by classifying the command line arguments into input files, help, or a subcommand.
    pub fn init(args: []const []const u8, allocator: Allocator) !@This() {
        const action = try parse(args, allocator);

        return .{ .action = action };
    }

    /// Runs the parsed action: the input files, the help message, or the selected subcommand.
    pub fn dispatch(self: *@This(), io: std.Io, gpa: Allocator, arena: Allocator) !void {
        switch (self.action) {
            .files => |files| try runFiles(io, gpa, arena, files),
            .help => try runHelp(io, help_main),
            .subcommand => |command| {
                for (command.args) |arg| if (std.mem.eql(u8, arg, "-h") or std.mem.eql(u8, arg, "--help")) {
                    self.action = .help;

                    break;
                };

                try runSubcommand(io, gpa, arena, command);
            },
            .unknown_option => |opt| {
                std.log.err("UNKNOWN '{s}' OPTION", .{opt});

                return error.UnknownOption;
            },
        }
    }

    /// Runs the eig subcommand, diagonalizing a symmetric matrix from a file and writing its eigenvalues and eigenvectors.
    pub fn runEig(io: std.Io, gpa: Allocator, arena: Allocator, sub: SubcommandAction) !void {
        const allowed_options = &.{
            "-e",
            "--eigenvalues",
            "-n",
            "--nthreads",
            "-p",
            "--precision",
            "-v",
            "--eigenvectors",
        };

        const allowed_flags = &.{
            "--print",
            "--random",
        };

        const parsed = try parseArgs(sub.args, arena, allowed_options, allowed_flags);

        if (try runHelpIfRequested(io, parsed, help_eig)) return;

        const is_random = parsed.options.contains("--random");

        if (is_random) try requirePositional(parsed, 1, "DIMENSIONS", "eig");

        if (!is_random) try requirePositional(parsed, 1, "MATRIX FILES", "eig");

        const eigenvalues_opt = try optionValue(parsed, Flag.eigenvalues);

        const eigenvectors_opt = try optionValue(parsed, Flag.eigenvectors);

        const nthreads = try optionInt(parsed, u32, Flag.nthreads, threading.default_count, 1);

        const matrix_source: tensor.MatrixSource = if (is_random) blk: {
            const dim = try positiveDimension(parsed.positional[0], "DIMENSION");

            break :blk .{ .random = .{ .shape = .{ dim, dim }, .symmetric = true } };
        } else .{ .file = parsed.positional[0] };

        const print = parsed.options.contains("--print");

        const opt = tensor.EigOptions{
            .matrix = matrix_source,
            .log = .{ .eigenvalues = print, .eigenvectors = print },
            .nthreads = nthreads,
            .write = .{ .eigenvalues = eigenvalues_opt, .eigenvectors = eigenvectors_opt },
        };

        try main.runPrecision(tensor.runEig, io, opt, try optionPrecision(parsed), gpa);
    }

    /// Runs the factor subcommand, splitting an integer or a Mersenne number into its prime factors.
    pub fn runFactor(io: std.Io, gpa: Allocator, arena: Allocator, sub: SubcommandAction) !void {
        const allowed_options = &.{
            "-a",
            "--algorithm",
            "-o",
            "--output",
        };

        const allowed_flags = &.{
            "--mersenne",
        };

        const parsed = try parseArgs(sub.args, arena, allowed_options, allowed_flags);

        if (try runHelpIfRequested(io, parsed, help_factor)) return;

        const algorithm = try optionAlgorithm(prime_numbers.FactorizationAlgorithm, parsed);

        const opt = prime_numbers.FactorizeOptions{
            .algorithm = algorithm orelse .{ .trial_division = .{} },
            .number = try parseNumber(parsed, "factor"),
            .write = .{ .factors = try optionValue(parsed, Flag.output) },
        };

        var result = try prime_numbers.run(io, .{ .operation = .{ .factorize = opt } }, true, gpa);
        defer result.deinit(gpa);
    }

    /// Executes discrete Fourier transform $\mathcal{F}[\mathbf{A}]$ on input or random tensors from parsed options.
    pub fn runFft(io: std.Io, gpa: Allocator, arena: Allocator, sub: SubcommandAction) !void {
        const allowed_options = &.{
            "-o",
            "--output",
            "-p",
            "--precision",
            "-s",
            "--seed",
        };

        const allowed_flags = &.{
            "--complex",
            "--inverse",
            "--print",
            "--random",
        };

        const parsed = try parseArgs(sub.args, arena, allowed_options, allowed_flags);

        if (try runHelpIfRequested(io, parsed, help_fft)) return;

        const is_random = parsed.options.contains("--random");

        if (!is_random) try requirePositional(parsed, 1, "TENSOR FILES", "fft");

        if (is_random) try requirePositional(parsed, 5, "SHAPE ARGUMENTS", "fft");

        const output_opt = try optionValue(parsed, Flag.output);

        const seed = try optionInt(parsed, u64, Flag.seed, 0, 0);

        var tensor_source: fourier_transform.TensorSource = undefined;

        if (is_random) {
            const shape = try arena.alloc(usize, parsed.positional.len);

            for (parsed.positional, 0..) |pos, i| {
                shape[i] = try positiveDimension(pos, "SHAPE");

                if (!std.math.isPowerOfTwo(shape[i])) {
                    std.log.err("SHAPE ARGUMENTS MUST BE POWERS OF TWO", .{});

                    return error.InvalidDimension;
                }
            }

            tensor_source = .{ .random = .{ .seed = seed, .shape = shape } };
        }

        if (!is_random) {
            tensor_source = .{ .file = parsed.positional[0] };
        }

        const opt = fourier_transform.Options{
            .complex = parsed.options.contains("--complex"),
            .direction = if (parsed.options.contains("--inverse")) .backward else .forward,
            .log = .{ .tensor = parsed.options.contains("--print") },
            .precision = try optionPrecision(parsed),
            .tensor = tensor_source,
            .write = .{ .tensor = output_opt },
        };

        try main.runPrecision(fourier_transform.run, io, opt, opt.precision, gpa);
    }

    /// Runs every existing JSON input file in the given order and fails afterwards if any file was missing.
    pub fn runFiles(io: std.Io, gpa: Allocator, arena: Allocator, files: []const []const u8) !void {
        var missing: ArrayList([]const u8) = .empty;

        for (files) |e| if (!try main.run(f64, io, e, gpa, arena)) try missing.append(arena, e);

        if (missing.items.len == 0) return;

        std.log.err("INPUT FILE '{s}' NOT FOUND", .{try std.mem.join(arena, "', '", missing.items)});

        return error.FileNotFound;
    }

    /// Reads tensor data from disk, standardizes formatting, and writes to target file.
    pub fn runFormat(io: std.Io, gpa: Allocator, arena: Allocator, sub: SubcommandAction) !void {
        const allowed_options = &.{
            "-o",
            "--output",
            "-p",
            "--precision",
        };

        const allowed_flags = &.{
            "--complex",
            "--print",
        };

        const parsed = try parseArgs(sub.args, arena, allowed_options, allowed_flags);

        if (try runHelpIfRequested(io, parsed, help_mform)) return;

        try requirePositional(parsed, 1, "TENSOR FILES", "mform");

        const output_opt = try optionValue(parsed, Flag.output);

        const opt = tensor.FormatOptions{
            .complex = parsed.options.contains("--complex"),
            .log = .{ .matrix = parsed.options.contains("--print") },
            .matrix = parsed.positional[0],
            .write = .{ .matrix = output_opt },
        };

        try main.runPrecision(tensor.runFormat, io, opt, try optionPrecision(parsed), gpa);
    }

    /// Runs the hf subcommand, performing a Hartree-Fock calculation configured from command line options.
    pub fn runHartreeFock(io: std.Io, gpa: Allocator, arena: Allocator, sub: SubcommandAction) !void {
        const allowed_options = &.{
            "-a",
            "--aux-basis",
            "-b",
            "--basis",
            "-c",
            "--charge",
            "-s",
            "--multiplicity",
        };

        const allowed_flags = &.{
            "--direct",
            "--generalized",
            "--optimize",
        };

        const parsed = try parseArgs(sub.args, arena, allowed_options, allowed_flags);

        if (try runHelpIfRequested(io, parsed, help_hf)) return;

        const sys = try parseSystemArgs(parsed, arena, "hf");

        const opt = hartree_fock.Options{
            .system = sys.system,
            .basis = sys.basis,
            .aux_basis = sys.aux_basis,
            .multiplicity = sys.multiplicity,
            .charge = sys.charge,
            .generalized = if (sys.generalized) .{} else null,
            .integral_direct = if (parsed.options.contains("--direct")) .{} else null,
            .optimize = if (sys.geometry != null) .{ .bfgs = .{} } else null,
            .write = .{ .geometry = sys.geometry },
        };

        var result = try electronic_structure.run(f64, io, opt, true, gpa);
        defer result.deinit(gpa);
    }

    /// Prints the given help message.
    pub fn runHelp(io: std.Io, message: []const u8) !void {
        try printf(io, "{s}", .{message});
    }

    /// Runs the isprime subcommand, testing the primality of an integer or a Mersenne number.
    pub fn runIsPrime(io: std.Io, gpa: Allocator, arena: Allocator, sub: SubcommandAction) !void {
        const allowed_options = &.{
            "-a",
            "--algorithm",
        };

        const allowed_flags = &.{
            "--mersenne",
        };

        const parsed = try parseArgs(sub.args, arena, allowed_options, allowed_flags);

        if (try runHelpIfRequested(io, parsed, help_isprime)) return;

        const opt = prime_numbers.CheckOptions{
            .algorithm = try optionAlgorithm(prime_numbers.PrimalityAlgorithm, parsed),
            .number = try parseNumber(parsed, "isprime"),
        };

        _ = try prime_numbers.runCheck(io, opt, true, gpa);
    }

    /// Executes matrix multiplication $\mathbf{C} = \alpha \mathbf{A} \mathbf{B}$ from parsed command line options.
    pub fn runMatmul(io: std.Io, gpa: Allocator, arena: Allocator, sub: SubcommandAction) !void {
        const allowed_options = &.{
            "-a",
            "--alpha",
            "-n",
            "--nthreads",
            "-o",
            "--output",
            "-p",
            "--precision",
        };

        const allowed_flags = &.{
            "--print",
            "--random",
            "--trans-a",
            "--trans-b",
        };

        const parsed = try parseArgs(sub.args, arena, allowed_options, allowed_flags);

        if (try runHelpIfRequested(io, parsed, help_mm)) return;

        const is_random = parsed.options.contains("--random");

        if (!is_random) {
            try limitPositional(parsed, 2, "MATRIX FILES", "mm");

            if (parsed.positional.len < 2) {
                std.log.err("TWO MATRIX FILES ARE REQUIRED FOR 'mm' SUBCOMMAND", .{});

                return error.MissingArgument;
            }
        }

        if (is_random) try requirePositional(parsed, 3, "SHAPE ARGUMENTS", "mm");

        const alpha_opt = try optionValue(parsed, Flag.alpha);

        const output_opt = try optionValue(parsed, Flag.output);

        const alpha = if (alpha_opt) |a| std.fmt.parseFloat(f64, a) catch |err| {
            std.log.err("INVALID VALUE FOR ALPHA OPTION", .{});

            return err;
        } else 1;

        const nthreads = try optionInt(parsed, u32, Flag.nthreads, threading.default_count, 1);

        const trans_a, const trans_b = .{ parsed.options.contains("--trans-a"), parsed.options.contains("--trans-b") };

        var source_a: tensor.MatrixSource = undefined;
        var source_b: tensor.MatrixSource = undefined;

        if (is_random) {
            const pos = parsed.positional;

            const m = try positiveDimension(pos[0], "M");

            const k = if (pos.len > 1) try positiveDimension(pos[1], "K") else m;
            const n = if (pos.len > 2) try positiveDimension(pos[2], "N") else m;

            source_a = .{ .random = .{ .shape = if (trans_a) .{ k, m } else .{ m, k } } };
            source_b = .{ .random = .{ .shape = if (trans_b) .{ n, k } else .{ k, n } } };
        }

        if (!is_random) {
            source_a = .{ .file = parsed.positional[0] };
            source_b = .{ .file = parsed.positional[1] };
        }

        const opt = tensor.MatmulOptions{
            .a = source_a,
            .b = source_b,
            .alpha = alpha,
            .log = .{ .product = parsed.options.contains("--print") },
            .nthreads = nthreads,
            .trans_a = trans_a,
            .trans_b = trans_b,
            .write = .{ .product = output_opt },
        };

        try main.runPrecision(tensor.runMatmul, io, opt, try optionPrecision(parsed), gpa);
    }

    /// Runs the molint subcommand, computing atomic orbital integrals and their nuclear derivatives from command line options.
    pub fn runMolint(io: std.Io, gpa: Allocator, arena: Allocator, sub: SubcommandAction) !void {
        const allowed_options = &.{
            "-a",
            "--aux-basis",
            "-b",
            "--basis",
            "-c",
            "--charge",
            "-n",
            "--nthreads",
            "-s",
            "--multiplicity",
        };

        const allowed_flags = comptime &(integralFlags() ++ [_][]const u8{ "--generalized", "--output", "--print" });

        const parsed = try parseArgs(sub.args, arena, allowed_options, allowed_flags);

        if (try runHelpIfRequested(io, parsed, help_molint)) return;

        const sys = try parseSystemArgs(parsed, arena, "molint");

        const nthreads = try optionInt(parsed, u32, Flag.nthreads, threading.default_count, 1);

        var calc: molecular_integrals.Calculate = .{};

        var write: molecular_integrals.Write = .{};

        var log: molecular_integrals.Log = .{};

        const output, const print = .{ parsed.options.contains("--output"), parsed.options.contains("--print") };

        inline for (molecular_integrals.integral_table) |entry| {
            const on = parsed.options.contains("--" ++ comptime kebabCase(entry.name));

            @field(calc, entry.name) = on;

            @field(write, entry.name) = if (output and on) entry.file else null;

            @field(log, entry.name) = print and on;
        }

        const opt = molecular_integrals.Options{
            .aux_basis = sys.aux_basis,
            .basis = sys.basis,
            .calculate = calc,
            .charge = sys.charge,
            .generalized = sys.generalized,
            .log = log,
            .multiplicity = sys.multiplicity,
            .nthreads = nthreads,
            .system = sys.system,
            .write = write,
        };

        var result = try molecular_integrals.run(f64, io, opt, true, gpa);
        defer result.deinit(gpa);
    }

    /// Runs the mp subcommand, performing a Møller-Plesset calculation on a Hartree-Fock reference from command line options.
    pub fn runMollerPlesset(io: std.Io, gpa: Allocator, arena: Allocator, sub: SubcommandAction) !void {
        const allowed_options = &.{
            "-a",
            "--aux-basis",
            "-b",
            "--basis",
            "-c",
            "--charge",
            "-o",
            "--order",
            "-s",
            "--multiplicity",
        };

        const allowed_flags = &.{
            "--direct",
            "--generalized",
            "--optimize",
        };

        const parsed = try parseArgs(sub.args, arena, allowed_options, allowed_flags);

        if (try runHelpIfRequested(io, parsed, help_mp)) return;

        const sys = try parseSystemArgs(parsed, arena, "mp");

        const order = try optionInt(parsed, u32, Flag.order, 2, 0);

        const opt = moller_plesset.Options{
            .aux_basis = sys.aux_basis,
            .hartree_fock = .{
                .system = sys.system,
                .basis = sys.basis,
                .aux_basis = sys.aux_basis,
                .multiplicity = sys.multiplicity,
                .charge = sys.charge,
                .generalized = if (sys.generalized) .{} else null,
                .integral_direct = if (parsed.options.contains("--direct")) .{} else null,
            },
            .order = order,
            .optimize = if (sys.geometry != null) .{ .bfgs = .{} } else null,
            .write = .{ .geometry = sys.geometry },
        };

        var result = try electronic_structure.run(f64, io, opt, true, gpa);
        defer result.deinit(gpa);
    }

    /// Runs the plot subcommand, showing selected columns of matrix files as lines in one or more plots of a window.
    pub fn runPlot(io: std.Io, gpa: Allocator, arena: Allocator, sub: SubcommandAction) !void {
        const allowed_options = &.{
            "-a",
            "--alphas",
            "--animate",
            "--colors",
            "--dpi",
            "--fps",
            "-l",
            "--layout",
            "--legends",
            "--markers",
            "-o",
            "--output",
            "--offsets",
            "--scales",
            "--size",
            "--styles",
            "-t",
            "--theme",
            "--title",
            "--widths",
            "--xlabel",
            "--xlim",
            "--ylabel",
            "--ylim",
        };

        const allowed_flags = &.{
            "--xlog",
            "--ylog",
        };

        var common: ParsedArgs = .{ .positional = &.{}, .options = .init(arena) };

        var plots: ArrayList(line_plot.PlotOptions) = .empty;

        for (try splitPlots(sub.args, arena)) |args| {
            const parsed = try parseArgs(try joinLists(args, arena), arena, allowed_options, allowed_flags);

            if (try runHelpIfRequested(io, parsed, help_plot)) return;

            try copyCommonOptions(&common, parsed);

            try plots.append(arena, try parsePlot(parsed, arena));
        }

        const is_animated = for (plots.items) |plot| {
            if (plot.animate.len > 0) break true;
        } else false;

        if (!is_animated and common.options.contains(Flag.fps.long)) {
            std.log.err("FPS OPTION REQUIRES THE ANIMATE OPTION", .{});

            return error.InvalidOptionValue;
        }

        const defaults: line_plot.Options = .{ .plots = plots.items };

        const opt = line_plot.Options{
            .plots = plots.items,
            .layout = try optionPair(common, usize, Flag.layout, "ROWS,COLUMNS", arena),
            .fps = try optionInt(common, u32, Flag.fps, defaults.fps, 1),
            .write = .{
                .image = try optionValue(common, Flag.output),
                .size = try optionPair(common, f64, Flag.size, "WIDTH,HEIGHT", arena),
                .dpi = @floatFromInt(try optionInt(common, u32, Flag.dpi, @trunc(defaults.write.dpi), 1)),
                .theme = try optionTheme(common, defaults.write.theme),
            },
        };

        try line_plot.run(io, opt, gpa);
    }

    /// Runs the primes subcommand, generating consecutive primes, optionally only those of a special kind.
    pub fn runPrimes(io: std.Io, gpa: Allocator, arena: Allocator, sub: SubcommandAction) !void {
        const allowed_options = &.{
            "-a",
            "--algorithm",
            "-g",
            "--gap",
            "-i",
            "--interval",
            "-l",
            "--log-interval",
            "-o",
            "--output",
            "-s",
            "--start",
        };

        const allowed_flags = &.{
            "--mersenne",
            "--sophie",
        };

        const parsed = try parseArgs(sub.args, arena, allowed_options, allowed_flags);

        if (try runHelpIfRequested(io, parsed, help_primes)) return;

        try requirePositional(parsed, 1, "PRIME COUNTS", "primes");

        const count = std.math.cast(u32, try positiveDimension(parsed.positional[0], "COUNT")) orelse {
            std.log.err("VALUE OF 'COUNT' ARGUMENT EXCEEDS THE 32-BIT LIMIT", .{});

            return error.InvalidDimension;
        };

        const has_interval = try optionValue(parsed, Flag.interval) != null;

        const has_gap = try optionValue(parsed, Flag.gap) != null;

        const is_mersenne, const is_sophie = .{ parsed.options.contains("--mersenne"), parsed.options.contains("--sophie") };

        if ((has_gap and is_sophie) or (is_mersenne and (has_gap or is_sophie))) {
            std.log.err("OPTIONS '--gap', '--mersenne', AND '--sophie' CANNOT BE COMBINED", .{});

            return error.InvalidOptionValue;
        }

        const filter: ?prime_numbers.Filter = if (has_gap)
            .{ .gap = try optionInt(parsed, u32, Flag.gap, 2, 1) }
        else if (is_sophie) .sophie else null;

        const sequence: prime_numbers.Sequence = if (is_mersenne)
            .{ .mersenne = .{ .start = try optionInt(parsed, u32, Flag.start, 2, 0) } }
        else
            .{ .all = .{ .filter = filter, .start = try optionValue(parsed, Flag.start) orelse "2" } };

        const opt = prime_numbers.GenerateOptions{
            .algorithm = try optionAlgorithm(prime_numbers.PrimalityAlgorithm, parsed),
            .count = count,
            .log_interval = try optionInt(parsed, u32, Flag.log_interval, 1, 1),
            .sequence = sequence,
            .write = .{
                .interval = if (has_interval) try optionInt(parsed, u32, Flag.interval, 1, 1) else null,
                .primes = try optionValue(parsed, Flag.output),
            },
        };

        var result = try prime_numbers.run(io, .{ .operation = .{ .generate = opt } }, true, gpa);
        defer result.deinit(gpa);
    }

    /// Generates pseudorandom tensor elements sampled from normal distribution $\mathcal{N}(0, 1)$.
    pub fn runRandn(io: std.Io, gpa: Allocator, arena: Allocator, sub: SubcommandAction) !void {
        const allowed_options = &.{
            "-o",
            "--output",
            "-p",
            "--precision",
            "-s",
            "--seed",
        };

        const allowed_flags = &.{
            "--print",
            "--symmetric",
        };

        const parsed = try parseArgs(sub.args, arena, allowed_options, allowed_flags);

        if (try runHelpIfRequested(io, parsed, help_randn)) return;

        try limitPositional(parsed, 2, "ARGUMENTS", "randn");

        if (parsed.positional.len < 2) {
            std.log.err("SHAPE (ROWS AND COLS) IS REQUIRED FOR 'randn' SUBCOMMAND", .{});

            return error.MissingShapeArgument;
        }

        const output_opt = try optionValue(parsed, Flag.output);

        const rows = try positiveDimension(parsed.positional[0], "ROWS");

        const cols = try positiveDimension(parsed.positional[1], "COLS");

        const seed = try optionInt(parsed, u64, Flag.seed, 0, 0);

        const opt = tensor.RandomOptions{
            .distribution = .{ .normal = .{} },
            .log = .{ .matrix = parsed.options.contains("--print") },
            .seed = seed,
            .shape = .{ rows, cols },
            .symmetric = parsed.options.contains("--symmetric"),
            .write = .{ .matrix = output_opt },
        };

        try main.runPrecision(tensor.runRandom, io, opt, try optionPrecision(parsed), gpa);
    }

    /// Executes the interactive graphical viewer or reports unavailability if the graphics stack is disabled.
    pub fn runView(io: std.Io, gpa: Allocator, arena: Allocator, sub: SubcommandAction) !void {
        const allowed_options = &.{};

        const allowed_flags = &.{};

        const parsed = try parseArgs(sub.args, arena, allowed_options, allowed_flags);

        if (try runHelpIfRequested(io, parsed, help_view)) return;

        try limitPositional(parsed, 1, "ARGUMENTS", "view");

        const path: ?[]const u8 = if (parsed.positional.len == 1) parsed.positional[0] else null;

        if (path) |p| {
            std.Io.Dir.cwd().access(io, p, .{}) catch |err| {
                if (err == error.FileNotFound) std.log.err("INPUT FILE '{s}' NOT FOUND", .{p});

                return err;
            };
        }

        try viewer.runView(io, .{ .file = path }, gpa);
    }

    /// Dispatches a parsed subcommand to the function that runs it, defaulting BLAS to one thread only once real work begins.
    pub fn runSubcommand(io: std.Io, gpa: Allocator, arena: Allocator, sub: SubcommandAction) !void {
        threading.setBlasThreads(1);

        switch (sub.name) {
            .eig => try runEig(io, gpa, arena, sub),
            .factor => try runFactor(io, gpa, arena, sub),
            .fft => try runFft(io, gpa, arena, sub),
            .hf => try runHartreeFock(io, gpa, arena, sub),
            .isprime => try runIsPrime(io, gpa, arena, sub),
            .mform => try runFormat(io, gpa, arena, sub),
            .mm => try runMatmul(io, gpa, arena, sub),
            .molint => try runMolint(io, gpa, arena, sub),
            .mp => try runMollerPlesset(io, gpa, arena, sub),
            .plot => try runPlot(io, gpa, arena, sub),
            .primes => try runPrimes(io, gpa, arena, sub),
            .randn => try runRandn(io, gpa, arena, sub),
            .view => try runView(io, gpa, arena, sub),
        }
    }

    /// Prints a subcommand help message when -h or --help was passed and reports whether it was printed.
    fn runHelpIfRequested(io: std.Io, parsed: ParsedArgs, message: []const u8) !bool {
        if (!parsed.options.contains("-h") and !parsed.options.contains("--help")) return false;

        try runHelp(io, message);

        return true;
    }

    /// Returns true if an argument token starts like a signed integer or decimal number.
    fn isNumber(s: []const u8) bool {
        if (s.len == 0) return false;

        const start: usize = if (s[0] == '-' or s[0] == '+') 1 else 0;

        if (start >= s.len) return false;

        if (s[start] >= '0' and s[start] <= '9') {
            return true;
        }

        if (s[start] == '.' and start + 1 < s.len) {
            return s[start + 1] >= '0' and s[start + 1] <= '9';
        }

        return false;
    }

    /// Classifies the command line into input files (input.json by default), a help request, or a subcommand with its arguments.
    fn parse(args: []const []const u8, allocator: Allocator) !Action {
        if (args.len <= 1) return .{ .files = try allocator.dupe([]const u8, &.{"input.json"}) };

        if (std.meta.stringToEnum(Subcommand, args[1])) |name| {
            return .{ .subcommand = .{ .name = name, .args = args[2..] } };
        }

        for (args[1..]) |arg| if (std.mem.eql(u8, arg, "-h") or std.mem.eql(u8, arg, "--help")) {
            return .help;
        };

        for (args[1..]) |arg| if (std.mem.startsWith(u8, arg, "-")) {
            return .{ .unknown_option = arg };
        };

        return .{ .files = try allocator.dupe([]const u8, args[1..]) };
    }

    /// Splits subcommand arguments into positional values, options with values, and flags, rejecting any not in the allowed lists.
    fn parseArgs(args: []const []const u8, allocator: Allocator, comptime options_allowed: []const []const u8, comptime flags_allowed: []const []const u8) !ParsedArgs {
        var positional, var options = .{ ArrayList([]const u8).empty, StringHashMap([]const u8).init(allocator) };

        var i: usize = 0;

        while (i < args.len) : (i += 1) {
            const arg = args[i];

            if (std.mem.startsWith(u8, arg, "-")) {
                if (isListed(arg, &.{ "-h", "--help" }) or isListed(arg, flags_allowed)) {
                    try options.put(arg, "");

                    continue;
                }

                if (!isListed(arg, options_allowed)) {
                    std.log.err("UNKNOWN '{s}' OPTION", .{arg});

                    return error.UnknownOption;
                }

                const has_val = i + 1 < args.len and (!std.mem.startsWith(u8, args[i + 1], "-") or isNumber(args[i + 1]));

                if (has_val) {
                    try options.put(arg, args[i + 1]);

                    i += 1;
                }

                if (!has_val) {
                    try options.put(arg, "");
                }

                continue;
            }

            try positional.append(allocator, arg);
        }

        return .{ .positional = try positional.toOwnedSlice(allocator), .options = options };
    }

    /// Returns the position of the colon before the columns of a FILE:COLUMNS argument, or null when other text than columns follows it.
    fn findColumns(arg: []const u8) ?usize {
        const colon = std.mem.lastIndexOfScalar(u8, arg, ':') orelse return null;

        return if (ListKind.columns.accepts(arg[colon + 1 ..])) colon else null;
    }

    /// Returns whether an argument is one of the listed names.
    fn isListed(arg: []const u8, names: []const []const u8) bool {
        for (names) |name| if (std.mem.eql(u8, arg, name)) return true;

        return false;
    }

    /// Joins list elements separated by spaces after a list option or the columns of a file by commas, since PowerShell also splits lists.
    fn joinLists(args: []const []const u8, arena: Allocator) ![]const []const u8 {
        var joined, var list: ?ListKind, var is_started = .{ ArrayList([]const u8).empty, null, false };

        for (args) |arg| {
            const is_element = if (list) |kind| kind.accepts(std.mem.trim(u8, arg, ",")) else false;

            if (is_element and is_started) {
                const last = &joined.items[joined.items.len - 1];

                last.* = try std.mem.join(arena, ",", &.{ std.mem.trimEnd(u8, last.*, ","), std.mem.trim(u8, arg, ",") });

                continue;
            }

            try joined.append(arena, if (is_element) std.mem.trimEnd(u8, arg, ",") else arg);

            is_started = is_element or findColumns(arg) != null;

            if (!is_element) list = LIST_OPTIONS.get(arg) orelse if (is_started) .columns else null;
        }

        return try joined.toOwnedSlice(arena);
    }

    /// Lists the command-line flag of every molecular integral, spelled as the integral table name in --kebab-case.
    fn integralFlags() [molecular_integrals.integral_table.len][]const u8 {
        const fields = @typeInfo(molecular_integrals.Calculate).@"struct".field_names;

        if (fields.len != molecular_integrals.integral_table.len) @compileError("INTEGRAL TABLE MUST COVER EVERY CALCULATE FIELD");

        var flags: [molecular_integrals.integral_table.len][]const u8 = undefined;

        for (molecular_integrals.integral_table, 0..) |entry, i| flags[i] = "--" ++ kebabCase(entry.name);

        return flags;
    }

    /// Converts a snake_case identifier to kebab-case at compile time.
    fn kebabCase(comptime name: []const u8) *const [name.len]u8 {
        comptime {
            var buf: [name.len]u8 = undefined;

            for (name, 0..) |c, i| buf[i] = if (c == '_') '-' else c;

            const out = buf;

            return &out;
        }
    }

    /// Parses the algorithm option as a kebab-case variant name of the algorithm union A, returning null when absent.
    fn optionAlgorithm(comptime A: type, parsed: ParsedArgs) !?A {
        const str = try optionValue(parsed, Flag.algorithm) orelse return null;

        inline for (comptime std.meta.tags(std.meta.Tag(A))) |tag| {
            if (std.mem.eql(u8, str, comptime kebabCase(@tagName(tag)))) return @unionInit(A, @tagName(tag), .{});
        }

        std.log.err("INVALID VALUE '{s}' FOR ALGORITHM OPTION", .{str});

        return error.InvalidOptionValue;
    }

    /// Splits arguments into those of the individual plots, which are separated by '+'.
    fn splitPlots(args: []const []const u8, arena: Allocator) ![]const []const []const u8 {
        var plots, var start = .{ ArrayList([]const []const u8).empty, @as(usize, 0) };

        for (args, 0..) |arg, i| if (std.mem.eql(u8, arg, "+")) {
            try plots.append(arena, args[start..i]);

            start = i + 1;
        };

        try plots.append(arena, args[start..]);

        return try plots.toOwnedSlice(arena);
    }

    /// Copies the options holding for all plots from the arguments of one plot, rejecting those already given for another plot.
    fn copyCommonOptions(common: *ParsedArgs, parsed: ParsedArgs) !void {
        inline for (.{ Flag.dpi, Flag.fps, Flag.layout, Flag.output, Flag.size, Flag.theme }) |flag| {
            const value = try optionValue(parsed, flag);

            if (value != null and common.options.contains(flag.long)) {
                std.log.err(flag.label ++ " OPTION HOLDS FOR ALL PLOTS AND MUST BE GIVEN ONLY ONCE", .{});

                return error.InvalidOptionValue;
            }

            if (value) |text| try common.options.put(flag.long, text);
        }
    }

    /// Parses the files, columns, animation, line options, and axes of one plot.
    fn parsePlot(parsed: ParsedArgs, arena: Allocator) !line_plot.PlotOptions {
        const files, const columns = try parseColumns(parsed.positional, arena);

        return .{
            .files = files,
            .columns = columns,
            .animate = try optionNumbers(parsed, usize, Flag.animate, arena),
            .alphas = try optionNumbers(parsed, ?f64, Flag.alphas, arena),
            .colors = try optionWords(parsed, Flag.colors, arena),
            .legends = try optionWords(parsed, Flag.legends, arena),
            .markers = try optionNames(parsed, line_plot.Marker, Flag.markers, arena),
            .offsets = try optionNumbers(parsed, ?f64, Flag.offsets, arena),
            .scales = try optionNumbers(parsed, ?f64, Flag.scales, arena),
            .styles = try optionNames(parsed, line_plot.Style, Flag.styles, arena),
            .widths = try optionNumbers(parsed, ?f64, Flag.widths, arena),
            .title = try optionValue(parsed, Flag.title) orelse "",
            .x = .{
                .label = try optionValue(parsed, Flag.xlabel) orelse "",
                .limits = try optionPair(parsed, f64, Flag.xlim, "MIN,MAX", arena),
                .logarithmic = parsed.options.contains("--xlog"),
            },
            .y = .{
                .label = try optionValue(parsed, Flag.ylabel) orelse "",
                .limits = try optionPair(parsed, f64, Flag.ylim, "MIN,MAX", arena),
                .logarithmic = parsed.options.contains("--ylog"),
            },
        };
    }

    /// Splits FILE:COLUMNS arguments into paths and columns, which are null for a path without columns.
    fn parseColumns(args: []const []const u8, arena: Allocator) !struct { []const []const u8, []const ?[]const usize } {
        const files, const columns = .{ try arena.dupe([]const u8, args), try arena.alloc(?[]const usize, args.len) };

        for (args, files, columns) |arg, *file, *selected| {
            selected.* = null;

            const colon = findColumns(arg) orelse continue;

            file.*, selected.* = .{ arg[0..colon], try parseNumbers(usize, arg[colon + 1 ..], arena) };
        }

        return .{ files, columns };
    }

    /// Parses comma-separated integers or real numbers.
    fn parseNumbers(comptime T: type, list: []const u8, arena: Allocator) ![]const T {
        const words = try splitList(list, arena);

        const numbers = try arena.alloc(T, words.len);

        for (words, numbers) |word, *number| {
            number.* = (if (T == usize) std.fmt.parseInt(usize, word, 10) else std.fmt.parseFloat(f64, word)) catch {
                std.log.err("INVALID NUMBER '{s}' IN THE '{s}' LIST", .{ word, list });

                return error.InvalidOptionValue;
            };
        }

        return numbers;
    }

    /// Splits a comma-separated list into its elements.
    fn splitList(list: []const u8, arena: Allocator) ![]const []const u8 {
        var words, var elements = .{ std.mem.splitScalar(u8, list, ','), ArrayList([]const u8).empty };

        while (words.next()) |word| try elements.append(arena, word);

        return try elements.toOwnedSlice(arena);
    }

    /// Parses the positional integer of a prime number subcommand as decimal digits or, with --mersenne, as the exponent of 2^p-1.
    fn parseNumber(parsed: ParsedArgs, comptime cmd: []const u8) !prime_numbers.Number {
        try requirePositional(parsed, 1, "NUMBERS", cmd);

        const digits = parsed.positional[0];

        if (!parsed.options.contains("--mersenne")) return .{ .decimal = digits };

        const exponent = std.fmt.parseInt(u32, digits, 10) catch {
            std.log.err("INVALID VALUE '{s}' FOR MERSENNE EXPONENT", .{digits});

            return error.InvalidExponent;
        };

        return .{ .mersenne = exponent };
    }

    /// Returns the value of an option given by its short or long flag, or null when absent, rejecting a flag passed without a value.
    fn optionValue(parsed: ParsedArgs, comptime flag: Flag) !?[]const u8 {
        const short = if (flag.short) |name| parsed.options.get(name) else null;

        const val = short orelse parsed.options.get(flag.long) orelse return null;

        if (val.len == 0) {
            std.log.err("MISSING VALUE FOR " ++ flag.label ++ " OPTION", .{});

            return error.MissingOptionValue;
        }

        return val;
    }

    /// Parses an integer option, returning the default when absent and rejecting malformed values or values below the minimum.
    fn optionInt(parsed: ParsedArgs, comptime I: type, comptime flag: Flag, default: I, min: I) !I {
        const str = try optionValue(parsed, flag) orelse return default;

        const val = std.fmt.parseInt(I, str, 10) catch |err| {
            std.log.err("INVALID VALUE FOR " ++ flag.label ++ " OPTION", .{});

            return err;
        };

        if (val < min) {
            std.log.err("INVALID VALUE FOR " ++ flag.label ++ " OPTION", .{});

            return error.InvalidOptionValue;
        }

        return val;
    }

    /// Parses an option holding the two numbers described by their names, returning null when absent.
    fn optionPair(parsed: ParsedArgs, comptime T: type, comptime flag: Flag, comptime names: []const u8, arena: Allocator) !?[2]T {
        if (!parsed.options.contains(flag.long)) return null;

        const numbers = try optionNumbers(parsed, T, flag, arena);

        if (numbers.len != 2) {
            std.log.err("INVALID VALUE FOR " ++ flag.label ++ " OPTION, TWO NUMBERS '" ++ names ++ "' ARE REQUIRED", .{});

            return error.InvalidOptionValue;
        }

        return numbers[0..2].*;
    }

    /// Parses the option holding the theme of an image, returning the default one when absent.
    fn optionTheme(parsed: ParsedArgs, default: line_plot.Theme) !line_plot.Theme {
        const name = try optionValue(parsed, Flag.theme) orelse return default;

        return std.meta.stringToEnum(line_plot.Theme, name) orelse {
            std.log.err("UNKNOWN THEME '{s}'", .{name});

            return error.InvalidOptionValue;
        };
    }

    /// Parses an option holding comma-separated names of enumeration members, where an empty one is null, returning none when absent.
    fn optionNames(parsed: ParsedArgs, comptime T: type, comptime flag: Flag, arena: Allocator) ![]const ?T {
        const words = try optionWords(parsed, flag, arena);

        const names = try arena.alloc(?T, words.len);

        for (words, names) |word, *name| name.* = if (word) |text| std.meta.stringToEnum(T, text) orelse {
            std.log.err("UNKNOWN VALUE '{s}' FOR " ++ flag.label ++ " OPTION", .{text});

            return error.InvalidOptionValue;
        } else null;

        return names;
    }

    /// Splits an option holding comma-separated words, where an empty one is null, returning none when absent.
    fn optionWords(parsed: ParsedArgs, comptime flag: Flag, arena: Allocator) ![]const ?[]const u8 {
        const elements = try splitList(try optionValue(parsed, flag) orelse return &.{}, arena);

        const words = try arena.alloc(?[]const u8, elements.len);

        for (elements, words) |element, *word| word.* = if (element.len > 0) element else null;

        return words;
    }

    /// Parses an option holding comma-separated integers or real numbers, returning none when absent.
    fn optionNumbers(parsed: ParsedArgs, comptime T: type, comptime flag: Flag, arena: Allocator) ![]const T {
        return try parseNumbers(T, try optionValue(parsed, flag) orelse return &.{}, arena);
    }

    /// Parses the floating-point precision option, returning f64 when absent and rejecting names that are not a precision.
    fn optionPrecision(parsed: ParsedArgs) !Precision {
        const str = try optionValue(parsed, Flag.precision) orelse return .f64;

        return std.meta.stringToEnum(Precision, str) orelse {
            std.log.err("INVALID VALUE '{s}' FOR PRECISION OPTION", .{str});

            return error.InvalidOptionValue;
        };
    }

    /// Parses a positional matrix or tensor dimension, rejecting malformed and zero values with the argument label in the message.
    fn positiveDimension(str: []const u8, label: []const u8) !usize {
        const val = std.fmt.parseInt(usize, str, 10) catch 0;

        if (val == 0) {
            std.log.err("INVALID VALUE FOR '{s}' ARGUMENT, A POSITIVE INTEGER IS REQUIRED", .{label});

            return error.InvalidDimension;
        }

        return val;
    }

    /// Rejects more positional arguments than a subcommand accepts, naming the argument kind and the subcommand in the message.
    fn limitPositional(parsed: ParsedArgs, max: usize, comptime what: []const u8, comptime cmd: []const u8) !void {
        if (parsed.positional.len <= max) return;

        std.log.err("TOO MANY " ++ what ++ " SPECIFIED FOR '" ++ cmd ++ "' SUBCOMMAND", .{});

        return error.TooManyArguments;
    }

    /// Requires between one and max positional arguments, naming the argument kind and the subcommand in the message.
    fn requirePositional(parsed: ParsedArgs, max: usize, comptime what: []const u8, comptime cmd: []const u8) !void {
        try limitPositional(parsed, max, what, cmd);

        if (parsed.positional.len > 0) return;

        std.log.err(what ++ " ARE REQUIRED FOR '" ++ cmd ++ "' SUBCOMMAND", .{});

        return error.MissingArgument;
    }

    /// Parses the molecule file, basis sets, charge, multiplicity, spin treatment, and optimized geometry path of a subcommand.
    fn parseSystemArgs(parsed: ParsedArgs, arena: Allocator, comptime cmd: []const u8) !SystemArgs {
        try requirePositional(parsed, 1, "MOLECULE FILES", cmd);

        const basis = try builtinBasis(arena, try optionValue(parsed, Flag.basis) orelse "sto-3g");

        const aux = try optionValue(parsed, Flag.aux_basis);

        const optimize = parsed.options.contains("--optimize");

        return .{
            .aux_basis = if (aux) |b| try builtinBasis(arena, b) else null,
            .basis = basis,
            .charge = try optionInt(parsed, i32, Flag.charge, 0, std.math.minInt(i32)),
            .generalized = parsed.options.contains("--generalized"),
            .geometry = if (optimize) try std.mem.concat(arena, u8, &.{ parsed.positional[0], ".opt" }) else null,
            .multiplicity = try optionInt(parsed, u32, Flag.multiplicity, 1, 1),
            .system = .{ .path = parsed.positional[0] },
        };
    }

    /// Resolves a basis argument, keeping file paths and builtin prefixes intact while prefixing bare names with builtin:.
    fn builtinBasis(arena: Allocator, name: []const u8) ![]const u8 {
        if (std.mem.indexOfAny(u8, name, "/\\:") != null or std.mem.endsWith(u8, name, ".g94")) return name;

        return std.mem.concat(arena, u8, &.{ "builtin:", name });
    }
};

/// Represents the action mapping command parameters to the simulation trajectory.
const Action = union(enum) {
    files: []const []const u8,
    help: void,
    subcommand: SubcommandAction,
    unknown_option: []const u8,
};

/// Represents the phase space mapping of discrete physical options and coordinate arguments.
const ParsedArgs = struct {
    positional: []const []const u8,
    options: std.StringHashMap([]const u8),
};

/// Decimal digits, at least one of which every number on the command line contains.
const DIGITS = "0123456789";

/// Options of the plot subcommand whose list elements may also be separated by spaces.
const LIST_OPTIONS = std.StaticStringMap(ListKind).initComptime(.{
    .{ "-a", .numbers },
    .{ "--alphas", .numbers },
    .{ "--animate", .numbers },
    .{ "--colors", .colors },
    .{ "--layout", .numbers },
    .{ "--markers", .markers },
    .{ "--offsets", .numbers },
    .{ "--scales", .numbers },
    .{ "--size", .numbers },
    .{ "--styles", .styles },
    .{ "--widths", .numbers },
    .{ "--xlim", .numbers },
    .{ "--ylim", .numbers },
});

/// Option representations for subcommands executed in physical basis space.
const Subcommand = enum {
    eig,
    factor,
    fft,
    hf,
    isprime,
    mform,
    mm,
    molint,
    mp,
    plot,
    primes,
    randn,
    view,
};

/// Represents subcommand arguments mapped to physical actions.
const SubcommandAction = struct {
    name: Subcommand,
    args: []const []const u8,
};

/// Kind of the elements of a command-line list, which tells them apart from the file names that may follow the list.
const ListKind = enum {
    colors,
    columns,
    markers,
    numbers,
    styles,

    /// Returns true if all comma-separated elements of an argument are of this kind.
    fn accepts(self: ListKind, arg: []const u8) bool {
        var elements = std.mem.tokenizeScalar(u8, arg, ',');

        if (elements.peek() == null) return false;

        while (elements.next()) |element| if (!switch (self) {
            .colors => line_plot.parseColor(element) != null,
            .columns => std.mem.indexOfNone(u8, element, DIGITS) == null,
            .markers => std.meta.stringToEnum(line_plot.Marker, element) != null,
            .styles => std.meta.stringToEnum(line_plot.Style, element) != null,
            .numbers => std.mem.indexOfNone(u8, element, "0123456789+-.eE") == null and std.mem.indexOfAny(u8, element, DIGITS) != null,
        }) return false;

        return true;
    }
};

/// Molecular system specification shared by the electronic structure subcommands, with the optimized geometry path when optimizing.
const SystemArgs = struct {
    aux_basis: ?[]const u8,
    basis: []const u8,
    charge: i32,
    generalized: bool,
    geometry: ?[]const u8,
    multiplicity: u32,
    system: System,
};

/// Command-line option identified by its long and optional short spelling, with the label used in its error messages.
const Flag = struct {
    short: ?[]const u8 = null,
    long: []const u8,
    label: []const u8,

    const algorithm: Flag = .{ .short = "-a", .long = "--algorithm", .label = "ALGORITHM" };
    const alpha: Flag = .{ .short = "-a", .long = "--alpha", .label = "ALPHA" };
    const alphas: Flag = .{ .long = "--alphas", .label = "ALPHAS" };
    const animate: Flag = .{ .short = "-a", .long = "--animate", .label = "ANIMATE" };
    const aux_basis: Flag = .{ .short = "-a", .long = "--aux-basis", .label = "AUX BASIS" };
    const basis: Flag = .{ .short = "-b", .long = "--basis", .label = "BASIS" };
    const charge: Flag = .{ .short = "-c", .long = "--charge", .label = "CHARGE" };
    const colors: Flag = .{ .long = "--colors", .label = "COLORS" };
    const dpi: Flag = .{ .long = "--dpi", .label = "DPI" };
    const eigenvalues: Flag = .{ .short = "-e", .long = "--eigenvalues", .label = "EIGENVALUES" };
    const eigenvectors: Flag = .{ .short = "-v", .long = "--eigenvectors", .label = "EIGENVECTORS" };
    const fps: Flag = .{ .long = "--fps", .label = "FPS" };
    const gap: Flag = .{ .short = "-g", .long = "--gap", .label = "GAP" };
    const interval: Flag = .{ .short = "-i", .long = "--interval", .label = "INTERVAL" };
    const layout: Flag = .{ .long = "--layout", .label = "LAYOUT" };
    const legends: Flag = .{ .short = "-l", .long = "--legends", .label = "LEGENDS" };
    const log_interval: Flag = .{ .short = "-l", .long = "--log-interval", .label = "LOG INTERVAL" };
    const markers: Flag = .{ .long = "--markers", .label = "MARKERS" };
    const multiplicity: Flag = .{ .short = "-s", .long = "--multiplicity", .label = "MULTIPLICITY" };
    const nthreads: Flag = .{ .short = "-n", .long = "--nthreads", .label = "NTHREADS" };
    const offsets: Flag = .{ .long = "--offsets", .label = "OFFSETS" };
    const order: Flag = .{ .short = "-o", .long = "--order", .label = "ORDER" };
    const output: Flag = .{ .short = "-o", .long = "--output", .label = "OUTPUT" };
    const precision: Flag = .{ .short = "-p", .long = "--precision", .label = "PRECISION" };
    const scales: Flag = .{ .long = "--scales", .label = "SCALES" };
    const seed: Flag = .{ .short = "-s", .long = "--seed", .label = "SEED" };
    const size: Flag = .{ .long = "--size", .label = "SIZE" };
    const start: Flag = .{ .short = "-s", .long = "--start", .label = "START" };
    const styles: Flag = .{ .long = "--styles", .label = "STYLES" };
    const theme: Flag = .{ .long = "--theme", .label = "THEME" };
    const title: Flag = .{ .short = "-t", .long = "--title", .label = "TITLE" };
    const widths: Flag = .{ .long = "--widths", .label = "WIDTHS" };
    const xlabel: Flag = .{ .long = "--xlabel", .label = "XLABEL" };
    const xlim: Flag = .{ .long = "--xlim", .label = "XLIM" };
    const ylabel: Flag = .{ .long = "--ylabel", .label = "YLABEL" };
    const ylim: Flag = .{ .long = "--ylim", .label = "YLIM" };
};
