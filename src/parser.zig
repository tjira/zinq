//! Maps parameters from argument space $\mathcal{P}$ to physical Hamiltonian simulation targets.

const std = @import("std");

const Allocator = std.mem.Allocator;
const ArrayList = std.ArrayList;
const StringHashMap = std.StringHashMap;

const electronic_structure = @import("electronic_structure.zig");
const fourier_transform = @import("fourier_transform.zig");
const hartree_fock = @import("hartree_fock.zig");
const main = @import("main.zig");
const molecular_integrals = @import("molecular_integrals.zig");
const moller_plesset = @import("moller_plesset.zig");
const tensor = @import("tensor.zig");
const viewer = @import("viewer.zig");

const printf = @import("read_write.zig").printf;

/// Represents the action mapping command parameters to the simulation trajectory.
pub const Action = union(enum) {
    files: []const []const u8,
    help: void,
    subcommand: SubcommandAction,
    unknown_option: []const u8,
};

/// Represents the phase space mapping of discrete physical options and coordinate arguments.
pub const ParsedArgs = struct {
    positional: []const []const u8,
    options: std.StringHashMap([]const u8),
};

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
        \\  fft           PERFORM FAST FOURIER TRANSFORM ON TENSOR DATA
        \\  hf            RUN HARTREE-FOCK METHOD DIRECTLY ON MOLECULAR COORDINATES
        \\  mform         FORMAT INPUT MATRIX OR TENSOR FILE TO STANDARDIZED ZINQ NOTATION
        \\  mm            PERFORM MATRIX MULTIPLICATION ON INPUT MATRIX FILES
        \\  molint        CALCULATE MOLECULAR INTEGRALS DIRECTLY ON MOLECULAR COORDINATES
        \\  mp            RUN MOLLER-PLESSET PERTURBATION THEORY ON MOLECULAR COORDINATES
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
        \\  -n, --nthreads        NUMBER OF THREADS (DEFAULT: 1)
        \\  --random              GENERATE RANDOM SYMMETRIC MATRIX OF GIVEN SIZE
        \\  --print               PRINT EIGENVALUES AND EIGENVECTORS TO TERMINAL
        \\  -h, --help            PRINT THIS HELP MESSAGE AND EXIT
        \\
        \\ARGUMENTS:
        \\  file / dim            INPUT SYMMETRIC MATRIX FILE OR RANDOM MATRIX DIMENSION
        \\
    ;

    /// Help message for the discrete Fourier transform subcommand, detailing usage, options, and arguments.
    pub const help_fft =
        \\
        \\USAGE: zinq fft [ARGUMENTS] [OPTIONS]
        \\
        \\OPTIONS:
        \\  -o, --output          OUTPUT FILE PATH TO SAVE RESULT TENSOR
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

    /// Help message for the matrix and tensor formatting subcommand, detailing usage, options, and arguments.
    pub const help_mform =
        \\
        \\USAGE: zinq mform [ARGUMENTS] [OPTIONS]
        \\
        \\OPTIONS:
        \\  -o, --output          OUTPUT FILE PATH TO SAVE FORMATTED TENSOR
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
        \\  -n, --nthreads        NUMBER OF THREADS (DEFAULT: 1)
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
        \\  -n, --nthreads        NUMBER OF THREADS (DEFAULT: 1)
        \\  -s, --multiplicity    SPECIFY MULTIPLICITY (DEFAULT: 1)
        \\  --coulomb             CALCULATE COULOMB REPULSION INTEGRALS
        \\  --coulomb-2c          CALCULATE 2-CENTER COULOMB METRIC INTEGRALS
        \\  --coulomb-2c-d1       CALCULATE 2-CENTER COULOMB METRIC DERIVATIVES
        \\  --coulomb-3c          CALCULATE 3-CENTER COULOMB REPULSION INTEGRALS
        \\  --coulomb-3c-d1       CALCULATE 3-CENTER COULOMB DERIVATIVES
        \\  --coulomb-d1          CALCULATE COULOMB REPULSION DERIVATIVES
        \\  --coulomb-ri          CALCULATE RESOLUTION-OF-IDENTITY FITTING TENSOR
        \\  --coulomb-ri-d1       CALCULATE RI 2C AND 3C INTEGRAL DERIVATIVES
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

    /// Help message for standard normal random matrix generator subcommand, detailing options and arguments.
    pub const help_randn =
        \\
        \\USAGE: zinq randn [ARGUMENTS] [OPTIONS]
        \\
        \\OPTIONS:
        \\  -o, --output          OUTPUT FILE PATH TO SAVE GENERATED MATRIX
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
        \\  file                  OPTIONAL INPUT MOLECULE OR TRAJECTORY IN XYZ FORMAT (.xyz)
        \\
        \\CONTROLS:
        \\  Left Drag             ORBIT ROTATION
        \\  Left Drag (Selected)  MOVE SELECTED ATOMS
        \\  Middle Drag           ROLL CAMERA
        \\  Right Drag            PAN TRANSLATION
        \\  Left Click            SELECT ATOM / ADD ATOM / CLEAR ON EMPTY
        \\  Shift + Left Click    TOGGLE MULTI-SELECTION
        \\  Scroll Wheel          SMOOTH ZOOM
        \\  Drag & Drop           LOAD XYZ STRUCTURE / TRAJECTORY
        \\  Space                 PLAY / PAUSE TRAJECTORY
        \\  Left / Right Arrow    PREVIOUS / NEXT FRAME
        \\  Home / End            FIRST / LAST FRAME
        \\  Up / Down Arrow       INCREASE / DECREASE SPEED
        \\  R                     RESET CAMERA VIEW
        \\  P                     TOGGLE PROJECTION
        \\  B                     TOGGLE BACKGROUND
        \\  G                     TOGGLE GRADIENT BONDS
        \\  L                     TOGGLE GLOBAL ATOM LABELS
        \\  M                     TOGGLE 3D MEASUREMENTS
        \\  Tab                   CYCLE DISPLAY STYLE
        \\  Shift + Tab           CYCLE BOND STYLE
        \\  C                     CLEAR ATOM SELECTION
        \\  Delete / Backspace    DELETE SELECTED ATOMS
        \\  Ctrl + Z              UNDO GEOMETRY EDIT
        \\  Ctrl + Y              REDO GEOMETRY EDIT
        \\  F1                    TOGGLE GUI OVERLAY
        \\  F2                    PERIODIC TABLE / ADD ATOM
        \\  F12                   QUICK SCREENSHOT
        \\  Ctrl + O              OPEN FILE DIALOG
        \\  Ctrl + S              SAVE GEOMETRY DIALOG
        \\  Ctrl + Shift + S      SAVE TRAJECTORY DIALOG
        \\  Shift + S             SAVE SCREENSHOT DIALOG
        \\  Esc                   CLOSE OVERLAY / CLEAR SELECTION
        \\  Ctrl + Q              QUIT VIEWER
        \\
    ;

    /// Initializes the parser by mapping the raw argument space $\mathcal{P}$ to a parsed action.
    pub fn init(args: []const []const u8, allocator: Allocator) !@This() {
        const action = try parse(args, allocator);

        return .{ .action = action };
    }

    /// Directs the parsed argument action into the corresponding state space execution path.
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
                try printf(io, "UNKNOWN '{s}' OPTION\n", .{opt});

                return error.UnknownOption;
            },
        }
    }

    /// Projects symmetric matrix parameters into eigenvalue and eigenvector solution states.
    pub fn runEig(io: std.Io, gpa: Allocator, arena: Allocator, sub: SubcommandAction) !void {
        const allowed_options = &.{
            "-e",
            "--eigenvalues",
            "-n",
            "--nthreads",
            "-v",
            "--eigenvectors",
        };

        const allowed_flags = &.{
            "--print",
            "--random",
        };

        const parsed = try parseArgs(io, sub.args, arena, allowed_options, allowed_flags);

        if (parsed.options.contains("-h") or parsed.options.contains("--help")) {
            try runHelp(io, help_eig);

            return;
        }

        const is_random = parsed.options.contains("--random");

        if (parsed.positional.len > 1) {
            const msg = if (is_random) "MULTIPLE DIMENSIONS SPECIFIED\n" else "MULTIPLE MATRIX FILES SPECIFIED\n";

            try printf(io, "{s}", .{msg});

            return if (is_random) error.MultipleDimensions else error.MultipleMatrixFiles;
        }

        if (parsed.positional.len == 0) {
            const msg = if (is_random)
                "DIMENSION ARGUMENT IS REQUIRED FOR RANDOM 'eig' SUBCOMMAND\n"
            else
                "MATRIX FILE IS REQUIRED FOR 'eig' SUBCOMMAND\n";

            try printf(io, "{s}", .{msg});

            return if (is_random) error.MissingDimension else error.MissingMatrixFile;
        }

        const eigenvalues_opt = parsed.options.get("-e") orelse parsed.options.get("--eigenvalues");

        if (eigenvalues_opt) |e| if (e.len == 0) {
            try printf(io, "MISSING VALUE FOR EIGENVALUES OPTION\n", .{});

            return error.MissingEigenvaluesValue;
        };

        const eigenvectors_opt = parsed.options.get("-v") orelse parsed.options.get("--eigenvectors");

        if (eigenvectors_opt) |v| if (v.len == 0) {
            try printf(io, "MISSING VALUE FOR EIGENVECTORS OPTION\n", .{});

            return error.MissingEigenvectorsValue;
        };

        const nthreads = try parseNthreads(io, parsed);

        const matrix_source: tensor.MatrixSource = if (is_random) blk: {
            const dim = std.fmt.parseInt(usize, parsed.positional[0], 10) catch |err| {
                try printf(io, "INVALID VALUE FOR DIMENSION ARGUMENT\n", .{});

                return err;
            };

            if (dim == 0) {
                try printf(io, "INVALID VALUE FOR DIMENSION ARGUMENT\n", .{});

                return error.InvalidDimension;
            }

            break :blk .{ .random = .{ .shape = .{ dim, dim }, .symmetric = true } };
        } else .{ .file = parsed.positional[0] };

        const print = parsed.options.contains("--print");

        const opt = tensor.EigOptions{
            .matrix = matrix_source,
            .log = .{ .eigenvalues = print, .eigenvectors = print },
            .nthreads = nthreads,
            .write = .{ .eigenvalues = eigenvalues_opt, .eigenvectors = eigenvectors_opt },
        };

        var result = try tensor.runEig(f64, io, opt, true, gpa);
        defer result.deinit(gpa);
    }

    /// Executes discrete Fourier transform $\mathcal{F}[\mathbf{A}]$ on input or random tensors from parsed options.
    pub fn runFft(io: std.Io, gpa: Allocator, arena: Allocator, sub: SubcommandAction) !void {
        const allowed_options = &.{
            "-o",
            "--output",
            "-s",
            "--seed",
        };

        const allowed_flags = &.{
            "--complex",
            "--inverse",
            "--print",
            "--random",
        };

        const parsed = try parseArgs(io, sub.args, arena, allowed_options, allowed_flags);

        if (parsed.options.contains("-h") or parsed.options.contains("--help")) {
            try runHelp(io, help_fft);

            return;
        }

        const is_random = parsed.options.contains("--random");

        if (!is_random) {
            if (parsed.positional.len > 1) {
                try printf(io, "TOO MANY TENSOR FILES SPECIFIED FOR 'fft' SUBCOMMAND\n", .{});

                return error.TooManyArguments;
            }

            if (parsed.positional.len == 0) {
                try printf(io, "TENSOR FILE IS REQUIRED FOR 'fft' SUBCOMMAND\n", .{});

                return error.MissingTensorFile;
            }
        }

        if (is_random) {
            if (parsed.positional.len == 0) {
                try printf(io, "SHAPE ARGUMENTS ARE REQUIRED FOR RANDOM 'fft' SUBCOMMAND\n", .{});

                return error.MissingShapeArgument;
            }

            if (parsed.positional.len > 5) {
                try printf(io, "TOO MANY SHAPE ARGUMENTS SPECIFIED FOR 'fft' SUBCOMMAND\n", .{});

                return error.TooManyArguments;
            }
        }

        const output_opt = parsed.options.get("-o") orelse parsed.options.get("--output");

        if (output_opt) |o| if (o.len == 0) {
            try printf(io, "MISSING VALUE FOR OUTPUT OPTION\n", .{});

            return error.MissingOutputValue;
        };

        const seed_opt = parsed.options.get("-s") orelse parsed.options.get("--seed");

        if (seed_opt) |s| if (s.len == 0) {
            try printf(io, "MISSING VALUE FOR SEED OPTION\n", .{});

            return error.MissingSeedValue;
        };

        const seed = if (seed_opt) |s| std.fmt.parseInt(u64, s, 10) catch |err| {
            try printf(io, "INVALID VALUE FOR SEED OPTION\n", .{});

            return err;
        } else 0;

        var tensor_source: fourier_transform.TensorSource = undefined;

        if (is_random) {
            const shape = try arena.alloc(usize, parsed.positional.len);

            for (parsed.positional, 0..) |pos, i| {
                shape[i] = std.fmt.parseInt(usize, pos, 10) catch |err| {
                    try printf(io, "INVALID VALUE FOR SHAPE ARGUMENT\n", .{});

                    return err;
                };

                if (shape[i] == 0) {
                    try printf(io, "INVALID VALUE FOR SHAPE ARGUMENT\n", .{});

                    return error.InvalidDimension;
                }

                if (!std.math.isPowerOfTwo(shape[i])) {
                    try printf(io, "SHAPE ARGUMENTS MUST BE POWERS OF TWO\n", .{});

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
            .tensor = tensor_source,
            .write = .{ .tensor = output_opt },
        };

        var result = try fourier_transform.run(f64, io, opt, true, gpa);
        defer result.deinit(gpa);
    }

    /// Iteratively simulates physical systems described by the parsed json files.
    pub fn runFiles(io: std.Io, gpa: Allocator, arena: Allocator, files: []const []const u8) !void {
        for (files) |e| try main.run(f64, io, e, gpa, arena);
    }

    /// Reads tensor data from disk, standardizes formatting, and writes to target file.
    pub fn runFormat(io: std.Io, gpa: Allocator, arena: Allocator, sub: SubcommandAction) !void {
        const allowed_options = &.{
            "-o",
            "--output",
        };

        const allowed_flags = &.{
            "--complex",
            "--print",
        };

        const parsed = try parseArgs(io, sub.args, arena, allowed_options, allowed_flags);

        if (parsed.options.contains("-h") or parsed.options.contains("--help")) {
            try runHelp(io, help_mform);

            return;
        }

        if (parsed.positional.len > 1) {
            try printf(io, "MULTIPLE TENSOR FILES SPECIFIED\n", .{});

            return error.MultipleTensorFiles;
        }

        if (parsed.positional.len == 0) {
            try printf(io, "TENSOR FILE IS REQUIRED FOR 'mform' SUBCOMMAND\n", .{});

            return error.MissingTensorFile;
        }

        const output_opt = parsed.options.get("-o") orelse parsed.options.get("--output");

        if (output_opt) |o| if (o.len == 0) {
            try printf(io, "MISSING VALUE FOR OUTPUT OPTION\n", .{});

            return error.MissingOutputValue;
        };

        const opt = tensor.FormatOptions{
            .complex = parsed.options.contains("--complex"),
            .log = .{ .matrix = parsed.options.contains("--print") },
            .matrix = parsed.positional[0],
            .write = .{ .matrix = output_opt },
        };

        var result = try tensor.runFormat(f64, io, opt, true, gpa);
        defer result.deinit(gpa);
    }

    /// Projects CLI subcommand parameters into Hartree-Fock electronic states.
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

        const parsed = try parseArgs(io, sub.args, arena, allowed_options, allowed_flags);

        if (parsed.options.contains("-h") or parsed.options.contains("--help")) {
            try runHelp(io, help_hf);

            return;
        }

        if (parsed.positional.len > 1) {
            try printf(io, "MULTIPLE MOLECULE FILES SPECIFIED\n", .{});

            return error.MultipleMoleculeFiles;
        }

        if (parsed.positional.len == 0) {
            try printf(io, "MOLECULE FILE IS REQUIRED FOR 'hf' SUBCOMMAND\n", .{});

            return error.MissingMoleculeFile;
        }

        const basis_opt = parsed.options.get("-b") orelse parsed.options.get("--basis");

        if (basis_opt) |b| if (b.len == 0) {
            try printf(io, "MISSING VALUE FOR BASIS OPTION\n", .{});

            return error.MissingBasisValue;
        };

        const multiplicity_opt = parsed.options.get("-s") orelse parsed.options.get("--multiplicity");

        if (multiplicity_opt) |s| if (s.len == 0) {
            try printf(io, "MISSING VALUE FOR MULTIPLICITY OPTION\n", .{});

            return error.MissingMultiplicityValue;
        };

        const charge_opt = parsed.options.get("-c") orelse parsed.options.get("--charge");

        if (charge_opt) |c| if (c.len == 0) {
            try printf(io, "MISSING VALUE FOR CHARGE OPTION\n", .{});

            return error.MissingChargeValue;
        };

        const multiplicity = if (multiplicity_opt) |s| blk: {
            const val = std.fmt.parseInt(u32, s, 10) catch |err| {
                try printf(io, "INVALID VALUE FOR MULTIPLICITY OPTION\n", .{});

                return err;
            };

            if (val == 0) {
                try printf(io, "INVALID VALUE FOR MULTIPLICITY OPTION\n", .{});

                return error.InvalidMultiplicity;
            }

            break :blk val;
        } else 1;

        const charge = if (charge_opt) |c| std.fmt.parseInt(i32, c, 10) catch |err| {
            try printf(io, "INVALID VALUE FOR CHARGE OPTION\n", .{});

            return err;
        } else 0;

        const basis_resolved = try std.fmt.allocPrint(arena, "builtin:{s}", .{basis_opt orelse "sto-3g"});

        const aux_basis_opt = parsed.options.get("-a") orelse parsed.options.get("--aux-basis");

        if (aux_basis_opt) |a| if (a.len == 0) {
            try printf(io, "MISSING VALUE FOR AUX BASIS OPTION\n", .{});

            return error.MissingAuxBasisValue;
        };

        const aux_basis_resolved = if (aux_basis_opt) |b| try std.fmt.allocPrint(arena, "builtin:{s}", .{b}) else null;

        const optimize = parsed.options.contains("--optimize");

        const opt_geom_path = if (optimize) try std.fmt.allocPrint(arena, "{s}.opt", .{parsed.positional[0]}) else null;

        const opt = hartree_fock.Options{
            .system = parsed.positional[0],
            .basis = basis_resolved,
            .aux_basis = aux_basis_resolved,
            .multiplicity = multiplicity,
            .charge = charge,
            .generalized = parsed.options.contains("--generalized"),
            .integral_direct = parsed.options.contains("--direct"),
            .optimize = if (optimize) .{ .bfgs = .{} } else null,
            .write = .{ .geometry = opt_geom_path },
        };

        var result = try electronic_structure.run(f64, io, opt, true, gpa);
        defer result.deinit(gpa);
    }

    /// Outputs the configuration option spectrum to guide simulation setup.
    pub fn runHelp(io: std.Io, message: []const u8) !void {
        try printf(io, "{s}", .{message});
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
        };

        const allowed_flags = &.{
            "--print",
            "--random",
            "--trans-a",
            "--trans-b",
        };

        const parsed = try parseArgs(io, sub.args, arena, allowed_options, allowed_flags);

        if (parsed.options.contains("-h") or parsed.options.contains("--help")) {
            try runHelp(io, help_mm);

            return;
        }

        const is_random = parsed.options.contains("--random");

        if (!is_random) {
            if (parsed.positional.len > 2) {
                try printf(io, "TOO MANY MATRIX FILES SPECIFIED FOR 'mm' SUBCOMMAND\n", .{});

                return error.TooManyArguments;
            }

            if (parsed.positional.len < 2) {
                try printf(io, "TWO MATRIX FILES ARE REQUIRED FOR 'mm' SUBCOMMAND\n", .{});

                return error.MissingMatrixFile;
            }
        }

        if (is_random) {
            if (parsed.positional.len == 0) {
                try printf(io, "SHAPE ARGUMENTS ARE REQUIRED FOR RANDOM 'mm' SUBCOMMAND\n", .{});

                return error.MissingShapeArgument;
            }

            if (parsed.positional.len > 3) {
                try printf(io, "TOO MANY SHAPE ARGUMENTS SPECIFIED FOR 'mm' SUBCOMMAND\n", .{});

                return error.TooManyArguments;
            }
        }

        const alpha_opt = parsed.options.get("-a") orelse parsed.options.get("--alpha");

        if (alpha_opt) |a| if (a.len == 0) {
            try printf(io, "MISSING VALUE FOR ALPHA OPTION\n", .{});

            return error.MissingAlphaValue;
        };

        const output_opt = parsed.options.get("-o") orelse parsed.options.get("--output");

        if (output_opt) |o| if (o.len == 0) {
            try printf(io, "MISSING VALUE FOR OUTPUT OPTION\n", .{});

            return error.MissingOutputValue;
        };

        const alpha = if (alpha_opt) |a| std.fmt.parseFloat(f64, a) catch |err| {
            try printf(io, "INVALID VALUE FOR ALPHA OPTION\n", .{});

            return err;
        } else 1;

        const nthreads = try parseNthreads(io, parsed);

        var source_a: tensor.MatrixSource = undefined;
        var source_b: tensor.MatrixSource = undefined;

        if (is_random) {
            var m: usize = 0;
            var k: usize = 0;
            var n: usize = 0;

            if (parsed.positional.len == 1) {
                m = std.fmt.parseInt(usize, parsed.positional[0], 10) catch |err| {
                    try printf(io, "INVALID VALUE FOR DIMENSION ARGUMENT\n", .{});

                    return err;
                };

                if (m == 0) {
                    try printf(io, "INVALID VALUE FOR DIMENSION ARGUMENT\n", .{});

                    return error.InvalidDimension;
                }

                k = m;
                n = m;
            }

            if (parsed.positional.len == 2) {
                m = std.fmt.parseInt(usize, parsed.positional[0], 10) catch |err| {
                    try printf(io, "INVALID VALUE FOR M ARGUMENT\n", .{});

                    return err;
                };

                if (m == 0) {
                    try printf(io, "INVALID VALUE FOR M ARGUMENT\n", .{});

                    return error.InvalidDimension;
                }

                k = std.fmt.parseInt(usize, parsed.positional[1], 10) catch |err| {
                    try printf(io, "INVALID VALUE FOR K ARGUMENT\n", .{});

                    return err;
                };

                if (k == 0) {
                    try printf(io, "INVALID VALUE FOR K ARGUMENT\n", .{});

                    return error.InvalidDimension;
                }

                n = m;
            }

            if (parsed.positional.len == 3) {
                m = std.fmt.parseInt(usize, parsed.positional[0], 10) catch |err| {
                    try printf(io, "INVALID VALUE FOR M ARGUMENT\n", .{});

                    return err;
                };

                if (m == 0) {
                    try printf(io, "INVALID VALUE FOR M ARGUMENT\n", .{});

                    return error.InvalidDimension;
                }

                k = std.fmt.parseInt(usize, parsed.positional[1], 10) catch |err| {
                    try printf(io, "INVALID VALUE FOR K ARGUMENT\n", .{});

                    return err;
                };

                if (k == 0) {
                    try printf(io, "INVALID VALUE FOR K ARGUMENT\n", .{});

                    return error.InvalidDimension;
                }

                n = std.fmt.parseInt(usize, parsed.positional[2], 10) catch |err| {
                    try printf(io, "INVALID VALUE FOR N ARGUMENT\n", .{});

                    return err;
                };

                if (n == 0) {
                    try printf(io, "INVALID VALUE FOR N ARGUMENT\n", .{});

                    return error.InvalidDimension;
                }
            }

            source_a = .{ .random = .{ .shape = .{ m, k } } };
            source_b = .{ .random = .{ .shape = .{ k, n } } };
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
            .trans_a = parsed.options.contains("--trans-a"),
            .trans_b = parsed.options.contains("--trans-b"),
            .write = .{ .product = output_opt },
        };

        var result = try tensor.runMatmul(f64, io, opt, true, gpa);
        defer result.deinit(gpa);
    }

    /// Evaluates molecular orbital integrals and nuclear derivatives from parsed CLI options.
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

        const allowed_flags = &.{
            "--coulomb",
            "--coulomb-2c",
            "--coulomb-2c-d1",
            "--coulomb-3c",
            "--coulomb-3c-d1",
            "--coulomb-d1",
            "--coulomb-ri",
            "--coulomb-ri-d1",
            "--generalized",
            "--hamiltonian",
            "--hamiltonian-d1",
            "--kinetic",
            "--kinetic-d1",
            "--nuclear",
            "--nuclear-d1",
            "--output",
            "--overlap",
            "--overlap-d1",
            "--print",
        };

        const parsed = try parseArgs(io, sub.args, arena, allowed_options, allowed_flags);

        if (parsed.options.contains("-h") or parsed.options.contains("--help")) {
            try runHelp(io, help_molint);

            return;
        }

        if (parsed.positional.len > 1) {
            try printf(io, "MULTIPLE MOLECULE FILES SPECIFIED FOR 'molint' SUBCOMMAND\n", .{});

            return error.MultipleMoleculeFiles;
        }

        if (parsed.positional.len == 0) {
            try printf(io, "MOLECULE FILE IS REQUIRED FOR 'molint' SUBCOMMAND\n", .{});

            return error.MissingMoleculeFile;
        }

        const basis_opt = parsed.options.get("-b") orelse parsed.options.get("--basis");

        if (basis_opt) |b| if (b.len == 0) {
            try printf(io, "MISSING VALUE FOR BASIS OPTION\n", .{});

            return error.MissingBasisValue;
        };

        const basis_resolved = try std.fmt.allocPrint(arena, "builtin:{s}", .{basis_opt orelse "sto-3g"});

        const aux_basis_opt = parsed.options.get("-a") orelse parsed.options.get("--aux-basis");

        if (aux_basis_opt) |a| if (a.len == 0) {
            try printf(io, "MISSING VALUE FOR AUX BASIS OPTION\n", .{});

            return error.MissingAuxBasisValue;
        };

        var aux_basis_resolved: ?[]u8 = null;

        if (aux_basis_opt) |a| {
            aux_basis_resolved = try std.mem.concat(arena, u8, &.{ "builtin:", a });
        }

        const multiplicity_opt = parsed.options.get("-s") orelse parsed.options.get("--multiplicity");

        if (multiplicity_opt) |s| if (s.len == 0) {
            try printf(io, "MISSING VALUE FOR MULTIPLICITY OPTION\n", .{});

            return error.MissingMultiplicityValue;
        };

        const multiplicity = if (multiplicity_opt) |s| blk: {
            const val = std.fmt.parseInt(u32, s, 10) catch |err| {
                try printf(io, "INVALID VALUE FOR MULTIPLICITY OPTION\n", .{});

                return err;
            };

            if (val == 0) {
                try printf(io, "INVALID VALUE FOR MULTIPLICITY OPTION\n", .{});

                return error.InvalidMultiplicity;
            }

            break :blk val;
        } else 1;

        const charge_opt = parsed.options.get("-c") orelse parsed.options.get("--charge");

        if (charge_opt) |c| if (c.len == 0) {
            try printf(io, "MISSING VALUE FOR CHARGE OPTION\n", .{});

            return error.MissingChargeValue;
        };

        const charge = if (charge_opt) |c| std.fmt.parseInt(i32, c, 10) catch |err| {
            try printf(io, "INVALID VALUE FOR CHARGE OPTION\n", .{});

            return err;
        } else 0;

        const nthreads = try parseNthreads(io, parsed);

        const calc = molecular_integrals.Calculate{
            .coulomb = parsed.options.contains("--coulomb"),
            .coulomb_2c = parsed.options.contains("--coulomb-2c"),
            .coulomb_2c_d1 = parsed.options.contains("--coulomb-2c-d1"),
            .coulomb_3c = parsed.options.contains("--coulomb-3c"),
            .coulomb_3c_d1 = parsed.options.contains("--coulomb-3c-d1"),
            .coulomb_d1 = parsed.options.contains("--coulomb-d1"),
            .coulomb_ri = parsed.options.contains("--coulomb-ri"),
            .coulomb_ri_d1 = parsed.options.contains("--coulomb-ri-d1"),
            .hamiltonian = parsed.options.contains("--hamiltonian"),
            .hamiltonian_d1 = parsed.options.contains("--hamiltonian-d1"),
            .kinetic = parsed.options.contains("--kinetic"),
            .kinetic_d1 = parsed.options.contains("--kinetic-d1"),
            .nuclear = parsed.options.contains("--nuclear"),
            .nuclear_d1 = parsed.options.contains("--nuclear-d1"),
            .overlap = parsed.options.contains("--overlap"),
            .overlap_d1 = parsed.options.contains("--overlap-d1"),
        };

        const output = parsed.options.contains("--output");

        const write = molecular_integrals.Write{
            .coulomb = if (output and calc.coulomb) "g.mat" else null,
            .coulomb_2c = if (output and calc.coulomb_2c) "J.mat" else null,
            .coulomb_2c_d1 = if (output and calc.coulomb_2c_d1) "dJ.mat" else null,
            .coulomb_3c = if (output and calc.coulomb_3c) "I.mat" else null,
            .coulomb_3c_d1 = if (output and calc.coulomb_3c_d1) "dI.mat" else null,
            .coulomb_d1 = if (output and calc.coulomb_d1) "dg.mat" else null,
            .coulomb_ri = if (output and calc.coulomb_ri) "B.mat" else null,
            .coulomb_ri_d1 = if (output and calc.coulomb_ri_d1) "dI_ri.mat" else null,
            .hamiltonian = if (output and calc.hamiltonian) "H.mat" else null,
            .hamiltonian_d1 = if (output and calc.hamiltonian_d1) "dH.mat" else null,
            .kinetic = if (output and calc.kinetic) "T.mat" else null,
            .kinetic_d1 = if (output and calc.kinetic_d1) "dT.mat" else null,
            .nuclear = if (output and calc.nuclear) "V.mat" else null,
            .nuclear_d1 = if (output and calc.nuclear_d1) "dV.mat" else null,
            .overlap = if (output and calc.overlap) "S.mat" else null,
            .overlap_d1 = if (output and calc.overlap_d1) "dS.mat" else null,
        };

        const print = parsed.options.contains("--print");

        const log = molecular_integrals.Log{
            .coulomb = print and calc.coulomb,
            .coulomb_2c = print and calc.coulomb_2c,
            .coulomb_2c_d1 = print and calc.coulomb_2c_d1,
            .coulomb_3c = print and calc.coulomb_3c,
            .coulomb_3c_d1 = print and calc.coulomb_3c_d1,
            .coulomb_d1 = print and calc.coulomb_d1,
            .coulomb_ri = print and calc.coulomb_ri,
            .coulomb_ri_d1 = print and calc.coulomb_ri_d1,
            .hamiltonian = print and calc.hamiltonian,
            .hamiltonian_d1 = print and calc.hamiltonian_d1,
            .kinetic = print and calc.kinetic,
            .kinetic_d1 = print and calc.kinetic_d1,
            .nuclear = print and calc.nuclear,
            .nuclear_d1 = print and calc.nuclear_d1,
            .overlap = print and calc.overlap,
            .overlap_d1 = print and calc.overlap_d1,
        };

        const opt = molecular_integrals.Options{
            .aux_basis = aux_basis_resolved,
            .basis = basis_resolved,
            .calculate = calc,
            .charge = charge,
            .generalized = parsed.options.contains("--generalized"),
            .log = log,
            .multiplicity = multiplicity,
            .nthreads = nthreads,
            .system = parsed.positional[0],
            .write = write,
        };

        var result = try molecular_integrals.run(f64, io, opt, true, gpa);
        defer result.deinit(gpa);
    }

    /// Projects Hartree-Fock reference states into perturbed Møller-Plesset correlation spaces.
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

        const parsed = try parseArgs(io, sub.args, arena, allowed_options, allowed_flags);

        if (parsed.options.contains("-h") or parsed.options.contains("--help")) {
            try runHelp(io, help_mp);

            return;
        }

        if (parsed.positional.len > 1) {
            try printf(io, "MULTIPLE MOLECULE FILES SPECIFIED\n", .{});

            return error.MultipleMoleculeFiles;
        }

        if (parsed.positional.len == 0) {
            try printf(io, "MOLECULE FILE IS REQUIRED FOR 'mp' SUBCOMMAND\n", .{});

            return error.MissingMoleculeFile;
        }

        const basis_opt = parsed.options.get("-b") orelse parsed.options.get("--basis");

        if (basis_opt) |b| if (b.len == 0) {
            try printf(io, "MISSING VALUE FOR BASIS OPTION\n", .{});

            return error.MissingBasisValue;
        };

        const order_opt = parsed.options.get("-o") orelse parsed.options.get("--order");

        if (order_opt) |o| if (o.len == 0) {
            try printf(io, "MISSING VALUE FOR ORDER OPTION\n", .{});

            return error.MissingOrderValue;
        };

        const order = std.fmt.parseInt(u32, order_opt orelse "2", 10) catch |err| {
            try printf(io, "INVALID VALUE FOR ORDER OPTION\n", .{});

            return err;
        };

        const multiplicity_opt = parsed.options.get("-s") orelse parsed.options.get("--multiplicity");

        if (multiplicity_opt) |s| if (s.len == 0) {
            try printf(io, "MISSING VALUE FOR MULTIPLICITY OPTION\n", .{});

            return error.MissingMultiplicityValue;
        };

        const charge_opt = parsed.options.get("-c") orelse parsed.options.get("--charge");

        if (charge_opt) |c| if (c.len == 0) {
            try printf(io, "MISSING VALUE FOR CHARGE OPTION\n", .{});

            return error.MissingChargeValue;
        };

        const multiplicity = if (multiplicity_opt) |s| blk: {
            const val = std.fmt.parseInt(u32, s, 10) catch |err| {
                try printf(io, "INVALID VALUE FOR MULTIPLICITY OPTION\n", .{});

                return err;
            };

            if (val == 0) {
                try printf(io, "INVALID VALUE FOR MULTIPLICITY OPTION\n", .{});

                return error.InvalidMultiplicity;
            }

            break :blk val;
        } else 1;

        const charge = if (charge_opt) |c| std.fmt.parseInt(i32, c, 10) catch |err| {
            try printf(io, "INVALID VALUE FOR CHARGE OPTION\n", .{});

            return err;
        } else 0;

        const basis_resolved = try std.fmt.allocPrint(arena, "builtin:{s}", .{basis_opt orelse "sto-3g"});

        const aux_basis_opt = parsed.options.get("-a") orelse parsed.options.get("--aux-basis");

        if (aux_basis_opt) |a| if (a.len == 0) {
            try printf(io, "MISSING VALUE FOR AUX BASIS OPTION\n", .{});

            return error.MissingAuxBasisValue;
        };

        const aux_basis_resolved = if (aux_basis_opt) |b| try std.fmt.allocPrint(arena, "builtin:{s}", .{b}) else null;

        const optimize = parsed.options.contains("--optimize");

        const opt_geom_path = if (optimize) try std.fmt.allocPrint(arena, "{s}.opt", .{parsed.positional[0]}) else null;

        const opt = moller_plesset.Options{
            .aux_basis = aux_basis_resolved,
            .hartree_fock = .{
                .system = parsed.positional[0],
                .basis = basis_resolved,
                .aux_basis = aux_basis_resolved,
                .multiplicity = multiplicity,
                .charge = charge,
                .generalized = parsed.options.contains("--generalized"),
                .integral_direct = parsed.options.contains("--direct"),
            },
            .order = order,
            .optimize = if (optimize) .{ .bfgs = .{} } else null,
            .write = .{ .geometry = opt_geom_path },
        };

        var result = try electronic_structure.run(f64, io, opt, true, gpa);
        defer result.deinit(gpa);
    }

    /// Generates pseudorandom tensor elements sampled from normal distribution $\mathcal{N}(0, 1)$.
    pub fn runRandn(io: std.Io, gpa: Allocator, arena: Allocator, sub: SubcommandAction) !void {
        const allowed_options = &.{
            "-o",
            "--output",
            "-s",
            "--seed",
        };

        const allowed_flags = &.{
            "--print",
            "--symmetric",
        };

        const parsed = try parseArgs(io, sub.args, arena, allowed_options, allowed_flags);

        if (parsed.options.contains("-h") or parsed.options.contains("--help")) {
            try runHelp(io, help_randn);

            return;
        }

        if (parsed.positional.len > 2) {
            try printf(io, "TOO MANY ARGUMENTS SPECIFIED FOR 'randn' SUBCOMMAND\n", .{});

            return error.TooManyArguments;
        }

        if (parsed.positional.len < 2) {
            try printf(io, "SHAPE (ROWS AND COLS) IS REQUIRED FOR 'randn' SUBCOMMAND\n", .{});

            return error.MissingShapeArgument;
        }

        const output_opt = parsed.options.get("-o") orelse parsed.options.get("--output");

        if (output_opt) |o| if (o.len == 0) {
            try printf(io, "MISSING VALUE FOR OUTPUT OPTION\n", .{});

            return error.MissingOutputValue;
        };

        const seed_opt = parsed.options.get("-s") orelse parsed.options.get("--seed");

        if (seed_opt) |s| if (s.len == 0) {
            try printf(io, "MISSING VALUE FOR SEED OPTION\n", .{});

            return error.MissingSeedValue;
        };

        const rows = std.fmt.parseInt(usize, parsed.positional[0], 10) catch |err| {
            try printf(io, "INVALID VALUE FOR ROWS ARGUMENT\n", .{});

            return err;
        };

        if (rows == 0) {
            try printf(io, "INVALID VALUE FOR ROWS ARGUMENT\n", .{});

            return error.InvalidDimension;
        }

        const cols = std.fmt.parseInt(usize, parsed.positional[1], 10) catch |err| {
            try printf(io, "INVALID VALUE FOR COLS ARGUMENT\n", .{});

            return err;
        };

        if (cols == 0) {
            try printf(io, "INVALID VALUE FOR COLS ARGUMENT\n", .{});

            return error.InvalidDimension;
        }

        const seed = if (seed_opt) |s| std.fmt.parseInt(u64, s, 10) catch |err| {
            try printf(io, "INVALID VALUE FOR SEED OPTION\n", .{});

            return err;
        } else 0;

        const opt = tensor.RandomOptions{
            .distribution = .{ .normal = .{} },
            .log = .{ .matrix = parsed.options.contains("--print") },
            .seed = seed,
            .shape = .{ rows, cols },
            .symmetric = parsed.options.contains("--symmetric"),
            .write = .{ .matrix = output_opt },
        };

        var result = try tensor.runRandom(f64, io, opt, true, gpa);
        defer result.deinit(gpa);
    }

    /// Executes the interactive graphical viewer or reports unavailability if the graphics stack is disabled.
    pub fn runView(io: std.Io, gpa: Allocator, arena: Allocator, sub: SubcommandAction) !void {
        const allowed_options = &.{};

        const allowed_flags = &.{};

        const parsed = try parseArgs(io, sub.args, arena, allowed_options, allowed_flags);

        if (parsed.options.contains("-h") or parsed.options.contains("--help")) {
            try runHelp(io, help_view);

            return;
        }

        if (parsed.positional.len > 1) {
            try printf(io, "\nERROR: EXPECTED AT MOST ONE POSITIONAL ARGUMENT (.xyz FILE)\n", .{});

            try runHelp(io, help_view);

            return;
        }

        const path: ?[]const u8 = if (parsed.positional.len == 1) parsed.positional[0] else null;

        if (path) |p| {
            std.Io.Dir.cwd().access(io, p, .{}) catch |err| {
                if (err == error.FileNotFound) {
                    try printf(io, "\nINPUT FILE '{s}' NOT FOUND\n", .{p});

                    return;
                }

                return err;
            };
        }

        if (!try viewer.openWindow(path, gpa)) {
            try printf(io, "\nVIEWER IS NOT AVAILABLE OR FAILED TO OPEN\n", .{});
        }
    }

    /// Enforces specific subcommand constraints on physical parameter evaluation.
    pub fn runSubcommand(io: std.Io, gpa: Allocator, arena: Allocator, sub: SubcommandAction) !void {
        switch (sub.name) {
            .eig => try runEig(io, gpa, arena, sub),
            .fft => try runFft(io, gpa, arena, sub),
            .hf => try runHartreeFock(io, gpa, arena, sub),
            .mform => try runFormat(io, gpa, arena, sub),
            .mm => try runMatmul(io, gpa, arena, sub),
            .molint => try runMolint(io, gpa, arena, sub),
            .mp => try runMollerPlesset(io, gpa, arena, sub),
            .randn => try runRandn(io, gpa, arena, sub),
            .view => try runView(io, gpa, arena, sub),
        }
    }

    /// Verifies if an argument token represents a numeric coordinate value in parameter space.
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

    /// Projects the raw command line token sequence into distinct execution pathways.
    fn parse(args: []const []const u8, allocator: Allocator) !Action {
        if (args.len <= 1) {
            const default_files = try allocator.alloc([]const u8, 1);

            default_files[0] = "input.json";

            return .{ .files = default_files };
        }

        if (std.mem.eql(u8, args[1], "eig")) {
            return .{ .subcommand = .{ .name = .eig, .args = args[2..] } };
        }

        if (std.mem.eql(u8, args[1], "fft")) {
            return .{ .subcommand = .{ .name = .fft, .args = args[2..] } };
        }

        if (std.mem.eql(u8, args[1], "hf")) {
            return .{ .subcommand = .{ .name = .hf, .args = args[2..] } };
        }

        if (std.mem.eql(u8, args[1], "mform")) {
            return .{ .subcommand = .{ .name = .mform, .args = args[2..] } };
        }

        if (std.mem.eql(u8, args[1], "mm")) {
            return .{ .subcommand = .{ .name = .mm, .args = args[2..] } };
        }

        if (std.mem.eql(u8, args[1], "molint")) {
            return .{ .subcommand = .{ .name = .molint, .args = args[2..] } };
        }

        if (std.mem.eql(u8, args[1], "mp")) {
            return .{ .subcommand = .{ .name = .mp, .args = args[2..] } };
        }

        if (std.mem.eql(u8, args[1], "randn")) {
            return .{ .subcommand = .{ .name = .randn, .args = args[2..] } };
        }

        if (std.mem.eql(u8, args[1], "view")) {
            return .{ .subcommand = .{ .name = .view, .args = args[2..] } };
        }

        for (args[1..]) |arg| if (std.mem.eql(u8, arg, "-h") or std.mem.eql(u8, arg, "--help")) {
            return .help;
        };

        for (args[1..]) |arg| if (std.mem.startsWith(u8, arg, "-")) {
            return .{ .unknown_option = arg };
        };

        var files: std.ArrayList([]const u8) = .empty;
        errdefer files.deinit(allocator);

        for (args[1..]) |arg| {
            try files.append(allocator, arg);
        }

        return .{ .files = try files.toOwnedSlice(allocator) };
    }

    /// Maps trajectories and options from raw token streams to allowed options in space $\mathcal{P}$.
    fn parseArgs(io: std.Io, args: []const []const u8, allocator: Allocator, comptime options_allowed: []const []const u8, comptime flags_allowed: []const []const u8) !ParsedArgs {
        var positional, var options = .{ ArrayList([]const u8).empty, StringHashMap([]const u8).init(allocator) };

        var i: usize = 0;

        while (i < args.len) : (i += 1) {
            const arg = args[i];

            if (std.mem.startsWith(u8, arg, "-")) {
                if (std.mem.eql(u8, arg, "-h") or std.mem.eql(u8, arg, "--help")) {
                    try options.put(arg, "");

                    continue;
                }

                var is_flag = false;

                inline for (flags_allowed) |opt| if (std.mem.eql(u8, arg, opt)) {
                    is_flag = true;

                    break;
                };

                if (is_flag) {
                    try options.put(arg, "");

                    continue;
                }

                var is_option = false;

                inline for (options_allowed) |opt| if (std.mem.eql(u8, arg, opt)) {
                    is_option = true;

                    break;
                };

                if (!is_option) {
                    try printf(io, "UNKNOWN '{s}' OPTION\n", .{arg});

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

    /// Parses and validates the thread count parameter from command options.
    fn parseNthreads(io: std.Io, parsed: ParsedArgs) !u32 {
        const opt = parsed.options.get("-n") orelse parsed.options.get("--nthreads") orelse return 1;

        if (opt.len == 0) {
            try printf(io, "MISSING VALUE FOR NTHREADS OPTION\n", .{});

            return error.MissingNthreadsValue;
        }

        const val = std.fmt.parseInt(u32, opt, 10) catch |err| {
            try printf(io, "INVALID VALUE FOR NTHREADS OPTION\n", .{});

            return err;
        };

        if (val == 0) {
            try printf(io, "INVALID VALUE FOR NTHREADS OPTION\n", .{});

            return error.InvalidNthreads;
        }

        return val;
    }
};

/// Option representations for subcommands executed in physical basis space.
pub const Subcommand = enum {
    eig,
    fft,
    hf,
    mform,
    mm,
    molint,
    mp,
    randn,
    view,
};

/// Represents subcommand arguments mapped to physical actions.
pub const SubcommandAction = struct {
    name: Subcommand,
    args: []const []const u8,
};
