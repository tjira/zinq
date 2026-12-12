//! Build script compiling zinq, its C/C++ bridges and viewer, linking external numerical libraries, and defining run, test, and docs steps.

const std = @import("std");

/// Stores the instruction set and version metadata of the third-party quantum chemical and numerical libraries.
const LibraryVersions = struct {
    cpu: []const u8 = "UNKNOWN",
    libint: []const u8 = "UNKNOWN",
    libxc: []const u8 = "UNKNOWN",
    openblas: []const u8 = "UNKNOWN",
};

/// Entry point of the build graph configuring the zinq executable, documentation, and unit test steps for the target.
pub fn build(b: *std.Build) !void {
    const target = b.standardTargetOptions(.{});

    const zinq_module = try setupZinq(b, b.standardOptimizeOption(.{}), target);

    setupTests(b, zinq_module);
}

/// Rejects libraries compiled for the x86-64-v3 instruction set when the target CPU lacks its extensions, preventing SIGILL at runtime.
fn checkLibraryCpu(target: std.Target, lib_cpu: []const u8, ext: []const u8) !void {
    if (target.cpu.arch != .x86_64 or !std.mem.eql(u8, lib_cpu, "x86_64_v3")) return;

    const required = .{ .avx, .avx2, .bmi, .bmi2, .cx16, .f16c, .fma, .lzcnt, .movbe, .popcnt, .sahf, .sse4_2, .ssse3, .xsave };

    if (std.Target.x86.featureSetHasAll(target.cpu.features, required)) return;

    std.log.err("LIBRARIES IN '{s}' REQUIRE THE 'x86_64_v3' CPU BUT THE TARGET CPU IS '{s}'", .{ ext, target.cpu.model.name });

    return error.IncompatibleLibraryCpu;
}

/// Extracts numerical library version identifiers from target dependency metadata.
fn getLibraryVersions(b: *std.Build, ext: []const u8) LibraryVersions {
    const dir = b.root.openDir(b.graph.io, ext, .{}) catch return .{};
    defer dir.close(b.graph.io);

    const content = dir.readFileAlloc(b.graph.io, "versions.json", b.allocator, .unlimited) catch return .{};

    const options: std.json.ParseOptions = .{ .ignore_unknown_fields = true };

    const parsed = std.json.parseFromSlice(LibraryVersions, b.allocator, content, options) catch return .{};

    return parsed.value;
}

/// Queries git tags to determine the build version string, falling back to UNKNOWN.
fn getVersion(b: *std.Build) []const u8 {
    const command = .{ "git", "describe", "--tags" };

    const result = std.process.run(b.allocator, b.graph.io, .{ .argv = &command }) catch return "UNKNOWN";

    defer {
        b.allocator.free(result.stdout);
        b.allocator.free(result.stderr);
    }

    if (result.term.exited != 0) return "UNKNOWN";

    const version = b.allocator.dupe(u8, std.mem.trim(u8, result.stdout, " \n\r\t")) catch return "UNKNOWN";

    const j = std.mem.lastIndexOf(u8, version, "-g") orelse return version;

    const i = std.mem.lastIndexOfScalar(u8, version[0..j], '-') orelse return version;

    version[i], version[j] = .{ '+', '.' };

    return version;
}

/// Configures native C/C++ dependencies, compiler flags, and translated headers, returning whether graphics are enabled.
fn linkDependencies(b: *std.Build, module: *std.Build.Module, ext: []const u8) !bool {
    b.root.access(b.graph.io, ext, .{}) catch |err| {
        if (err == error.FileNotFound) {
            std.log.err("REQUIRED DEPENDENCIES DIRECTORY '{s}' DOES NOT EXIST", .{ext});
        }

        return err;
    };

    const lib_dir = try std.fmt.allocPrint(b.allocator, "{s}/lib", .{ext});

    const inc_dir = try std.fmt.allocPrint(b.allocator, "{s}/include", .{ext});

    module.addLibraryPath(b.path(lib_dir));
    module.addIncludePath(b.path(inc_dir));

    module.addIncludePath(b.path("src"));

    inline for (.{ "include/eigen3", "include/imgui" }) |sub| {
        module.addIncludePath(b.path(try std.fmt.allocPrint(b.allocator, "{s}/{s}", .{ ext, sub })));
    }

    const target = module.resolved_target.?.result;

    const is_linux, const is_windows, const is_gnu = .{ target.os.tag == .linux, target.os.tag == .windows, target.isGnuLibC() };

    const base_flags = [_][]const u8{
        "-DNDEBUG",
        "-ffast-math",
        "-fno-math-errno",
        "-fno-trapping-math",
        "-Dexprtk_disable_string_capabilities",
    };

    const flags: []const []const u8 = if (is_linux) &(.{"-fopenmp"} ++ base_flags) else &base_flags;

    var has_graphics = !is_linux or is_gnu;

    for ([_][]const u8{ "libglad.a", "libglfw3.a", "libimgui.a" }) |lib| {
        if (!has_graphics) break;

        const path = std.fmt.allocPrint(b.allocator, "{s}/{s}", .{ lib_dir, lib }) catch {
            has_graphics = false;

            break;
        };

        b.root.access(b.graph.io, path, .{}) catch {
            has_graphics = false;

            break;
        };
    }

    const exact_base = [_][]const u8{ "-DNDEBUG", "-Dexprtk_disable_string_capabilities" };

    const exact_flags: []const []const u8 = if (is_linux) &(.{"-fopenmp"} ++ exact_base) else &exact_base;

    module.addCSourceFile(.{ .file = b.path("src/libint.cpp"), .flags = flags });
    module.addCSourceFile(.{ .file = b.path("src/exprtk.cpp"), .flags = exact_flags });

    if (has_graphics) {
        const viewer_sources = [_][]const u8{
            "src/viewer.cpp",
            "src/viewer_build.cpp",
            "src/viewer_calc.cpp",
            "src/viewer_cube.cpp",
            "src/viewer_forcefield.cpp",
            "src/viewer_gui.cpp",
            "src/viewer_isosurface.cpp",
            "src/viewer_ptable.cpp",
            "src/viewer_pubchem.cpp",
            "src/viewer_render.cpp",
            "src/viewer_shader.cpp",
            "src/viewer_shortcuts.cpp",
            "src/viewer_mesh.cpp",
            "src/viewer_trajectory.cpp",
            "src/viewer_uff_params.cpp",
            "src/viewer_uff_typing.cpp",
        };

        inline for (viewer_sources) |src| {
            module.addCSourceFile(.{ .file = b.path(src), .flags = exact_flags });
        }
    }

    for ([_][]const u8{ "int2", "openblas", "xc" }) |lib| {
        module.linkSystemLibrary(lib, .{ .preferred_link_mode = .static, .use_pkg_config = .no });
    }

    if (has_graphics) {
        inline for (.{ "glad", "glfw3", "imgui" }) |lib| {
            module.linkSystemLibrary(lib, .{ .preferred_link_mode = .static, .use_pkg_config = .no });
        }
    }

    if (is_linux) {
        module.linkSystemLibrary("omp", .{ .preferred_link_mode = .static, .use_pkg_config = .no });

        if (is_gnu) {
            module.linkSystemLibrary("dl", .{ .use_pkg_config = .no });
        }
    }

    if (is_windows and has_graphics) {
        module.linkSystemLibrary("gdi32", .{ .use_pkg_config = .no });
    }

    inline for (.{ "cblas", "exprtk", "lapacke", "libint", "libxc", "viewer" }) |name| {
        module.addImport(name, translateHeader(b, module, b.path("src/" ++ name ++ ".h"), b.path(inc_dir)));
    }

    return has_graphics;
}

/// Configures the unit test module and registers the test build step.
fn setupTests(b: *std.Build, zinq_module: *std.Build.Module) void {
    const test_module = b.createModule(.{
        .root_source_file = b.path("test/main.zig"),
        .target = zinq_module.resolved_target,
        .strip = zinq_module.strip,
        .optimize = zinq_module.optimize,
        .link_libc = zinq_module.link_libc,
        .link_libcpp = true,
    });

    test_module.addImport("zinq", zinq_module);

    const exe_test = b.addTest(.{
        .root_module = test_module,
        .use_llvm = true,
    });

    const run_exe_test = b.addRunArtifact(exe_test);

    b.step("test", "Run unit tests").dependOn(&run_exe_test.step);
}

/// Configures the main zinq executable, build options, run step, and documentation step.
fn setupZinq(b: *std.Build, opt: std.builtin.OptimizeMode, target: std.Build.ResolvedTarget) !*std.Build.Module {
    const zinq_module = b.createModule(.{
        .root_source_file = b.path("src/main.zig"),
        .target = target,
        .optimize = opt,
        .strip = opt == .fast or opt == .small,
        .link_libc = true,
        .link_libcpp = true,
    });

    const embed_module = b.createModule(.{
        .root_source_file = b.path("example/embedded.zig"),
    });

    zinq_module.addImport("embed", embed_module);

    const docs = b.addLibrary(.{ .name = "main", .root_module = zinq_module }).getEmittedDocs();

    const arch, const os = .{ @tagName(target.result.cpu.arch), @tagName(target.result.os.tag) };

    const ext = try std.fmt.allocPrint(b.allocator, "external-{s}-{s}-{s}", .{ arch, os, @tagName(target.result.abi) });

    const has_graphics = try linkDependencies(b, zinq_module, ext);

    const options, const lib_versions = .{ b.addOptions(), getLibraryVersions(b, ext) };

    try checkLibraryCpu(target.result, lib_versions.cpu, ext);

    options.addOption([]const u8, "version", getVersion(b));

    options.addOption([]const u8, "libint_version", lib_versions.libint);

    options.addOption([]const u8, "libxc_version", lib_versions.libxc);

    options.addOption([]const u8, "openblas_version", lib_versions.openblas);

    options.addOption(bool, "has_graphics", has_graphics);

    zinq_module.addOptions("config", options);

    const exe_zinq = b.addExecutable(.{
        .name = "zinq",
        .root_module = zinq_module,
        .use_llvm = true,
    });

    if (target.result.ofmt == .elf and (opt == .fast or opt == .small)) {
        exe_zinq.lto = .thin;
    }

    if (target.query.cpu_arch == null) {
        b.installArtifact(exe_zinq);
    }

    if (target.query.cpu_arch != null) {
        const triple = try std.fmt.allocPrint(b.allocator, "{s}-{s}-{s}", .{ arch, os, @tagName(target.result.abi) });

        const dest: std.Build.InstallDir = .{ .custom = triple };

        b.getInstallStep().dependOn(&b.addInstallArtifact(exe_zinq, .{ .dest_dir = .{ .override = dest } }).step);
    }

    const run_exe_zinq = b.addRunArtifact(exe_zinq);

    run_exe_zinq.addPassthruArgs();

    b.step("run", "Run the application").dependOn(&run_exe_zinq.step);

    const docs_zinq = b.addInstallDirectory(.{ .source_dir = docs, .install_dir = .prefix, .install_subdir = "../docs/code" });

    b.step("docs", "Generate documentation").dependOn(&docs_zinq.step);

    return zinq_module;
}

/// Configures a C translation build step for an external library header and returns the resulting module.
fn translateHeader(b: *std.Build, module: *std.Build.Module, file: std.Build.LazyPath, inc_dir: std.Build.LazyPath) *std.Build.Module {
    const trans = b.addTranslateC(.{
        .root_source_file = file,
        .target = module.resolved_target.?,
        .optimize = module.optimize.?,
        .link_libc = true,
    });

    trans.addIncludePath(inc_dir);

    return trans.createModule();
}
