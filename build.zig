//! Build script compiling zinq, its C/C++ bridges and viewer, linking external numerical libraries, and defining run, test, and docs steps.

const std = @import("std");

/// Compiler flags of the C++ sources, of which only the integral code uses the last two, fast math and OpenMP on Linux.
const cpp_flags = [_][]const u8{ "-DNDEBUG", "-Dexprtk_disable_string_capabilities", "-ffast-math", "-fopenmp" };

/// Entry point of the build graph configuring the zinq executable, documentation, and unit tests for the target.
pub fn build(b: *std.Build) !void {
    const target, const optimize = .{ b.standardTargetOptions(.{}), b.standardOptimizeOption(.{}) };

    const cpu, const os = .{ target.result.cpu, target.result.os.tag };

    const triple = b.fmt("{s}-{s}-{s}", .{ @tagName(cpu.arch), @tagName(os), @tagName(target.result.abi) });

    const suffix = if (cpu.model == std.Target.Cpu.Model.baseline(.x86_64, target.result.os)) "-baseline" else "";

    const ext = b.fmt("external-{s}{s}", .{ triple, suffix });

    const zinq = b.createModule(.{
        .root_source_file = b.path("src/main.zig"),
        .target = target,
        .optimize = optimize,
        .strip = optimize == .fast or optimize == .small,
        .link_libc = true,
        .link_libcpp = true,
    });

    const has_graphics = try linkDependencies(b, zinq, ext);

    const config = try createConfig(b, ext, has_graphics);

    zinq.addImport("config", config);

    zinq.addAnonymousImport("embed", .{ .root_source_file = b.path("example/embedded.zig") });

    const exe = b.addExecutable(.{ .name = "zinq", .root_module = zinq, .use_llvm = true });

    if (target.result.ofmt == .elf and zinq.strip.?) exe.lto = .thin;

    const bin_dir: std.Build.InstallDir = if (target.query.cpu_arch == null) .bin else .{ .custom = triple };

    b.getInstallStep().dependOn(&b.addInstallArtifact(exe, .{ .dest_dir = .{ .override = bin_dir } }).step);

    const run = b.addRunArtifact(exe);

    run.addPassthruArgs();

    b.step("run", "Run the application").dependOn(&run.step);

    const docs = b.addLibrary(.{ .name = "main", .root_module = zinq }).getEmittedDocs();

    const install_docs = b.addInstallDirectory(.{ .source_dir = docs, .install_dir = .prefix, .install_subdir = "../docs/code" });

    b.step("docs", "Generate documentation").dependOn(&install_docs.step);

    const filters = b.option([]const []const u8, "test-filter", "Run only tests whose name contains the text") orelse &.{};

    const tests = b.createModule(.{
        .root_source_file = b.path("test/main.zig"),
        .target = target,
        .optimize = optimize,
        .strip = zinq.strip,
    });

    tests.addImport("zinq", zinq);

    const exe_test = b.addTest(.{
        .root_module = tests,
        .filters = filters,
        .test_runner = .{ .path = b.path("test/runner.zig"), .mode = .simple },
        .use_llvm = true,
    });

    b.step("test", "Run unit tests").dependOn(&b.addRunArtifact(exe_test).step);

    // Removing unreferenced sections crashes on this target.
    if (os == .macos and cpu.arch == .x86_64) for ([_]*std.Build.Step.Compile{ exe, exe_test }) |artifact| {
        artifact.link_gc_sections = false;
    };
}

/// Adds all C++ files of the viewer, repeating the configuration when files come or go.
fn addViewerSources(b: *std.Build, module: *std.Build.Module) !void {
    b.dependOnDirectoryContents(b.path("src"));

    const dir = try b.root.openDir(b.graph.io, "src", .{ .iterate = true });
    defer dir.close(b.graph.io);

    var files = dir.iterate();

    while (try files.next(b.graph.io)) |file| {
        if (!std.mem.startsWith(u8, file.name, "viewer") or !std.mem.endsWith(u8, file.name, ".cpp")) continue;

        module.addCSourceFile(.{ .file = b.path(b.pathJoin(&.{ "src", file.name })), .flags = cpp_flags[0..2] });
    }
}

/// Creates the module with the versions of zinq and its libraries and the availability of the viewer.
fn createConfig(b: *std.Build, ext: []const u8, has_graphics: bool) !*std.Build.Module {
    const options = b.addOptions();

    const dir = try b.root.openDir(b.graph.io, ext, .{});
    defer dir.close(b.graph.io);

    const text = dir.readFileAlloc(b.graph.io, "versions.json", b.allocator, .unlimited) catch "{}";

    const versions = try std.json.parseFromSliceLeaky(std.json.Value, b.allocator, text, .{});

    for ([_][]const u8{ "libint", "libxc", "openblas" }) |lib| {
        const version = if (versions.object.get(lib)) |value| value.string else "UNKNOWN";

        options.addOption([]const u8, b.fmt("{s}_version", .{lib}), version);
    }

    options.addOption([]const u8, "version", getVersion(b));

    options.addOption(bool, "has_graphics", has_graphics);

    return options.createModule();
}

/// Returns the version described by git tags with the number of later commits and their hash, or UNKNOWN without git.
fn getVersion(b: *std.Build) []const u8 {
    const output = switch (b.runFallible(&.{ "git", "describe", "--tags", "--match", "v*" }, .{ .stderr_behavior = .ignore })) {
        .success => |stdout| std.mem.trim(u8, stdout, " \r\n"),
        else => return "UNKNOWN",
    };

    const hash = std.mem.lastIndexOf(u8, output, "-g") orelse return output;

    const count = std.mem.lastIndexOfScalar(u8, output[0..hash], '-') orelse return output;

    return b.fmt("{s}+{s}.{s}", .{ output[0..count], output[count + 1 .. hash], output[hash + 1 ..] });
}

/// Adds the C++ sources, external libraries, and translated headers to the module, returning whether the viewer is available.
fn linkDependencies(b: *std.Build, module: *std.Build.Module, ext: []const u8) !bool {
    b.root.access(b.graph.io, ext, .{}) catch |err| {
        std.log.err("REQUIRED DEPENDENCIES DIRECTORY '{s}' IS NOT ACCESSIBLE", .{ext});

        return err;
    };

    const target = module.resolved_target.?.result;

    const is_linux, const lib_dir = .{ target.os.tag == .linux, b.fmt("{s}/lib", .{ext}) };

    const has_graphics = (!is_linux or target.isGnuLibC()) and for ([_][]const u8{ "glad", "glfw3", "imgui" }) |lib| {
        b.root.access(b.graph.io, b.fmt("{s}/lib{s}.a", .{ lib_dir, lib }), .{}) catch break false;
    } else true;

    module.addLibraryPath(b.path(lib_dir));

    module.addIncludePath(b.path("src"));

    for ([_][]const u8{ "include", "include/eigen3", "include/imgui" }) |dir| {
        module.addIncludePath(b.path(b.pathJoin(&.{ ext, dir })));
    }

    module.addCSourceFile(.{ .file = b.path("src/libint.cpp"), .flags = cpp_flags[0..if (is_linux) 4 else 3] });

    module.addCSourceFile(.{ .file = b.path("src/exprtk.cpp"), .flags = cpp_flags[0..2] });

    if (has_graphics) try addViewerSources(b, module);

    const libraries = [_][]const u8{ "int2", "openblas", "xc", "glad", "glfw3", "imgui" };

    for (libraries[0..if (has_graphics) 6 else 3]) |lib| {
        module.linkSystemLibrary(lib, .{ .preferred_link_mode = .static, .use_pkg_config = .no });
    }

    if (is_linux) module.linkSystemLibrary("omp", .{ .preferred_link_mode = .static, .use_pkg_config = .no });

    if (is_linux and target.isGnuLibC()) module.linkSystemLibrary("dl", .{ .use_pkg_config = .no });

    if (target.os.tag == .windows and has_graphics) module.linkSystemLibrary("gdi32", .{ .use_pkg_config = .no });

    for ([_][]const u8{ "cblas", "exprtk", "lapacke", "libint", "libxc", "viewer" }) |name| {
        const header = b.addTranslateC(.{
            .root_source_file = b.path(b.fmt("src/{s}.h", .{name})),
            .target = module.resolved_target.?,
            .optimize = module.optimize.?,
            .link_libc = true,
        });

        header.addIncludePath(b.path(b.fmt("{s}/include", .{ext})));

        module.addImport(name, header.createModule());
    }

    return has_graphics;
}
