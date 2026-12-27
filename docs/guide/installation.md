# Installation

Zinq is distributed as a single self-contained executable that bundles the numerical libraries it depends on (OpenBLAS, Libint, and Libxc), the built-in basis sets, the molecular viewer, and the line plotter. It can be installed from the Python Package Index, downloaded as a prebuilt binary, or compiled from source.

## Python Package Index

The simplest installation uses `pip`, which places the `zinq` command on the `PATH` of the active Python environment.

```bash
pip install zinq
```

The package contains only the native executable and a thin launcher, so Python is not involved in any calculation. On Linux, `pip` selects the build that matches the system. Systems with glibc 2.17 or newer receive the glibc build, which includes the molecular viewer on x86_64. Systems with an older glibc and musl-based distributions such as Alpine receive a statically linked build without the viewer.

## Prebuilt Binaries

Every release on [GitHub](https://github.com/tjira/zinq/releases/latest) provides executables for the following platforms.

| Operating System | Architectures | Notes |
| --- | --- | --- |
| Linux | x86_64, aarch64 | glibc builds require glibc 2.17 and include the viewer on x86_64, static musl builds run on any Linux without the viewer |
| macOS | x86_64, aarch64 | without the viewer |
| Windows | x86_64, aarch64 | include the viewer |

The x86_64 executables require a processor with the x86-64-v3 extensions (AVX2 and FMA), which Intel introduced with Haswell in 2013 and AMD with Excavator in 2015. Older processors stop with an illegal instruction error, which the `pip` launcher reports with an explanation. For these processors, every release also provides x86_64 builds with the `-baseline` suffix, such as `zinq-x86_64-linux-gnu-baseline`, that run on any x86_64 processor at a lower speed.

After downloading, place the executable in a directory on the `PATH` and, on Linux and macOS, make it executable with `chmod +x zinq`.

## Building from Source

Zinq is written in [Zig](https://ziglang.org) 0.17.1. The repository contains a `makefile` that downloads the matching compiler and the precompiled external libraries when they are missing, so a source build needs only `make`, `curl`, and an archive tool.

```bash
git clone https://github.com/tjira/zinq.git
cd zinq
make
```

The executable is written to `zig-out/bin/zinq`. The `make` call also creates the scripts `.env.sh`, `.env.fish`, and `.env.ps1`, which add the compiler and the executable to the `PATH` of the corresponding shell when sourced. If Zig and the external libraries are already present, the same build is obtained directly with

```bash
zig build --release=fast
```

The unit tests run with `zig build --release=fast test` and the API reference is generated with `zig build docs`.

### Cross-Compilation

Because Zig cross-compiles to every supported platform and the external libraries are precompiled for each of them, an executable for another system is built on any machine by naming the target operating system `OS` (`linux`, `macos`, or `windows`), the architecture `ARCH` (`x86_64` or `aarch64`), and optionally the C library `ABI` (`gnu` or `musl` on Linux).

```bash
make OS=linux ABI=musl
make OS=macos ARCH=aarch64
make OS=windows
```

Omitted values default to the build machine, and the compiler is always the one for the build machine. A native build optimizes for the processor of the build machine, while a cross build targets the processors of the release binaries, which are the x86-64-v3 extensions on x86_64 and the baseline processor on aarch64. Both defaults are overridden by `CPU`, e.g. `make OS=linux CPU=baseline` for x86_64 processors without AVX2.

## Verifying the Installation

Running `zinq --help` prints the versions of Zig, Zinq, OpenBLAS, Libint, and Libxc followed by the list of subcommands. A first calculation is the Hartree–Fock energy of a molecule in an `.xyz` file.

```bash
zinq hf water.xyz
```
