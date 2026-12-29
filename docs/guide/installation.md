# Installation

Zinq is a single self-contained executable. It contains the numerical libraries (OpenBLAS, Libint, and Libxc), the built-in basis sets, the molecular viewer, and the line plotter. It can be installed from the Python Package Index, downloaded as a prebuilt binary, or compiled from source.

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

The x86_64 executables require a processor with the x86-64-v3 extensions (AVX2 and FMA). Intel introduced them with Haswell in 2013 and AMD with Excavator in 2015. Older processors stop with an illegal instruction error, which the `pip` launcher explains. For these processors, every release also provides slower builds that run on any x86_64 processor. Their names end with `-baseline`, such as `zinq-x86_64-linux-gnu-baseline`.

After downloading, place the executable in a directory on the `PATH` and, on Linux and macOS, make it executable with `chmod +x zinq`.

## Building from Source

Zinq is written in [Zig](https://ziglang.org) 0.17.1. A source build needs only `make`, `curl`, and an archive tool. The `makefile` downloads the matching compiler and the precompiled external libraries when they are missing.

```bash
git clone https://github.com/tjira/zinq.git
cd zinq
make
```

The executable is written to `zig-out/bin/zinq`. The `make` call also creates the scripts `.env.sh`, `.env.fish`, and `.env.ps1`. Sourcing the script of your shell adds the compiler and the executable to the `PATH`. If Zig and the external libraries are already present, the same build is obtained directly with

```bash
zig build --release=fast
```

The unit tests run with `zig build --release=fast test` and the API reference is generated with `zig build docs`.

### Cross-Compilation

An executable for another system can be built on any machine. The target is given by the operating system `OS` (`linux`, `macos`, or `windows`), the architecture `ARCH` (`x86_64` or `aarch64`), and optionally the C library `ABI` (`gnu` or `musl` on Linux).

```bash
make OS=linux ABI=musl
make OS=macos ARCH=aarch64
make OS=windows
```

Omitted values default to the build machine. A native build is optimized for the processor of the build machine. A cross build targets the same processors as the release binaries, x86-64-v3 on x86_64 and the baseline processor on aarch64. Both defaults are overridden by `CPU`, e.g. `make OS=linux CPU=baseline` for x86_64 processors without AVX2.

## Verifying the Installation

Running `zinq --help` prints the versions of Zig, Zinq, OpenBLAS, Libint, and Libxc followed by the list of subcommands. A first calculation is the Hartree–Fock energy of a molecule in an `.xyz` file.

```bash
zinq hf water.xyz
```
