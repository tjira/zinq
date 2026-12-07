# Installation

Zinq is distributed as a single self-contained executable that bundles the numerical libraries it depends on (OpenBLAS, Libint, and Libxc), the built-in basis sets, and the molecular viewer. It can be installed from the Python Package Index, downloaded as a prebuilt binary, or compiled from source.

## Python Package Index

The simplest installation uses `pip`, which places the `zinq` command on the `PATH` of the active Python environment.

```bash
pip install zinq
```

The package contains only the native executable and a thin launcher, so Python is not involved in any calculation.

## Prebuilt Binaries

Every release on [GitHub](https://github.com/tjira/zinq/releases/latest) provides executables for the following platforms.

| Operating System | Architectures | Notes |
| --- | --- | --- |
| Linux | x86_64, aarch64 | glibc builds include the viewer, static musl builds do not |
| macOS | x86_64, aarch64 | |
| Windows | x86_64, aarch64 | |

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

## Verifying the Installation

Running `zinq --help` prints the versions of Zig, Zinq, OpenBLAS, Libint, and Libxc followed by the list of subcommands. A first calculation is the Hartree–Fock energy of a molecule in an `.xyz` file.

```bash
zinq hf water.xyz
```
