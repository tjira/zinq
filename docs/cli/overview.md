# Command-Line Tools

Besides JSON input files, the Zinq executable provides subcommands that run common tasks directly from the command line. Each subcommand builds the same options as the corresponding [input target](../guide/running_zinq.md) with default values, so its results are identical to those of an equivalent input file.

```bash
zinq <subcommand> [arguments] [options]
```

| Subcommand | Task | Page |
| --- | --- | --- |
| `hf` | Hartree–Fock energy and optional geometry optimization | [Electronic Structure Tools](electronic_structure.md) |
| `mp` | Møller–Plesset perturbation theory | [Electronic Structure Tools](electronic_structure.md) |
| `molint` | Molecular integrals and their nuclear derivatives | [Electronic Structure Tools](electronic_structure.md) |
| `eig` | Eigenvalues and eigenvectors of a symmetric matrix | [Matrix Tools](matrix_tools.md) |
| `mm` | Matrix multiplication | [Matrix Tools](matrix_tools.md) |
| `fft` | Multidimensional fast Fourier transform | [Matrix Tools](matrix_tools.md) |
| `mform` | Reformatting of a matrix or tensor file | [Matrix Tools](matrix_tools.md) |
| `randn` | Matrix of normally distributed random numbers | [Matrix Tools](matrix_tools.md) |
| `isprime` | Primality test of an integer or a Mersenne number | [Prime Number Tools](prime_numbers.md) |
| `factor` | Prime factorization of an integer | [Prime Number Tools](prime_numbers.md) |
| `primes` | Generation of consecutive primes or Mersenne exponents | [Prime Number Tools](prime_numbers.md) |
| `plot` | Interactive line plot of matrix columns | [Line Plots](plot.md) |
| `view` | Interactive molecular viewer | [Viewer](viewer.md) |

`zinq --help` lists the subcommands, and `zinq <subcommand> --help` prints the arguments and options of a subcommand. Most options with a value accept both a short and a long form, e.g. `-b def2-svp` or `--basis def2-svp`, and an unknown option stops the program with an error.

Basis set options accept the same names as the input files. A bare name such as `def2-svp` refers to the built-in library, so the `builtin:` prefix is optional, while a value that contains a path separator or ends with `.g94` is read as a file.
