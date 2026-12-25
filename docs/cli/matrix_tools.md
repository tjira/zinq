# Matrix Tools

The `eig`, `mm`, `fft`, `mform`, and `randn` subcommands perform dense linear algebra and Fourier transforms on matrices and tensors stored in text files. They are convenient for preparing and inspecting the files that Zinq reads and writes, and they serve as simple benchmarks of the underlying OpenBLAS and Fourier transform routines.

## Precision

All matrix tools compute in double precision by default. The option `-p f32`, `--precision f32` switches the storage, the OpenBLAS and LAPACK routines, and the Fourier transform to single precision, which halves the memory and makes large matrix products roughly twice as fast, at a relative resolution of about $10^{-7}$ instead of $10^{-16}$. Files are written in the same format for both precisions, so single-precision results simply carry fewer significant digits.

## File Format

Matrices and tensors are stored as plain text. The first line holds the dimensions, and the elements follow in row-major order, separated by any whitespace, so a $2\times3$ matrix is written as

```
2 3
1.0 2.0 3.0
4.0 5.0 6.0
```

A tensor of rank three or higher lists all of its dimensions in the header, with the last index running fastest. Complex data store the real and imaginary parts of every element as consecutive numbers, so a complex $n\times m$ matrix contains $2nm$ numbers.

## Eigendecomposition

The `eig` subcommand diagonalizes a real symmetric matrix, $\mathbf{A}=\mathbf{C}\boldsymbol{\lambda}\mathbf{C}^T$, with the eigenvalues in ascending order and the eigenvectors in the columns of $\mathbf{C}$. A matrix that is not symmetric is rejected, apart from rounding differences of its opposite elements.

```bash
zinq eig A.mat -e eigenvalues.mat -v eigenvectors.mat
zinq eig 500 --random --print
```

| Option | Meaning |
| --- | --- |
| `-e`, `--eigenvalues` | Output file of the eigenvalues |
| `-v`, `--eigenvectors` | Output file of the eigenvectors |
| `-n`, `--nthreads` | Number of threads, `OMP_NUM_THREADS` or 1 by default |
| `-p`, `--precision` | Floating-point precision `f32` or `f64`, `f64` by default |
| `--random` | Diagonalize a random symmetric matrix of the given dimension instead of a file |
| `--print` | Print the eigenvalues and eigenvectors |

## Matrix Multiplication

The `mm` subcommand computes $\mathbf{C}=\alpha\,\text{op}(\mathbf{A})\,\text{op}(\mathbf{B})$, where $\text{op}$ is the identity or the transpose.

```bash
zinq mm A.mat B.mat -o C.mat --trans-a
zinq mm 1000 2000 500 --random
```

With `--random`, the arguments are the dimensions $m$, $k$, and $n$ of the product of an $m\times k$ and a $k\times n$ random matrix, where $k$ and $n$ default to $m$.

| Option | Meaning |
| --- | --- |
| `-o`, `--output` | Output file of the product |
| `-a`, `--alpha` | Scalar factor $\alpha$, 1 by default |
| `-n`, `--nthreads` | Number of threads, `OMP_NUM_THREADS` or 1 by default |
| `-p`, `--precision` | Floating-point precision `f32` or `f64`, `f64` by default |
| `--trans-a`, `--trans-b` | Transpose the first or second matrix |
| `--random` | Multiply random matrices of the given shape |
| `--print` | Print the product |

## Fourier Transform

The `fft` subcommand computes the multidimensional discrete Fourier transform of a tensor whose dimensions are all powers of two,

$$
\tilde{A}_{k_1\dots k_d}=\sum_{n_1\dots n_d}A_{n_1\dots n_d}\exp\left(-2\pi i\sum_j\frac{k_jn_j}{N_j}\right)
$$

and its inverse, which uses the positive sign in the exponent and the factor $1/\prod_jN_j$, so that a forward transform followed by an inverse one restores the original tensor.

```bash
zinq fft signal.mat --complex -o spectrum.mat
zinq fft 256 256 --random --print
```

| Option | Meaning |
| --- | --- |
| `-o`, `--output` | Output file of the complex result |
| `-s`, `--seed` | Seed of the random tensor, 0 by default |
| `-p`, `--precision` | Floating-point precision `f32` or `f64`, `f64` by default |
| `--complex` | Read the input as complex data |
| `--inverse` | Compute the inverse transform |
| `--random` | Transform a random tensor of the given shape, with up to five dimensions |
| `--print` | Print the result |

## Formatting and Random Matrices

The `mform` subcommand reads a matrix or tensor file and writes it back in the standardized format with aligned columns, which also checks that the number of elements matches the header. It accepts `-o`, `--output`, `-p`, `--precision`, `--complex`, and `--print`.

```bash
zinq mform raw.mat -o formatted.mat
```

The `randn` subcommand generates an $m\times n$ matrix of independent standard normal numbers, which `--symmetric` symmetrizes, with the seed `-s`, `--seed`, the output file `-o`, `--output`, the precision `-p`, `--precision`, and `--print`.

```bash
zinq randn 100 100 --symmetric -o A.mat
```
