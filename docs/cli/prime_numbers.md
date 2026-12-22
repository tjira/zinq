# Prime Number Tools

The `isprime`, `factor`, and `primes` subcommands test the primality of an integer, split it into its prime factors, and generate consecutive primes. They correspond to the operations `check`, `factorize`, and `generate` of the `prime_numbers` [input target](../guide/running_zinq.md), and the algorithms are described in [Prime Numbers](../theory/numerical_methods/prime_numbers.md).

## Algorithms

Every subcommand accepts the option `-a`, `--algorithm`, and the algorithm in use is printed in the output.

| Subcommand | Default | Default with `--mersenne` | Accepted Values |
| --- | --- | --- | --- |
| `isprime`, `primes` | `trial-division` | `lucas-lehmer` | `trial-division`, `lucas-lehmer` |
| `factor` | `trial-division` | `trial-division` | `trial-division` |

The Lucas–Lehmer test applies only to Mersenne numbers $2^p-1$ and requires `--mersenne`. Trial division is limited to integers below $2^{64}$, which includes the Mersenne numbers with exponents up to 64.

## Primality Test

The `isprime` subcommand decides whether an integer is prime. With `--mersenne`, the argument is the exponent $p$ of the tested number $2^p-1$.

```bash
zinq isprime 97
zinq isprime 127 --mersenne
```

| Option | Meaning |
| --- | --- |
| `-a`, `--algorithm` | Primality test |
| `--mersenne` | Test $2^p-1$ for the given exponent $p$ |

## Prime Factorization

The `factor` subcommand prints the distinct prime factors of an integer and their multiplicities, which the output file stores in two columns.

```bash
zinq factor 600851475143 -o factors.mat
zinq factor 59 --mersenne
```

| Option | Meaning |
| --- | --- |
| `-a`, `--algorithm` | Factorization algorithm |
| `-o`, `--output` | Output file of the factors and multiplicities |
| `--mersenne` | Factorize $2^p-1$ for the given exponent $p$ |

## Prime Generation

The `primes` subcommand generates the given number of consecutive primes. With `--mersenne`, it generates Mersenne primes, which are printed and written as their exponents.

```bash
zinq primes 1000 -o primes.mat
zinq primes 10 --mersenne
zinq primes 2500000 -s 1000 -l 100000 -o primes.mat -i 1000000
```

| Option | Meaning |
| --- | --- |
| `-a`, `--algorithm` | Primality test |
| `-i`, `--interval` | Number of primes per output file, a single file by default |
| `-l`, `--log-interval` | Primes between printed lines, 1 by default |
| `-o`, `--output` | Output file of the primes |
| `-s`, `--start` | Smallest integer, or smallest exponent with `--mersenne`, considered in the search, 2 by default |
| `--mersenne` | Generate the exponents of Mersenne primes |

With `-i`, every file is written as soon as it is complete, and the range of prime indices is inserted before the file extension, as in `primes_1-1000000.mat`.
