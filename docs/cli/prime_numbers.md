# Prime Number Tools

The `isprime`, `factor`, and `primes` subcommands test the primality of an integer, split it into its prime factors, and generate consecutive primes. They correspond to the operations `check`, `factorize`, and `generate` of the `prime_numbers` [input target](../guide/running_zinq.md). The algorithms are described in [Prime Numbers](../theory/numerical_methods/prime_numbers.md).

## Algorithms

Every subcommand accepts the option `-a`, `--algorithm`, and the algorithm in use is printed in the output.

| Subcommand | Default | Default with `--mersenne` | Accepted Values |
| --- | --- | --- | --- |
| `isprime`, `primes` | `miller-rabin` | `lucas-lehmer` | `miller-rabin`, `trial-division`, `lucas-lehmer` |
| `factor` | `trial-division` | `trial-division` | `trial-division` |

The Lucas–Lehmer test applies only to Mersenne numbers $2^p-1$ and requires `--mersenne`.

The integers can be arbitrarily large. Trial division is practical for large integers only if all prime factors except the largest are small. Above $3.2\times10^{23}$, the Miller–Rabin test uses 40 additional random bases and can only report probable primes. The number and the seed of the random bases can be changed only in the [input file](../guide/running_zinq.md).

## Primality Test

The `isprime` subcommand decides whether an integer is prime. With `--mersenne`, the argument is the exponent $p$ of the tested number $2^p-1$.

```bash
zinq isprime 97
zinq isprime 127 --mersenne
zinq isprime 170141183460469231731687303715884105727
```

| Option | Meaning |
| --- | --- |
| `-a`, `--algorithm` | Primality test |
| `--mersenne` | Test $2^p-1$ for the given exponent $p$ |

## Prime Factorization

The `factor` subcommand prints the distinct prime factors of an integer and their multiplicities as soon as they are found. The output file stores them in two columns.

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

The `primes` subcommand generates the given number of consecutive primes. With `--mersenne`, it generates Mersenne primes, which are printed and written as their exponents. With `--twin`, it generates twin primes, where every pair $(p,p+2)$ is counted once and represented by its smaller member $p$. The two flags cannot be combined.

```bash
zinq primes 1000 -o primes.mat
zinq primes 10 --mersenne
zinq primes 10 --twin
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
| `--twin` | Generate the smaller members of twin prime pairs |

With `-i`, every file is written as soon as it is complete, and the range of prime indices is inserted before the file extension, as in `primes_1-1000000.mat`.
