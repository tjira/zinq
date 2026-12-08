# Electronic Structure Tools

The `hf`, `mp`, and `molint` subcommands run electronic structure tasks on a molecule given as an `.xyz` file, with geometries in ångström and all results in atomic units.

## Hartree–Fock

The `hf` subcommand computes the [Hartree–Fock](../theory/electronic_structure/hartree_fock.md) energy of a molecule.

```bash
zinq hf water.xyz -b cc-pvdz
```

| Option | Default | Meaning |
| --- | --- | --- |
| `-b`, `--basis` | `sto-3g` | Orbital basis set |
| `-a`, `--aux-basis` | none | Auxiliary basis set for density fitting |
| `-c`, `--charge` | 0 | Total charge |
| `-s`, `--multiplicity` | 1 | Spin multiplicity |
| `--direct` | off | Integral-direct Fock builds |
| `--generalized` | off | Generalized spin orbitals |
| `--optimize` | off | BFGS geometry optimization with analytic gradients |

With `--optimize`, the optimized geometry is written next to the input file with the extension `.opt` appended, for example `water.xyz.opt`. The output lists the geometry, the integral timings, the SCF iterations with the energy change and the root-mean-square change of the density matrix, and the final energy.

## Møller–Plesset Perturbation Theory

The `mp` subcommand runs [Møller–Plesset perturbation theory](../theory/electronic_structure/moller_plesset.md) on a Hartree–Fock reference.

```bash
zinq mp water.xyz -b cc-pvdz -a cc-pvdz-rifit
```

It accepts all options of `hf` except `--direct`, because the correlated methods do not support integral-direct references, and adds the perturbation order `-o`, `--order` (default 2). With an auxiliary basis set, both the Hartree–Fock reference and the second-order energy are evaluated with the resolution of the identity.

## Molecular Integrals

The `molint` subcommand computes integrals over the basis functions of a molecule and prints them or writes them to files.

```bash
zinq molint water.xyz --overlap --coulomb --output
```

Each integral is requested by its own flag, and `--print` prints the selected integrals while `--output` writes them to the files in the table, with the derivative files carrying the prefix `d`. The options `-b`, `-a`, `-c`, `-s`, and `--generalized` have the same meaning as for `hf`, and `-n`, `--nthreads` sets the number of threads.

| Flag | Integral | File |
| --- | --- | --- |
| `--overlap` | Overlap $S_{\mu\nu}$ | `S.mat` |
| `--kinetic` | Kinetic energy $T_{\mu\nu}$ | `T.mat` |
| `--nuclear` | Nuclear attraction $V_{\mu\nu}$ | `V.mat` |
| `--hamiltonian` | Core Hamiltonian $H_{\mu\nu}=T_{\mu\nu}+V_{\mu\nu}$ | `H.mat` |
| `--coulomb` | Electron repulsion $(\mu\nu\vert\lambda\sigma)$ | `g.mat` |
| `--coulomb-2c` | Coulomb metric $(P\vert Q)$ of the auxiliary basis | `J.mat` |
| `--coulomb-3c` | Three-center integrals $(\mu\nu\vert P)$ | `I.mat` |
| `--coulomb-ri` | Density fitting tensor | `B.mat` |

Every flag has a counterpart with the suffix `-d1`, such as `--overlap-d1`, which computes the first derivatives with respect to the nuclear coordinates. The auxiliary integrals require `--aux-basis`. Integrals are stored in the [matrix format](matrix_tools.md#file-format), with the two-electron integrals in chemists' notation and the AO indices in the order of the basis set file. A derivative tensor carries the $3N_{\text{atom}}$ nuclear coordinates, ordered as $x$, $y$, and $z$ of the first atom and so on, as its leading index, so the overlap derivative of water in the STO-3G basis has the shape $9\times7\times7$.
