# Running Zinq

Calculations are described in JSON input files and started by passing the files to the executable. Common tasks can also be run without an input file through the [command-line tools](../cli/overview.md).

```bash
zinq input.json
```

Without arguments, Zinq reads `input.json` from the current directory. Several input files are processed in the order given, and all relative paths inside an input file are resolved against the current working directory, not against the location of the input file.

## Input Structure

An input file is a JSON object with a single key `zinq` holding a list of targets. The targets run sequentially, and each target is an object with exactly one key that selects the task.

```json
{
    "zinq" : [
        {
            "hartree_fock" : {
                "system" : "water.xyz",
                "basis" : "builtin:sto-3g"
            }
        }
    ]
}
```

| Target | Task |
| --- | --- |
| `hartree_fock` | Hartree–Fock or Kohn–Sham DFT energy and properties |
| `moller_plesset` | Møller–Plesset perturbation theory on a Hartree–Fock reference |
| `configuration_interaction` | Truncated or complete active space configuration interaction |
| `casscf` | State-averaged complete active space self-consistent field |
| `molecular_integrals` | One- and two-electron integrals over Gaussian basis functions |
| `classical_dynamics` | Classical, Ehrenfest, and surface hopping trajectories |
| `quantum_dynamics` | Split-operator wavepacket propagation on a grid |
| `potential_plot` | Diabatic or adiabatic potential energy surfaces on a grid |
| `line_plot` | [Window or image with line plots](../cli/plot.md#json-input) of matrix columns |
| `tensor` | Random matrices, eigendecomposition, multiplication, and formatting |
| `fourier_transform` | Multidimensional fast Fourier transform |
| `prime_numbers` | Primality tests, prime factorization, and generation of primes |

Keys that are omitted take their default values, and unknown keys are rejected. Before a target runs, its complete set of options, including all defaults, is printed to the output, which is the most reliable reference for the available keys. Options that select one of several alternatives, such as `{"optimize" : {"bfgs" : {}}}`, are written as an object with a single key, and an empty object accepts all defaults of that alternative.

## Precision

The `tensor` and `fourier_transform` targets accept the key `precision`, which selects the floating-point type of the computation as `f64`, the default, or `f32`, the single precision that halves the memory at a relative resolution of about $10^{-7}$. The `prime_numbers` target works with exact integers, and all other targets always compute in double precision.

```json
{"tensor" : {"precision" : "f32", "operation" : {"eig" : {"matrix" : {"file" : "A.mat"}}}}}
```

## Units

Zinq works in atomic units ($\hbar=m_e=e=a_0=1$, energies in hartree, times in $\hbar/E_h\approx0.0242$ fs). The exceptions are molecular geometries, which are read and written in ångström, temperatures in kelvin, pressures in pascal, and vibrational frequencies in cm⁻¹. Masses of model systems are given in electron masses, while ab initio dynamics uses the isotopic masses of the most abundant isotopes.

## Threads

The key `nthreads` of the electronic structure, molecular integral, and tensor targets and the key `threads` of the partial wave summation set the number of threads of a target. A target without this key uses the first value of the environment variable `OMP_NUM_THREADS`, or a single thread when the variable is not set, and this default is printed at the start of every run. On Linux, the integrals and the linear algebra share one OpenMP thread pool, which is capped by `OMP_THREAD_LIMIT` and placed on cores according to variables such as `OMP_PROC_BIND` and `OMP_PLACES`, while the partial waves run on separate threads that only take their default from `OMP_NUM_THREADS`. On Windows and macOS, the threads accelerate the linear algebra and the partial waves, and the integrals are computed serially.

## Molecules and Basis Sets

Molecular geometries are read from `.xyz` files, whose first line holds the number of atoms, the second line a comment, and every following line an element symbol and three Cartesian coordinates in ångström. Instead of a path, the `system` key also accepts the atoms directly as an array of objects with the element symbol and the Cartesian coordinates in ångström, which makes the input self-contained.

```json
"system" : [
    {"element" : "O", "coordinates" : [0.0, 0.0, 0.1173]},
    {"element" : "H", "coordinates" : [0.0, 0.7572, -0.4692]},
    {"element" : "H", "coordinates" : [0.0, -0.7572, -0.4692]}
]
```

The total charge and the spin multiplicity $2S+1$ are set by the `charge` and `multiplicity` keys.

The `basis` key accepts either the path to a basis set file in Gaussian 94 format or the name of a built-in basis set prefixed with `builtin:`. Built-in names are case-insensitive, and `+` and `*` may be written as `p` and `s`, so `builtin:6-31+G*` and `builtin:6-31pgs` are equivalent. Shells with $l\geq2$ always use the $2l+1$ spherical functions, so 6-31G* has five d functions per shell, and its energies differ from programs that use the six Cartesian ones by default, such as Gaussian. The built-in library contains the following sets.

| Family | Basis Sets |
| --- | --- |
| Pople | STO-2G to STO-6G, 3-21G, 6-21G, 6-31G and 6-311G with `+`, `++`, `*`, and `**` |
| Dunning | cc-pVXZ and aug-cc-pVXZ for X = D, T, Q, 5 |
| Karlsruhe | def2-SVP, def2-SVPD, def2-TZVP, def2-TZVPD, def2-TZVPP, def2-TZVPPD, def2-QZVP, def2-QZVPD, def2-QZVPP, def2-QZVPPD |
| Auxiliary | `-rifit` sets matching the Dunning and Karlsruhe families, def2-universal-JKFIT |

## Electronic Structure Options

The `hartree_fock` target holds the molecule and the reference calculation. Correlated methods contain a complete `hartree_fock` object for their reference and add their own keys.

| Key | Default | Meaning |
| --- | --- | --- |
| `system` | required | Path to the `.xyz` geometry or an array of atoms with `element` and `coordinates` in Å |
| `basis` | required | Orbital basis set |
| `aux_basis` | none | Auxiliary basis set that enables density fitting (RI) |
| `charge`, `multiplicity` | 0, 1 | Total charge and spin multiplicity |
| `generalized` | none | `{"fix_spin" : true}` uses generalized spin orbitals instead of the restricted closed-shell formalism, `fix_spin` keeps the numbers of alpha and beta electrons given by `multiplicity`, otherwise the lowest spin orbitals are filled |
| `guess` | `"sad"` | Initial density, `"sad"` (superposition of atomic densities) or `"core"` |
| `iterations`, `threshold` | 100, 1e-8 | Maximum SCF iterations and convergence threshold |
| `diis` | 8 | Size of the DIIS subspace, `null` disables extrapolation |
| `integral_direct` | none | `{"screening" : 1e-12}` builds the Fock matrix directly from integrals, with the screening lowered to at most 1e-3 of `threshold` |
| `cosx` | none | Chain-of-spheres exchange with `{"grid" : {"radial" : 50, "angular" : 110}}` |
| `dft` | none | Kohn–Sham DFT, see below |
| `nthreads` | `OMP_NUM_THREADS` or 1 | Number of threads |
| `mulliken`, `lowdin`, `mayer`, `wiberg` | `false` | Population analyses and bond orders |
| `response` | defaults | Iterations, threshold, and DIIS size of the coupled-perturbed equations |

The `dft` object names the functional through the Libxc identifiers, either as a combined `exchange_correlation` functional such as `"hyb_gga_xc_b3lyp"` or as separate `exchange` and `correlation` functionals such as `"gga_x_pbe"` and `"gga_c_pbe"`. The integration grid is set by `{"grid" : {"radial" : 50, "angular" : 302}}`, where the angular value must be one of the Lebedev sizes 50, 74, 110, 302, 590, or 974, as for the `cosx` grid. Kohn–Sham DFT has no analytic gradient, so its `gradient`, including the one of the `bfgs` optimizer, must be `{"numeric" : {}}`. The `integral_direct` key cannot be combined with `aux_basis` and is not available in the reference of the correlated targets.

The method-specific keys of the correlated targets are listed below.

| Target | Key | Default | Meaning |
| --- | --- | --- | --- |
| `moller_plesset` | `order` | 2 | Perturbation order |
| `configuration_interaction` | `space` | singles and doubles | `{"excitations" : {"levels" : [1, 2]}}` or `{"cas" : {"active_electrons" : 2, "active_orbitals" : 2}}` |
| `configuration_interaction` | `nstate` | 1 | Number of roots |
| `configuration_interaction` | `davidson` | none | Davidson solver with `subspace`, `iterations`, `threshold`, and `coupling` |
| `casscf` | `active_electrons`, `active_orbitals` | required | Size of the active space |
| `casscf` | `active_indices` | frontier orbitals | 1-based Hartree–Fock orbitals forming the active space, half as many occupied ones as active electrons, the rest virtual |
| `casscf` | `nstate`, `weights` | 1, equal | Number of averaged states and their weights |
| `casscf` | `multiplicity` | 1 | Spin multiplicity of the CI states |
| `casscf` | `iterations`, `threshold`, `orbital_threshold` | 100, 1e-8, 1e-6 | Macroiteration limit, energy and orbital gradient thresholds |
| `casscf` | `stability` | `true` | Test whether the solution is a minimum and leave saddle points, which can be costly for large active spaces |

Both CI spaces and CASSCF accept `spin_penalty`, the shift $\lambda$ of the [spin penalty](../theory/electronic_structure/configuration_interaction.md) that moves states of the wrong spin up in energy, and the excitation space accepts an explicit `multiplicity`.

## Derivatives, Optimization, and Frequencies

All electronic structure targets share the following keys.

| Key | Values | Meaning |
| --- | --- | --- |
| `gradient` | `{"analytic" : {}}` or `{"numeric" : {"step" : 1e-4}}` | Nuclear gradient |
| `hessian` | `{"seminumeric" : {"step" : 1e-3}}` or `{"numeric" : {"step" : 1e-3}}` | Nuclear Hessian by central differences of analytic gradients (recommended) or of energies (required for DFT) |
| `nacv` | `{"numeric" : {"step" : 1e-4}}` | Nonadiabatic coupling vectors (CI and CASSCF) |
| `optimize` | `{"bfgs" : {}}` or `{"steepest_descent" : {}}` | Geometry optimization |
| `frequency` | `{"temperature" : 298.15, "pressure" : 101325, "symmetry_number" : null}` | Harmonic frequencies and thermochemistry, requires `hessian`, with the symmetry number detected from the geometry when null |

Multistate methods accept a `states` list in `gradient` and `hessian` and a `pairs` list in `nacv` to restrict the derivatives to selected states, which are counted from zero. Numerical and seminumerical derivatives tighten the convergence thresholds of the displaced calculations automatically, which a `threshold` next to `step` overrides, for example `{"numeric" : {"threshold" : 1e-11}}` for a gradient closer to the analytic one. The `bfgs` optimizer accepts `coordinates` (`"internal"` or `"cartesian"`), the initial `hessian` (`"lindh"` or `"identity"`), `trust_radius` (0.3 Bohr), `iterations` (100), the `gradient` method, and a `convergence` object with the limits `gradient_max` (3e-4), `gradient_rms` (1e-4), `step_max` (4e-3), and `step_rms` (2e-3) in atomic units.

## Output Files

Results are always printed to the standard output. Files are produced only on request through a `write` object, whose keys name the quantities and whose values are the file paths. The electronic structure targets write the optimized `geometry`, `gradient`, `hessian`, `nacv`, the SCF `coefficients`, `density`, and `fock` matrices, and Gaussian `cube` files of the electron density and the molecular orbitals.

```json
"write" : {
    "geometry" : "optimized.xyz",
    "cube" : {
        "density" : "density.cube",
        "orbitals" : {"path" : "orbitals.cube", "indices" : [5, 6]}
    }
}
```

Orbital indices in cube files start at one, all orbitals are exported when `indices` is omitted, and `"split" : true` writes one file per orbital. Numerical results are stored in a plain text matrix format, whose first line holds the dimensions and every following line one row of values. Complex matrices store the real and imaginary parts as adjacent columns. Time-dependent quantities and spectra prepend a column with the time or energy grid, so a population file of a two-state model starts as

```
3001 3
    0.00000000000000     1.00000000000000     0.00000000000000
    1.00000000000000     1.00000000000000     0.00000000000000
```

The dynamics targets distinguish `write`, which stores ensemble averages at the end of the run, from `stream`, which writes one file per trajectory as the simulation proceeds. For an ensemble, the trajectory number is inserted before the file extension, so `"position" : "trajectory.xyz"` with ten trajectories produces `trajectory_01.xyz` to `trajectory_10.xyz`. Positions and momenta of molecules are written as XYZ trajectories that the [molecular viewer](molecular_viewer.md) can play back.

## Dynamics Options

The `classical_dynamics` target propagates an ensemble of trajectories on a model or ab initio potential.

| Key | Default | Meaning |
| --- | --- | --- |
| `potential` | required | Model potential or `{"ab_initio" : {...}}` with an electronic structure target |
| `trajectories`, `iterations`, `time_step` | required | Ensemble size, number of steps, and time step |
| `mass` | atomic masses | Masses of the coordinates of a model potential |
| `initial_conditions` | see below | `position`, `momentum`, initial `state`, random `seed`, and `distribution` |
| `adiabatic` | `true` | Propagation in the adiabatic or diabatic representation |
| `nonadiabatic` | none | `{"ehrenfest" : {...}}` or `{"surface_hopping" : {...}}` |
| `thermostat` | none | Not combinable with `nonadiabatic`, `{"berendsen" : {"temperature" : 300, "tau" : 100}}` or `{"langevin" : {"temperature" : 300, "gamma" : 1}}` |
| `log_interval` | 1 | Steps between printed lines |
| `write`, `stream` | none | `position`, `momentum`, `population`, `state_coefficient`, `kinetic_energy`, `potential_energy`, `state_potential_energy`, `total_energy`, `temperature` |

Model potentials require the initial `position`, while ab initio trajectories start from the geometry of the `system` key. The `distribution` samples the initial ensemble from `{"maxwell_boltzmann" : {"temperature" : 298.15}}` or from the harmonic `{"wigner" : {}}` distribution. For a molecule, the Wigner distribution is built from the normal modes of the ab initio Hessian at the reference geometry, optionally computed with a different `method` and at a finite `temperature`. For a model potential, it uses the Gaussian width parameters `gamma` of each coordinate. The `ehrenfest` and `fewest_switches` methods select the time-derivative coupling with `{"coupling" : {"nacv" : {}}}`, `{"hst" : {}}`, or `{"npi" : {}}` and the electronic integrator (`"rk4"` or `"rk1"`) with `nstep` substeps per nuclear step (10 by default), and they stop with an error when the squared norm of the electronic amplitudes deviates from one by more than `norm_tolerance` (0.05 by default, `null` disables the check). On ab initio potentials, only the `nacv` coupling is available. Fewest switches surface hopping adds the decoherence parameter `alpha` (in hartree, typically 0.1) of adiabatic simulations and `reflect_frustrated`, which requires the `nacv` coupling, and Landau–Zener hopping chooses its `multi_state` policy among `"normal"`, `"nearest"`, and `"maxdiff"`.

The model potentials are `harmonic` (force constants `k`), `morse` (`D`, `a`, `r0`), `henon_heiles` (`k`, `l`), the three Tully models `tully_1`, `tully_2`, and `tully_3`, the $E\otimes e$ `jahn_teller` model (`k`, `g`), the linear vibronic coupling model `lvc`, the time-dependent crossing `time_linear` (`a`, `g`), a `file` interpolated multilinearly from a grid, and a `custom` potential given as a matrix of expressions in the coordinates `r1`, `r2`, … and the time `t`.

```json
"custom" : {
    "ndim" : 1,
    "matrix" : [
        ["0.01 * tanh(r1)", "0.005 * exp(-r1^2)"],
        ["0.005 * exp(-r1^2)", "-0.01 * tanh(r1)"]
    ]
}
```

A time-dependent custom potential additionally requires `"time_dependent" : true`.

## Quantum Dynamics Options

The `quantum_dynamics` target propagates a Gaussian wavepacket on a uniform grid.

| Key | Default | Meaning |
| --- | --- | --- |
| `grid` | required | `bounds` per coordinate, `npoint` along every coordinate (a power of two), and `cylindrical` |
| `initial_conditions` | required | `position`, `momentum`, width parameters `gamma`, `state`, and `adiabatic` |
| `potential`, `mass` | required | Model potential and coordinate masses |
| `iterations`, `time_step` | required | Number of steps and time step |
| `adiabatic` | `false` | Representation of the reported populations |
| `imaginary` | none | `{"nstate" : 1, "tolerance" : 1e-3}` relaxes to the lowest eigenstates |
| `absorbing_potential` | none | `bounds` of the interior region, `exponent`, `stop_norm`, and `track_population` |
| `spectrum` | none | Spectrum from the autocorrelation function with zero `padding` and window `threshold` |
| `flux_analysis` | none | `flux_bounds`, energy range `e_min` to `e_max`, `npoint`, `logarithmic`, and `asymptotic_offset`, the potential at the initial position above the asymptote |
| `partial_waves` | none | Partial wave summation up to `max` in increments of `step`, distributed over `threads` threads |
| `rotational_coupling` | `false` | Off-diagonal potential elements treated as Coriolis couplings scaled by $\sqrt{J(J+1)}$ in every partial wave |
| `write` | none | `population`, `position`, `momentum`, `norm`, energies, `acf`, and `wavefunction` |

The initial wavepacket is $\psi(\mathbf{x})\propto\exp(\sum_d[-\frac{\gamma_d}{2}(x_d-x_{0,d})^2+ik_{0,d}(x_d-x_{0,d})])$ on the electronic state `state`. Outside the interior region of the absorbing potential, the potential $-iW$ with $W=\sum_d(e^{\eta\delta_d}-1)$ grows exponentially with the distance $\delta_d$ beyond the bounds, where $\eta$ is the `exponent`. The propagation ends early once the norm falls below `stop_norm`.

## Prime Number Options

The `prime_numbers` target holds a single key `operation`, which selects one of the operations `check`, `factorize`, and `generate`. The algorithms are described in [Prime Numbers](../theory/numerical_methods/prime_numbers.md).

| Operation | Key | Default | Meaning |
| --- | --- | --- | --- |
| `check`, `factorize` | `number` | required | `{"decimal" : "97"}` or `{"mersenne" : 127}` for $2^{127}-1$ |
| `check`, `generate` | `algorithm` | by number | `{"miller_rabin" : {}}`, `{"trial_division" : {}}`, or, for Mersenne numbers, `{"lucas_lehmer" : {}}` |
| `factorize` | `algorithm` | trial division | `{"trial_division" : {}}` |
| `factorize` | `write` | none | `factors`, the prime factors and their multiplicities in two columns |
| `generate` | `count` | required | Number of generated primes |
| `generate` | `sequence` | all primes | `{"all" : {"start" : "2"}}` or `{"mersenne" : {"start" : 2}}`, where the latter starts from an exponent |
| `generate` | `log_interval` | 1 | Primes between printed lines |
| `generate` | `write` | none | `primes`, the path of the output file, and `interval`, the number of primes per file |

An unset `algorithm` selects the Lucas–Lehmer test for Mersenne numbers and the Miller–Rabin test otherwise. The key `fft` of the Lucas–Lehmer test is `true` by default and squares large integers by a fast Fourier transform with proven rounding error bounds, while `false` selects slower big integer arithmetic. The integers can be arbitrarily large, with fast 64-bit arithmetic used below $2^{64}$, and decimal integers are written as strings because many JSON tools round large numbers. Above $3.2\times10^{23}$, the Miller–Rabin test reports probable primes and accepts the keys `rounds`, the number of random bases (40 by default), and `seed`, the seed of these bases, where the default 0 takes a random seed from the system. Trial division is practical for large integers only if all prime factors except the largest are small. Mersenne primes are printed and written as their exponents.

```json
{
    "prime_numbers" : {
        "operation" : {
            "generate" : {
                "count" : 2500000,
                "log_interval" : 100000,
                "write" : {"primes" : "primes.mat", "interval" : 1000000}
            }
        }
    }
}
```

With an `interval`, every file is written as soon as it is complete, and the range of prime indices is inserted before the file extension, so this input produces `primes_1-1000000.mat`, `primes_1000001-2000000.mat`, and `primes_2000001-2500000.mat`. Without it, all primes are written to a single file at the end of the run. When the search for Mersenne primes exceeds the largest exponent $2^{32}-1$, the primes found up to that point are still written before the run stops with an error. The files contain exact integers, which are represented exactly in double precision only up to $2^{53}$.
