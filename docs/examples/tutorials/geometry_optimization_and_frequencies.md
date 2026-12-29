# Geometry Optimization and Frequencies

This example optimizes the geometry of water at the MP2/STO-3G level and computes its harmonic vibrational frequencies. It then evaluates the thermochemical corrections, treating the molecule as a rigid rotor with harmonic vibrations. The methods are described in [geometry optimization](../../theory/molecular_properties/geometry_optimization.md), [analytic gradients](../../theory/molecular_properties/analytic_gradient.md), and [vibrational frequency analysis](../../theory/molecular_properties/vibrational_frequency_analysis.md).

## Input

The input `moller-plesset.json` combines an optimization, the gradient that drives it, the Hessian at the final geometry, and the frequency analysis.

```json
{
    "zinq" : [
        {
            "moller_plesset" : {
                "hartree_fock" : {
                    "system" : "example/molecule/water.xyz",
                    "basis" : "builtin:sto-3g"
                },
                "optimize" : {
                    "bfgs" : {}
                },
                "gradient" : {
                    "analytic" : {}
                },
                "hessian" : {
                    "seminumeric" : {}
                },
                "frequency" : {}
            }
        }
    ]
}
```

The same keys work for every electronic structure target. The `gradient` inside `optimize` selects the gradient used by the optimizer, analytic by default, while the top-level `gradient` is reported at the final geometry. Kohn–Sham DFT has no analytic gradient and needs `{"numeric" : {}}` in both places and in `hessian`.

## Optimization

The BFGS optimizer works in redundant internal coordinates with the Lindh model Hessian as the initial guess. For water, the three internal coordinates are the two O–H bonds and the H–O–H angle. Each line of the log shows the energy, its change, the root-mean-square and maximum gradient, and the root-mean-square and maximum displacement of the last step, all in atomic units.

```
BFGS OPTIMIZATION ATTEMPT 1
ITER         TOTAL ENERGY      |DE|    RMS(G)    MAX(G)    RMS(D)    MAX(D)
   1   -75.00485505690853   0.000e0  1.708e-2  3.386e-2   0.000e0   0.000e0
   2   -75.00606668308107  1.212e-3  3.617e-3  7.594e-3  1.320e-2  2.739e-2
   3   -75.00613615658590  6.947e-5  1.892e-4  3.203e-4  4.990e-3  1.016e-2
   4   -75.00613633702660  1.804e-7  4.692e-6  8.138e-6  2.296e-4  4.409e-4
```

The starting geometry is the Hartree–Fock minimum. In three steps, the optimizer finds the MP2 minimum. The correlation lengthens the O–H bonds from 0.989 Å to 1.013 Å and closes the bond angle from 100.0° to 97.3°.

The optimization is converged when the gradient and the displacement fall below the limits of the `convergence` object. It also stops when the largest gradient component alone falls below one hundredth of its limit. The optimized geometry is printed and, with `"write" : {"geometry" : "water_opt.xyz"}`, saved to a file. Optimizations in Cartesian coordinates are requested with `"bfgs" : {"coordinates" : "cartesian"}`.

## Frequencies

The Hessian is obtained by finite differences of analytic gradients. With `{"numeric" : {}}`, it uses finite differences of energies, which are much more expensive. The Hessian is transformed to mass-weighted coordinates, and its eigenvalues give the harmonic frequencies. At a stationary point, the six translations and rotations have zero frequency to numerical precision. The remaining three frequencies are the bending and the two stretching modes.

```
MP2 HARMONIC VIBRATIONAL FREQUENCIES (cm^-1)
MODE 01:       -0.0000
...
MODE 06:        0.0001
MODE 07:     2075.4064
MODE 08:     3799.3303
MODE 09:     4058.4801
```

Imaginary frequencies are printed as negative numbers. A negative frequency of a vibrational mode indicates a saddle point instead of a minimum, while small values of the rigid-body modes only reflect the remaining gradient.

## Thermochemistry

The frequency analysis ends with the partition functions of an ideal gas at the temperature and pressure of the `frequency` object, 298.15 K and 101325 Pa by default. For the Hartree–Fock calculation in `hartree-fock.json`, the corrections read

```
HARTREE-FOCK THERMAL CORRECTIONS
E_ZPVE:     0.02437893727257 Eh
E_THRM:     0.02721177194654 Eh
H_CORR:     0.02815595681418 Eh
G_CORR:     0.00664125818831 Eh

HARTREE-FOCK ENTROPIES (cal/(mol K))
S_TRAN:    34.60827313595063
S_ROTA:    10.67257439442878
S_VIBR:     0.00064574255202
S_ELEC:     0.00000000000000
S_TOTL:    45.28149327293147
```

where `E_ZPVE` is the zero-point vibrational energy and `E_THRM` the thermal correction to the energy. `H_CORR` and `G_CORR` are the corrections to the enthalpy and the Gibbs free energy. The final block adds them to the electronic energy.

The rotational entropy depends on the symmetry number, printed as `N_SYMM`. It is detected from the geometry as 2 for water and can be set explicitly by `"frequency" : {"symmetry_number" : 2}`.
