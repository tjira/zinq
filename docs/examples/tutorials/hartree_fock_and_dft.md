# Hartree–Fock and DFT Energies

This example computes the ground state of water with [Hartree–Fock](../../theory/electronic_structure/hartree_fock.md) and [Kohn–Sham DFT](../../theory/electronic_structure/density_functional_theory.md), together with atomic charges and bond orders from [population analysis](../../theory/molecular_properties/population_analysis.md). All input files of the examples are in the `example/input` directory of the repository and are run from the repository root, since the paths to the molecules are relative to it.

## Hartree–Fock

The simplest calculation needs only a molecule and a basis set and is equivalent to `zinq hf example/molecule/water.xyz`, while the four population keys of the input below add the analyses that the command-line tool does not print.

```json
{
    "zinq" : [
        {
            "hartree_fock" : {
                "system" : "example/molecule/water.xyz",
                "basis" : "builtin:sto-3g",
                "mulliken" : true,
                "lowdin" : true,
                "mayer" : true,
                "wiberg" : true
            }
        }
    ]
}
```

The output first lists the geometry and the number of basis functions and occupied orbitals, followed by the SCF iterations. Each line shows the total energy, its change, and the root-mean-square change of the density matrix, and from the third iteration the DIIS extrapolation accelerates the convergence.

```
SELF CONSISTENT FIELD
ITER    TOTAL ENERGY (Eh) |DE| (Eh)   RMS(DP)      TIME
   1   -77.20875701407189   0.000e0  2.891e-1    23.6us
   2   -74.93022335013892   2.279e0  6.983e-2    17.2us
   3   -74.96525653199527  3.503e-2  6.648e-3      14us DIIS
   ...
   8   -74.96590121729719 6.338e-12 2.862e-10    15.7us DIIS

FINAL HARTREE-FOCK ENERGY: -74.96590121729717 Eh
```

The population analyses follow the energy. Mulliken and Löwdin charges differ because they partition the overlap density differently, while the Mayer and Wiberg bond orders both show two O–H single bonds and no H–H bond.

```
HARTREE-FOCK MULLIKEN POPULATION ANALYSIS
   O    -0.33052988478519
   H     0.16526526080737
   H     0.16526462397782

HARTREE-FOCK MAYER BOND ORDERS
 O1  -  H2      0.96418560214093
 O1  -  H3      0.96418581263213
 H2  -  H3      0.00850179142934
```

## Open Shells

Open-shell molecules are treated with generalized spin orbitals, which are enabled by `"generalized" : true` and required whenever the multiplicity is larger than one. The doublet of the water cation, for instance, is obtained by adding

```json
"charge" : 1,
"multiplicity" : 2,
"generalized" : true
```

Kohn–Sham DFT is available only for closed shells, because the generalized formalism would require a noncollinear exchange–correlation functional.

## Kohn–Sham DFT

A `dft` object turns the calculation into Kohn–Sham DFT with a functional from Libxc. The input `density-functional-theory.json` uses the B3LYP hybrid functional.

```json
"dft" : {
    "exchange_correlation" : "hyb_gga_xc_b3lyp",
    "grid" : {"radial" : 50, "angular" : 302}
}
```

The SCF proceeds as for Hartree–Fock, with the exchange–correlation energy integrated numerically on the molecular grid, and the output ends with the line `FINAL DFT ENERGY (B3LYP)`. Pure functionals are given as separate parts, for example `"exchange" : "gga_x_pbe"` and `"correlation" : "gga_c_pbe"`.

## Larger Systems

Three keys reduce the cost of large calculations without changing the method. `"aux_basis" : "builtin:def2-universal-jkfit"` approximates the Coulomb and exchange matrices with density fitting, `"integral_direct" : {}` recomputes the integrals in every iteration instead of storing them, and `"cosx" : {}` evaluates the exchange matrix on a numerical grid. The number of threads is set with `"nthreads"`.

## Orbitals and Densities

The orbitals and the electron density are written as Gaussian cube files for the [molecular viewer](../../guide/molecular_viewer.md) by

```json
"write" : {
    "cube" : {
        "density" : "density.cube",
        "orbitals" : {"path" : "orbitals.cube", "indices" : [5, 6]}
    }
}
```

where orbitals 5 and 6 are the HOMO and LUMO of water. The file is opened with `zinq view orbitals.cube`, and the isosurfaces are switched with `[` and `]`.
