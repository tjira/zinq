# Correlated Methods

The correlated methods start from a Hartree–Fock reference, which is given as a complete `hartree_fock` object inside the target. This example computes the correlation energy of water with [Møller–Plesset perturbation theory](../../theory/electronic_structure/moller_plesset.md), and its ground and first excited singlet states with [configuration interaction](../../theory/electronic_structure/configuration_interaction.md) and [CASSCF](../../theory/electronic_structure/casscf.md), all in the STO-3G basis at the geometry of `example/molecule/water.xyz`.

## Møller–Plesset Perturbation Theory

The `moller_plesset` target adds the perturbation order to the reference.

```json
{
    "zinq" : [
        {
            "moller_plesset" : {
                "hartree_fock" : {
                    "system" : "example/molecule/water.xyz",
                    "basis" : "builtin:sto-3g"
                },
                "order" : 2
            }
        }
    ]
}
```

The Hartree–Fock energy of $-74.96590$ $E_h$ is lowered by the second-order correlation energy of $-0.03895$ $E_h$ to the total energy reported in the line `MP02 TOTAL ENERGY: -75.00485505690853 Eh`. Orders above two are evaluated with the Rayleigh–Schrödinger recursion in the space of determinants, which is exact but limited to small molecules. With `"aux_basis"` set in both the target and its reference, the second-order energy and the reference use density fitting, which is the method of choice for larger systems.

## Configuration Interaction

The `configuration_interaction` target diagonalizes the Hamiltonian in a space of determinants. Singles and doubles (CISD) with two states are requested by

```json
"configuration_interaction" : {
    "hartree_fock" : {
        "system" : "example/molecule/water.xyz",
        "basis" : "builtin:sto-3g"
    },
    "space" : {
        "excitations" : {
            "levels" : [1, 2],
            "spin_penalty" : 2
        }
    },
    "nstate" : 2
}
```

The output reports the size of the determinant space and the energy of each state.

```
CI EXCITATIONS CONSIDERED: [1, 2]
NUMBER OF DETERMINANTS: 141
STATE  0 FINAL CI ENERGY: -75.01952908568713 Eh
STATE  1 FINAL CI ENERGY: -74.56423838733030 Eh
```

A space of determinants with $M_S=0$ contains singlets as well as triplets. The `spin_penalty` of 2 $E_h$ raises every state by $2\langle\hat{S}^2-S(S+1)\rangle$ relative to the target spin, so the lowest roots have the multiplicity of the reference, or the `multiplicity` set in the space. Replacing the space by `{"cas" : {"active_electrons" : 2, "active_orbitals" : 2}}` gives a complete active space CI (CASCI) in the two frontier orbitals, as in `casci.json`.

## CASSCF

The `casscf` target optimizes the orbitals for a state average of the CAS states.

```json
"casscf" : {
    "hartree_fock" : {
        "system" : "example/molecule/water.xyz",
        "basis" : "builtin:sto-3g"
    },
    "active_electrons" : 2,
    "active_orbitals" : 2,
    "spin_penalty" : 2,
    "nstate" : 2
}
```

The output shows the active space with its 4 determinants, the macroiterations with the energy and the largest orbital gradient, and the final energies of the individual states and of their average.

```
CASSCF SPACE: CAS(2, 2)
STATE  0 FINAL CASSCF ENERGY: -74.95957388060920 Eh
STATE  1 FINAL CASSCF ENERGY: -74.52763229872697 Eh
STATE-AVERAGED FINAL CASSCF ENERGY: -74.74360308966808 Eh
```

The states are averaged with equal weights unless `"weights"` gives one weight per state. Because the orbitals are a compromise for both states, the ground state lies above the Hartree–Fock energy in this minimal active space, while the excitation energy is described in a balanced way.

By default the active space consists of the highest occupied and lowest virtual Hartree–Fock orbitals, which need not be the orbitals of chemical interest. The key `"active_indices" : [7, 9]` instead places the Hartree–Fock orbitals 7 and 9, counted from one in order of energy as in the cube files, into the active space, for example the $\pi$ and $\pi^*$ orbitals of formaldehyde, whose HOMO 8 is the in-plane oxygen lone pair. The selection must contain one occupied orbital for every two active electrons and virtual orbitals otherwise, so that the remaining occupied orbitals form the core and the Hartree–Fock determinant lies in the active space. The selection only sets the starting orbitals, which CASSCF then optimizes as usual, and it applies only to the Hartree–Fock start, not to the orbitals projected from a previous geometry during optimizations or dynamics. Inspecting the orbitals in the [molecular viewer](../../guide/molecular_viewer.md) after writing them as cube files is the simplest way to choose the indices.

## Derivatives

Every correlated target accepts the derivative keys of the [input reference](../../guide/running_zinq.md#derivatives-optimization-and-frequencies). The inputs `configuration-interaction.json`, `casci.json`, and `casscf.json` in the repository add analytic gradients, seminumerical Hessians and frequencies, a geometry optimization of the ground state, and the nonadiabatic coupling vector between the two states.

```json
"gradient" : {"analytic" : {}},
"nacv" : {"numeric" : {}}
```

The coupling vector is printed per atom and direction in units of $a_0^{-1}$, and it is the quantity that drives the [nonadiabatic dynamics](ab_initio_nonadiabatic_dynamics.md) on these surfaces.
