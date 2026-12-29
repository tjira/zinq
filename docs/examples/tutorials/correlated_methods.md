# Correlated Methods

The correlated methods improve on a Hartree–Fock reference, which is given as a complete `hartree_fock` object inside the target. This example computes the correlation energy of water with [Møller–Plesset perturbation theory](../../theory/electronic_structure/moller_plesset.md). It then computes the ground and first excited singlet states with [configuration interaction](../../theory/electronic_structure/configuration_interaction.md) and [CASSCF](../../theory/electronic_structure/casscf.md). All calculations use the STO-3G basis and the geometry of `example/molecule/water.xyz`.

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

The second-order correlation energy of $-0.03895$ $E_h$ lowers the Hartree–Fock energy of $-74.96590$ $E_h$. The total is reported in the line `MP02 TOTAL ENERGY: -75.00485505690853 Eh`. Orders above two are calculated exactly in the space of determinants, which is possible only for small molecules. For larger systems, set `"aux_basis"` in both the target and its reference. Both energies then use density fitting, which is much faster.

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

The determinants describe singlets as well as triplets. The `spin_penalty` of 2 $E_h$ raises every state of the wrong spin by $2\langle\hat{S}^2-S(S+1)\rangle$, where $S$ is the target spin. The lowest states therefore have the multiplicity of the reference, or the `multiplicity` set in the space.

Replacing the space by `{"cas" : {"active_electrons" : 2, "active_orbitals" : 2}}` gives a complete active space CI (CASCI) in the two frontier orbitals, as in `casci.json`.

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

The output shows the active space with its 4 determinants and the macroiterations with the energy and the largest orbital gradient. It ends with the energies of the individual states and of their average.

```
CASSCF SPACE: CAS(2, 2)
STATE  0 FINAL CASSCF ENERGY: -74.95957388060920 Eh
STATE  1 FINAL CASSCF ENERGY: -74.52763229872697 Eh
STATE-AVERAGED FINAL CASSCF ENERGY: -74.74360308966808 Eh
```

The states are averaged with equal weights unless `"weights"` gives one weight per state. The orbitals are a compromise between both states. In this small active space, the ground state therefore lies above the Hartree–Fock energy, but both states are described equally well.

By default, the active space consists of the highest occupied and lowest virtual Hartree–Fock orbitals. These are not always the orbitals of chemical interest. The key `"active_indices" : [7, 9]` selects the Hartree–Fock orbitals 7 and 9 instead, counted from one in order of energy as in the cube files. In formaldehyde, for example, these are the $\pi$ and $\pi^*$ orbitals, while the HOMO 8 is the oxygen lone pair in the molecular plane. The simplest way to choose the indices is to write the orbitals as cube files and look at them in the [molecular viewer](../../guide/molecular_viewer.md).

The selection must contain one occupied orbital for every two active electrons, and the rest must be virtual. It only sets the starting orbitals, which CASSCF then optimizes as usual. It applies only when starting from Hartree–Fock, not to the orbitals taken over from a previous geometry during optimizations or dynamics.

## Derivatives

Every correlated target accepts the derivative keys of the [input reference](../../guide/running_zinq.md#derivatives-optimization-and-frequencies). The inputs `configuration-interaction.json`, `casci.json`, and `casscf.json` in the repository show this. They optimize the geometry of the ground state and compute analytic gradients, seminumerical Hessians, frequencies, and the nonadiabatic coupling vector between the two states.

```json
"gradient" : {"analytic" : {}},
"nacv" : {"numeric" : {}}
```

The coupling vector is printed per atom and direction in units of $a_0^{-1}$. It drives the [nonadiabatic dynamics](ab_initio_nonadiabatic_dynamics.md) on these surfaces.
