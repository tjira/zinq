# Ab Initio Nonadiabatic Dynamics

This example runs [fewest switches surface hopping](../../theory/dynamics/fewest_switches_surface_hopping.md) of water on the two lowest singlet states of a state-averaged [CASSCF](../../theory/electronic_structure/casscf.md) calculation. It combines the [correlated methods](correlated_methods.md) with the [classical dynamics](ab_initio_molecular_dynamics.md) of the previous examples. Energies, gradients, and couplings are computed at every step of every trajectory.

## Input

The input `fewest-switches_casscf.json` starts ten trajectories in the first excited state.

```json
{
    "zinq" : [
        {
            "classical_dynamics" : {
                "initial_conditions" : {
                    "distribution" : {
                        "wigner" : {}
                    },
                    "state" : 1
                },
                "potential" : {
                    "ab_initio" : {
                        "casscf" : {
                            "hartree_fock" : {
                                "basis" : "builtin:sto-3g",
                                "system" : "example/molecule/water.xyz"
                            },
                            "active_electrons" : 2,
                            "active_orbitals" : 2,
                            "spin_penalty" : 2,
                            "nstate" : 2,
                            "gradient" : {
                                "analytic" : {}
                            },
                            "nacv" : {
                                "numeric" : {}
                            }
                        }
                    }
                },
                "nonadiabatic" : {
                    "surface_hopping" : {
                        "fewest_switches" : {
                            "coupling" : {
                                "nacv" : {}
                            }
                        }
                    }
                },
                "trajectories" : 10,
                "iterations" : 100,
                "time_step" : 1,
                "stream" : {
                    "position" : "trajectory.xyz"
                }
            }
        }
    ]
}
```

The electronic structure block must provide everything the dynamics needs. The key `nstate` must cover the active state and every state it can hop to. The key `gradient` provides the forces of the active state. The key `nacv` provides the coupling vectors, from which the time-derivative couplings $\sigma_{jk}=\dot{\mathbf{R}}\cdot\mathbf{d}_{jk}$ follow. Ab initio Ehrenfest and fewest switches dynamics support only this `nacv` coupling.

The potential must be a CASSCF or a CAS configuration interaction with at least two singlet or triplet states. It also needs a positive `spin_penalty`, which keeps states of other spin out of the dynamics.

## Initial Conditions

The Wigner distribution is built from the ground-state Hessian at the geometry of the `system` file. The trajectories therefore start with the vibrations of the ground state, but on the electronic state given by `state`. This corresponds to an instantaneous excitation by a short light pulse.

## Output

The log reports the ensemble averages of the energies, positions, momenta, and state populations at every step.

```
    ITER    EKIN (Eh)    EPOT (Eh)    ETOT (Eh)
       0     0.009808   -74.516747   -74.506939
       1     0.010089   -74.517028   -74.506939
       2     0.010499   -74.517438   -74.506939
```

The potential energy is that of the active state, about 0.43 $E_h$ above the ground state. The kinetic energy grows as the molecule relaxes on the excited surface. No trajectory hops in this short run of 100 atomic units of time, so the final populations are 0 and 1. Hops occur where the coupling is strong, which longer simulations can reach. They then appear in the populations of the log and in the `population` file of the `write` object. The `stream` key writes the geometry of every trajectory to `trajectory_01.xyz` to `trajectory_10.xyz`.

## Other Methods

The same input runs other methods when the `nonadiabatic` block is replaced. [Landau–Zener surface hopping](../../theory/dynamics/landau_zener_surface_hopping.md) is selected by `{"surface_hopping" : {"landau_zener" : {}}}` and needs only the adiabatic energies and no couplings. [Ehrenfest dynamics](../../theory/dynamics/ehrenfest_dynamics.md) is selected by `{"ehrenfest" : {"coupling" : {"nacv" : {}}}}` and moves the nuclei on the average of all states.

For CASCI potentials, replace the `casscf` block with the `configuration_interaction` target of `casci.json`, as in the inputs `fewest-switches_casci.json`, `landau-zener_casci.json`, and `ehrenfest_casci.json`.
