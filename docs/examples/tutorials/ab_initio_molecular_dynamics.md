# Ab Initio Molecular Dynamics

This example propagates an ensemble of classical trajectories of water on the Hartree–Fock ground-state surface, with forces from analytic gradients evaluated at every step. The method is described in [classical molecular dynamics](../../theory/dynamics/classical_molecular_dynamics.md).

## Input

The input `molecular_dynamics_hartree-fock.json` samples ten initial conditions from the Wigner distribution of the harmonic ground state and propagates each for 100 steps of 10 atomic units of time (about 0.24 fs).

```json
{
    "zinq" : [
        {
            "classical_dynamics" : {
                "initial_conditions" : {
                    "distribution" : {
                        "wigner" : {}
                    }
                },
                "potential" : {
                    "ab_initio" : {
                        "hartree_fock" : {
                            "basis" : "builtin:sto-3g",
                            "system" : "example/molecule/water.xyz",
                            "gradient" : {
                                "analytic" : {}
                            }
                        }
                    }
                },
                "trajectories" : 10,
                "iterations" : 100,
                "time_step" : 10,
                "stream" : {
                    "position" : "trajectory.xyz"
                }
            }
        }
    ]
}
```

The `ab_initio` potential accepts any electronic structure target, and the gradient key of that target decides how the forces are computed. The inputs `molecular_dynamics_moller-plesset.json`, `molecular_dynamics_density-functional-theory.json`, and the CI and CASSCF variants in the repository differ only in this block.

## Initial Conditions

Before the propagation, Zinq computes the Hessian at the geometry of the `system` file, which should therefore be a minimum, from finite differences of analytic gradients, or of energies for DFT, and samples positions and momenta of every normal mode from the Wigner distribution of its vibrational ground state. Each sample starts with the zero-point energy on average, without overall translation or rotation. A thermal ensemble is obtained by adding `"temperature"` to the `wigner` object, or by replacing it with `{"maxwell_boltzmann" : {"temperature" : 300}}`, which samples momenta at the reference geometry.

## Output

During the propagation, every printed line holds the averages over the ensemble of the kinetic, potential, and total energy, and of the first coordinates of the positions and momenta.

```
    ITER    EKIN (Eh)    EPOT (Eh)    ETOT (Eh)
       0     0.008438   -74.949487   -74.941050
       1     0.008853   -74.949913   -74.941059
       2     0.009734   -74.950807   -74.941073
```

Kinetic and potential energy are exchanged along the vibration while the average total energy fluctuates by about $10^{-4}$ $E_h$ over the run, which is the bounded error of velocity Verlet with this time step and decreases quadratically with a smaller step. The `stream` key writes one XYZ trajectory per initial condition, from `trajectory_01.xyz` to `trajectory_10.xyz`, with the time in the comment line of every frame. They are played back with `zinq view trajectory_01.xyz`. Ensemble averages over time are written with the `write` key, for example `"write" : {"kinetic_energy" : "ekin.mat", "temperature" : "temp.mat"}`.

## Thermostats

The microcanonical ensemble conserves energy. A thermostat couples the trajectories to a heat bath, either with the Berendsen velocity rescaling

```json
"thermostat" : {"berendsen" : {"temperature" : 300, "tau" : 100}}
```

with the relaxation time `tau` in atomic units, or with the Langevin equation, which samples the canonical ensemble up to the discretization error through a friction `gamma` and a matching random force,

```json
"thermostat" : {"langevin" : {"temperature" : 300, "gamma" : 0.001}}
```

where `gamma` is given in inverse atomic units of time.
