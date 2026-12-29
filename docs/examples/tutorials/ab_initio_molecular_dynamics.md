# Ab Initio Molecular Dynamics

This example simulates the motion of a water molecule with classical trajectories. The forces are the analytic gradients of the Hartree–Fock ground state, computed at every step. The method is described in [classical molecular dynamics](../../theory/dynamics/classical_molecular_dynamics.md).

## Input

The input `molecular_dynamics_hartree-fock.json` starts ten trajectories. Their initial conditions are drawn from the Wigner distribution of the harmonic ground state. Each trajectory runs for 100 steps of 10 atomic units of time (about 0.24 fs).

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

Before the propagation, Zinq computes the Hessian at the geometry of the `system` file, which should therefore be a minimum. The Hessian comes from finite differences of analytic gradients, or of energies for DFT. Zinq then draws the positions and momenta of every normal mode from the Wigner distribution of its vibrational ground state. Each sample starts with the zero-point energy on average, without overall translation or rotation.

A thermal ensemble is obtained by adding `"temperature"` to the `wigner` object. Alternatively, `{"maxwell_boltzmann" : {"temperature" : 300}}` starts all trajectories at the reference geometry with random thermal momenta.

## Output

During the propagation, every printed line holds averages over the ensemble. They are the kinetic, potential, and total energy and the first coordinates of the positions and momenta.

```
    ITER    EKIN (Eh)    EPOT (Eh)    ETOT (Eh)
       0     0.008438   -74.949487   -74.941050
       1     0.008853   -74.949913   -74.941059
       2     0.009734   -74.950807   -74.941073
```

Kinetic and potential energy are exchanged along the vibration, while the average total energy fluctuates by about $10^{-4}$ $E_h$. This is the error of the velocity Verlet integrator with this time step. It stays bounded and decreases quadratically with a smaller step.

The `stream` key writes one XYZ trajectory per initial condition, from `trajectory_01.xyz` to `trajectory_10.xyz`, with the time in the comment line of every frame. They are played back with `zinq view trajectory_01.xyz`. The `write` key stores ensemble averages over time, for example `"write" : {"kinetic_energy" : "ekin.mat", "temperature" : "temp.mat"}`.

## Thermostats

Without a thermostat, the total energy is conserved. A thermostat instead couples the trajectories to a heat bath. The Berendsen thermostat rescales the velocities,

```json
"thermostat" : {"berendsen" : {"temperature" : 300, "tau" : 100}}
```

where `tau` is the relaxation time in atomic units. The Langevin thermostat adds a friction `gamma` and a matching random force. Up to the error of the finite time step, it samples the correct thermal (canonical) distribution,

```json
"thermostat" : {"langevin" : {"temperature" : 300, "gamma" : 0.001}}
```

where `gamma` is given in inverse atomic units of time.
