# Nonadiabatic Dynamics on Model Potentials

This example compares the three trajectory methods for nonadiabatic dynamics on Tully's simple avoided crossing, a one-dimensional two-state model whose exact solution is available from [wavepacket propagation](wavepacket_dynamics_and_spectra.md). The methods are described in [Ehrenfest dynamics](../../theory/dynamics/ehrenfest_dynamics.md), [fewest switches surface hopping](../../theory/dynamics/fewest_switches_surface_hopping.md), and [Landau–Zener surface hopping](../../theory/dynamics/landau_zener_surface_hopping.md).

## Model

The diabatic potential of the `tully_1` model is

$$
V_{11}(x)=\text{sgn}(x)A\left(1-e^{-B|x|}\right),\quad V_{22}=-V_{11},\quad V_{12}=Ce^{-Dx^2}
$$

with $A=0.01$, $B=1.6$, $C=0.005$, and $D=1$. The two adiabatic surfaces approach each other to a gap of $2C$ at $x=0$, where the coupling between them is strong. The `potential_plot` target writes both representations on a grid, as in `potential_plot_tully-1.json`.

## Fewest Switches Surface Hopping

The input `fewest-switches_tully-1.json` starts 1000 trajectories of a particle of mass 2000 at $x=-10$ with momentum 15 on the lower adiabatic state. The positions and momenta are sampled from the Wigner distribution of a Gaussian wavepacket with width parameter $\gamma=2$, and the trajectories are propagated for 3000 steps of one atomic unit of time.

```json
{
    "zinq" : [
        {
            "classical_dynamics" : {
                "initial_conditions" : {
                    "position" : [-10],
                    "momentum" : [15],
                    "distribution" : {
                        "wigner" : {
                            "gamma" : [2]
                        }
                    },
                    "state" : 0
                },
                "potential" : {
                    "tully_1" : {}
                },
                "nonadiabatic" : {
                    "surface_hopping" : {
                        "fewest_switches" : {
                            "coupling" : {
                                "hst" : {}
                            }
                        }
                    }
                },
                "mass" : [2000],
                "trajectories" : 1000,
                "iterations" : 3000,
                "time_step" : 1,
                "adiabatic" : true,
                "log_interval" : 500,
                "write" : {
                    "population" : "POP_FS.mat"
                }
            }
        }
    ]
}
```

The time-derivative coupling is computed from the overlaps of the adiabatic states at consecutive steps (`hst`). The alternatives are the norm-preserving interpolation (`npi`), which is more robust at narrow crossings, and the analytic coupling vector (`nacv`). The log shows how the ensemble passes the crossing near step 1500 and splits between the two states.

```
    ITER    EKIN (Eh)    EPOT (Eh)    ETOT (Eh)     POS (a0)  MOM (hb/a0)                POP (-)
       0     0.056390    -0.010000     0.046390 [   -9.9805] [   14.9807] [   1.0000,    0.0000]
    1000     0.056038    -0.009647     0.046390 [   -2.4919] [   14.9357] [   0.9990,    0.0010]
    1500     0.048486    -0.002095     0.046390 [    1.1059] [   13.8339] [   0.6260,    0.3740]
    2000     0.049828    -0.003437     0.046390 [    4.5967] [   14.0085] [   0.6720,    0.3280]
    3000     0.049830    -0.003440     0.046390 [   11.6008] [   14.0081] [   0.6720,    0.3280]
```

The population columns are the fractions of trajectories on each active state, which a hop changes while the total energy is conserved by rescaling the momentum. The file `POP_FS.mat` holds these fractions at every step, with the time in the first column, and is plotted by [`zinq plot POP_FS.mat`](../../cli/plot.md).

## Comparison of the Methods

The inputs `landau-zener_tully-1.json` and `ehrenfest_tully-1.json` replace the `nonadiabatic` block by `{"surface_hopping" : {"landau_zener" : {}}}` and `{"ehrenfest" : {"coupling" : {"hst" : {}}}}`. The final populations of the upper state after 3000 steps are compared below with the exact result of the input `quantum_dynamics_tully-1_real.json`.

| Method | Upper State Population |
| --- | --- |
| Exact wavepacket | 0.323 |
| Fewest switches surface hopping | 0.328 |
| Ehrenfest dynamics | 0.334 |
| Landau–Zener surface hopping | 0.484 |

Fewest switches surface hopping and Ehrenfest dynamics reproduce the exact transmission, because the two branches of the wavepacket move with nearly equal momenta after a single passage. The Landau–Zener formula assumes linearly varying diabatic energies and a constant coupling, which describes this crossing poorly at the given momentum. In models where the branches separate, such as the extended coupling of `tully_3`, the mean-field force of Ehrenfest dynamics fails, while surface hopping keeps the branches apart. Decoherence corrections are switched on by `"alpha" : 0.1` in the `fewest_switches` object.

## Custom Potentials

The input `fewest-switches_custom.json` defines the same model through a matrix of expressions in the coordinate `r1`, which allows any analytic potential without changing the code.

```json
"potential" : {
    "custom" : {
        "ndim" : 1,
        "matrix" : [
            ["+sgn(r1) * 0.01 * (1.0 - exp(-1.6 * abs(r1)))", "0.005 * exp(-r1^2)"],
            ["0.005 * exp(-r1^2)", "-sgn(r1) * 0.01 * (1.0 - exp(-1.6 * abs(r1)))"]
        ]
    }
}
```

The derivatives of custom potentials are obtained by numerical differentiation of the expressions, so all coupling schemes, including `nacv`, are available as well.
