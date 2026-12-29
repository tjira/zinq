# Nonadiabatic Dynamics on Model Potentials

This example compares the three trajectory methods for nonadiabatic dynamics on Tully's simple avoided crossing. This is a one-dimensional model with two states, whose exact solution is available from [wavepacket propagation](wavepacket_dynamics_and_spectra.md). The methods are described in [Ehrenfest dynamics](../../theory/dynamics/ehrenfest_dynamics.md), [fewest switches surface hopping](../../theory/dynamics/fewest_switches_surface_hopping.md), and [Landau–Zener surface hopping](../../theory/dynamics/landau_zener_surface_hopping.md).

## Model

The diabatic potential of the `tully_1` model is

$$
V_{11}(x)=\text{sgn}(x)A\left(1-e^{-B|x|}\right),\quad V_{22}=-V_{11},\quad V_{12}=Ce^{-Dx^2}
$$

with $A=0.01$, $B=1.6$, $C=0.005$, and $D=1$. At $x=0$, the gap between the two adiabatic surfaces shrinks to $2C$, and the coupling between them is strong. The `potential_plot` target writes both representations on a grid, as in `potential_plot_tully-1.json`.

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
    1000     0.056040    -0.009650     0.046390 [   -2.4919] [   14.9359] [   0.9990,    0.0010]
    1500     0.048745    -0.002355     0.046390 [    1.1057] [   13.8757] [   0.6440,    0.3560]
    2000     0.050149    -0.003758     0.046390 [    4.6072] [   14.0592] [   0.6880,    0.3120]
    3000     0.050170    -0.003780     0.046390 [   11.6383] [   14.0626] [   0.6890,    0.3110]
```

The population columns show the fraction of trajectories in each state. A hop changes these fractions, and the momentum is rescaled to conserve the total energy. The file `POP_FS.mat` holds the fractions at every step, with the time in the first column. It is plotted by [`zinq plot POP_FS.mat`](../../cli/plot.md).

## Comparison of the Methods

The inputs `landau-zener_tully-1.json` and `ehrenfest_tully-1.json` replace the `nonadiabatic` block by `{"surface_hopping" : {"landau_zener" : {}}}` and `{"ehrenfest" : {"coupling" : {"hst" : {}}}}`. The final populations of the upper state after 3000 steps are compared below with the exact result of the input `quantum_dynamics_tully-1_real.json`.

| Method | Upper State Population |
| --- | --- |
| Exact wavepacket | 0.323 |
| Fewest switches surface hopping | 0.311 |
| Ehrenfest dynamics | 0.334 |
| Landau–Zener surface hopping | 0.477 |

With 1000 trajectories, the surface hopping populations have a statistical error of about 0.015. Within this error, fewest switches surface hopping agrees with the exact result, and Ehrenfest dynamics is close to it as well. This works because the two parts of the wavepacket move with nearly equal momenta after a single passage. The Landau–Zener formula assumes that the diabatic energies vary linearly and that the coupling is constant. This describes the crossing poorly at the given momentum.

In other models, such as the extended coupling of `tully_3`, the two parts of the wavepacket separate. The averaged force of Ehrenfest dynamics then fails, while surface hopping keeps the two parts apart. Decoherence corrections are switched on by `"alpha" : 0.1` in the `fewest_switches` object.

## Custom Potentials

The input `fewest-switches_custom.json` defines the same potential through a matrix of expressions in the coordinate `r1`, but its trajectories start on the upper adiabatic state. In this way, any analytic potential can be used without changing the code.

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

The expressions are differentiated numerically, so all coupling schemes, including `nacv`, are available as well.
