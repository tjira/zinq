# Scattering Cross Sections

A single wavepacket contains a range of collision energies, and the [energy-resolved flux analysis](../../theory/quantum_dynamics/split_operator_method.md#energy-resolved-flux) extracts the reaction probability at every energy from one propagation. This example computes the state-resolved transmission probabilities of the Tully model with a single avoided crossing as functions of the collision energy.

## Input

The input `quantum_dynamics_tully-1_cross.json` uses a narrow wavepacket, $\gamma=40$, whose broad momentum distribution covers the energies of interest, absorbing boundaries that remove the transmitted and reflected parts, and a flux analysis at the edges of the interaction region.

```json
{
    "zinq" : [
        {
            "quantum_dynamics" : {
                "grid" : {
                    "bounds" : [[-24, 32]],
                    "npoint" : 1024
                },
                "initial_conditions" : {
                    "position" : [-10],
                    "momentum" : [15],
                    "gamma" : [40],
                    "state" : 0,
                    "adiabatic" : true
                },
                "potential" : {
                    "tully_1" : {}
                },
                "mass" : [2000],
                "iterations" : 1000000,
                "time_step" : 10,
                "adiabatic" : true,
                "log_interval" : 10000,
                "absorbing_potential" : {
                    "bounds" : [[-18, 18]],
                    "exponent" : 0.001,
                    "stop_norm" : 1e-6
                },
                "flux_analysis" : {
                    "flux_bounds" : [[-15, 15]],
                    "e_min" : 0.00025,
                    "e_max" : 0.225,
                    "npoint" : 100,
                    "write" : {
                        "cross_section" : "CROSS_QD.mat"
                    }
                }
            }
        }
    ]
}
```

The absorbing potential acts outside $[-18,18]$ and the flux is measured through the points $x=\pm15$, so the dividing surfaces lie in the asymptotic region but in front of the absorber. The propagation must continue until all of the packet has left the interaction region, which is guaranteed by `stop_norm`. The run ends once the norm falls below $10^{-6}$, here after about 570000 steps, so `iterations` is only an upper limit.

## Output

The file `CROSS_QD.mat` holds the collision energy, measured from the energy of the reactant asymptote, and the probabilities of transmission on the lower and upper adiabatic state, one row per energy between `e_min` and `e_max`. The probabilities are plotted by [`zinq plot CROSS_QD.mat`](../../cli/plot.md).

| Collision Energy ($E_h$) | Lower State | Upper State |
| --- | --- | --- |
| 0.0230 | 0.858 | 0.142 |
| 0.0457 | 0.730 | 0.270 |
| 0.0684 | 0.622 | 0.378 |
| 0.0911 | 0.535 | 0.465 |
| 0.1365 | 0.414 | 0.586 |
| 0.2046 | 0.307 | 0.693 |

Faster passage through the crossing increases the probability of the diabatic transition, which appears as a transfer to the upper adiabatic state, in line with the Landau–Zener picture. The probabilities sum to one wherever the initial packet has enough amplitude. Near the lower edge of the energy range, where the incident amplitude is small, numerical noise is amplified and the probabilities become less accurate. At the central energy of the packet, $k_0^2/(2m)\approx0.056$ $E_h$, the probabilities agree with the populations 0.677 and 0.323 of the real-time propagation in [wavepacket dynamics](wavepacket_dynamics_and_spectra.md).

## Multidimensional Scattering

In more than one dimension, `flux_bounds` encloses a box around the interaction region, and the probability is divided by the transverse density of the initial wavepacket, which turns it into a cross section with the dimension of a length or an area. For reactions with cylindrical symmetry, `"cylindrical" : true` in the grid treats the last coordinate as the radial distance from the collision axis. Integral cross sections of three-dimensional collisions on a radial potential follow from the sum over the total angular momentum $J$. For a one-dimensional radial grid with a flux analysis, `"partial_waves" : {"max" : 40, "write" : {"cross_section" : "SIGMA.mat"}}` evaluates this sum by propagating one wavepacket with the centrifugal barrier of every partial wave, distributed over several threads. When `max` is omitted, the largest $J$ is estimated from the barrier of the potential and the highest energy of the flux analysis. If the off-diagonal elements of the diabatic potential are Coriolis couplings without their $\sqrt{J(J+1)}$ factor, `"rotational_coupling" : true` applies this factor in every partial wave.
