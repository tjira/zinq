# Scattering Cross Sections

A single wavepacket contains a range of collision energies. The [energy-resolved flux analysis](../../theory/quantum_dynamics/split_operator_method.md#energy-resolved-flux) therefore extracts the reaction probability at many energies from one propagation. This example uses the Tully model with a single avoided crossing. It computes the transmission probability into each state as a function of the collision energy.

## Input

The input `quantum_dynamics_tully-1_cross.json` uses a narrow wavepacket with $\gamma=40$. Its broad momentum distribution covers the energies of interest. Absorbing boundaries remove the transmitted and reflected parts, and the flux is measured at the edges of the interaction region.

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

The absorbing potential acts outside $[-18,18]$, and the flux is measured at the points $x=\pm15$. These points must lie outside the interaction region but in front of the absorber. The propagation must continue until the whole packet has left the interaction region. This is ensured by `stop_norm`, which ends the run once the norm falls below $10^{-6}$, here after about 570000 steps. The key `iterations` is only an upper limit.

## Output

The file `CROSS_QD.mat` holds one row per energy between `e_min` and `e_max`. The first column is the collision energy, measured from the potential energy of the separated reactants. The other two are the probabilities of transmission on the lower and upper adiabatic state. They are plotted by [`zinq plot CROSS_QD.mat`](../../cli/plot.md).

| Collision Energy ($E_h$) | Lower State | Upper State |
| --- | --- | --- |
| 0.0230 | 0.858 | 0.142 |
| 0.0457 | 0.730 | 0.270 |
| 0.0684 | 0.622 | 0.378 |
| 0.0911 | 0.535 | 0.465 |
| 0.1365 | 0.414 | 0.586 |
| 0.2046 | 0.307 | 0.693 |

The faster the packet passes the crossing, the more of it is transferred to the upper adiabatic state, as the Landau–Zener picture predicts. The probabilities sum to one wherever the initial packet has enough amplitude. Near the lower edge of the energy range, this amplitude is small. Numerical noise is then amplified, and the probabilities become less accurate.

At the central energy of the packet, $k_0^2/(2m)\approx0.056$ $E_h$, the probabilities agree with the populations 0.677 and 0.323 of the real-time propagation in [wavepacket dynamics](wavepacket_dynamics_and_spectra.md).

## Multidimensional Scattering

In more than one dimension, `flux_bounds` encloses a box around the interaction region. The probability is divided by the density of the initial wavepacket perpendicular to the collision axis. The result is a cross section, which has the dimension of a length or an area. For reactions with cylindrical symmetry, `"cylindrical" : true` in the grid treats the last coordinate as the radial distance from the collision axis.

Collisions in three dimensions on a radial potential are described by a one-dimensional radial grid and a sum over the total angular momentum $J$. The key `"partial_waves" : {"max" : 40, "write" : {"cross_section" : "SIGMA.mat"}}` evaluates this sum. It propagates one wavepacket for every $J$, each with its own centrifugal barrier, and distributes them over several threads. When `max` is omitted, the largest $J$ is estimated from the barrier of the potential and the highest energy of the flux analysis.

The off-diagonal elements of the diabatic potential can be Coriolis couplings given without their $\sqrt{J(J+1)}$ factor. In this case, `"rotational_coupling" : true` applies the factor in every partial wave.
