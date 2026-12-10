# Ne²⁺ + H⁺ Collision Cross Sections

This case study computes the integral cross sections for the spin-orbit induced excitation of Ne²⁺ in collisions with H⁺ at collision energies between 5 and 10 $E_h$. The relative motion of the two ions is described by a radial wavepacket on three coupled diabatic potential energy curves, and the state-resolved cross sections follow from the [energy-resolved flux analysis and the partial-wave expansion](../../theory/quantum_dynamics/split_operator_method.md#cross-sections-and-partial-waves). The [scattering tutorial](../tutorials/scattering_cross_sections.md) introduces the same machinery on a one-dimensional model. The calculation is done in steps. The potential is inspected first, then a single test propagation checks the grid, the time step, and the absorbing potential, and only then are the cross sections computed.

## Files

All three files are placed in one directory, from which zinq is run.

- [`U_3S_1D.mat`](files/neon_hydrogen/U_3S_1D.mat){ download } is the diabatic potential matrix of the $^3\Pi$, $^1\Delta$, and $^1\Sigma^+$ states on a radial grid.
- [`input_test.json`](files/neon_hydrogen/input_test.json){ download } propagates a single wavepacket and writes it to a file for inspection.
- [`input_cross.json`](files/neon_hydrogen/input_cross.json){ download } computes the cross sections.

The plots are made with the [scipl](https://github.com/tjira/scipl) package, which is installed by `pip install scipl` and provides the `scipl-plot` command. Its positional arguments have the form `FILE:COLUMNS`, where the first column of the file is the $x$ axis and the comma-separated `COLUMNS` count the remaining columns from zero. The option `-o` saves the plot to a file instead of opening a window, and the text of labels and legends is typeset by LaTeX.

## Step 1: Potential

The first line of `U_3S_1D.mat` gives the number of rows and columns, 2048 and 10. Every following row holds the internuclear distance $r$ in bohr and the nine elements of the symmetric $3\times3$ diabatic matrix $\mathbf{V}(r)$ in hartree, stored row by row in the order $^3\Pi$, $^1\Delta$, and $^1\Sigma^+$. The grid spans $0.1\le r\le20$ bohr, and zinq interpolates the matrix linearly between the points and extrapolates it linearly beyond the last point. The diagonal elements, the columns 0, 4, and 8 of the file in the numbering of scipl, are plotted by

```
scipl-plot U_3S_1D.mat:0,4,8 --xlim 0.8 3.5 --ylim 0.5 3.5 --xlabel 'r (a$_0$)' --ylabel 'V (E$_h$)' --legends 0,1,2 '$^3\Pi$' '$^1\Delta$' '$^1\Sigma^+$'
```

where `--xlim` and `--ylim` set the ranges of the axes, `--xlabel` and `--ylabel` label them, and `--legends` assigns the labels that follow to the listed lines. The curves are dominated by the Coulomb repulsion $2/r$ of the two ions. The $^3\Pi$ curve crosses the $^1\Delta$ curve near $r=1.53$ bohr at about 1.27 $E_h$ and the $^1\Sigma^+$ curve near $r=0.97$ bohr at about 2.19 $E_h$, which are the classical thresholds of the two excitations. The off-diagonal couplings in the columns 1, 2, and 5 reach about $5\cdot10^{-3}$ $E_h$ near $r=1$ bohr, decay to $3\cdot10^{-4}$ $E_h$ at 5 bohr and $3\cdot10^{-5}$ $E_h$ at 10 bohr, and are exactly zero from 15 bohr on. At large distances, the $^1\Delta$ and $^1\Sigma^+$ curves lie 0.116 $E_h$ above the $^3\Pi$ curve. Both crossings are open at the collision energies of this study, and since they lie deep inside the repulsive wall, the grid must resolve the wavepacket there, where it is compressed most.

## Step 2: Test Propagation

Before computing cross sections, a single propagation with $J=0$ checks that the wavepacket is resolved by the grid and the time step and that it is absorbed without reflection. The input `input_test.json` stores the wavefunction at every step.

```json
{
    "zinq": [
        {
            "quantum_dynamics": {
                "grid": {
                    "bounds": [[0.1, 20]],
                    "npoint": 2048
                },
                "initial_conditions": {
                    "position": [12],
                    "momentum": [-140],
                    "gamma": [400],
                    "state": 0
                },
                "potential": {
                    "file": {
                        "ndim": 1,
                        "path": "U_3S_1D.mat"
                    }
                },
                "mass": [1748.99],
                "iterations": 5000,
                "time_step": 0.8,
                "absorbing_potential": {
                    "bounds": [[0.1, 16]],
                    "exponent": 0.1,
                    "stop_norm": 1e-03
                },
                "write" : {
                    "wavefunction" : "WFN.mat"
                }
            }
        }
    ]
}
```

The keys of the input have the following meaning.

| Key | Value | Meaning |
| --- | --- | --- |
| `grid.bounds` | `[[0.1, 20]]` | Radial grid in bohr. The inner edge lies deep in the repulsive wall, where $V\approx75$ $E_h$ is far above every collision energy. |
| `grid.npoint` | `2048` | Number of grid points, a power of two. The spacing $\Delta r=0.0097$ bohr resolves momenta up to $\pi/\Delta r\approx323$. |
| `initial_conditions.position` | `[12]` | Center $r_0$ of the initial Gaussian in bohr, inside the flux surface and away from the absorber. |
| `initial_conditions.momentum` | `[-140]` | Central momentum $k_0$, negative so that the ions approach each other. |
| `initial_conditions.gamma` | `[400]` | Width parameter $\gamma$ of $e^{-\gamma(r-r_0)^2/2}$. A larger $\gamma$ is a narrower packet with a broader range of energies. |
| `initial_conditions.state` | `0` | Initial electronic state, the $^3\Pi$ state that correlates with Ne²⁺($^3P$) + H⁺. |
| `potential.file.ndim` | `1` | Number of coordinates in the potential file. |
| `potential.file.path` | `"U_3S_1D.mat"` | Path to the potential file, relative to the directory in which zinq runs. |
| `mass` | `[1748.99]` | Reduced mass $\mu$ of $^{20}$Ne and $^1$H in electron masses. |
| `iterations` | `5000` | Maximum number of time steps, an upper limit when `stop_norm` is set. |
| `time_step` | `0.8` | Time step $\Delta t$ in atomic units of time. |
| `absorbing_potential.bounds` | `[[0.1, 16]]` | Interior region without absorption. Beyond $r=16$ bohr, the packet is absorbed. |
| `absorbing_potential.exponent` | `0.1` | Steepness $\eta$ of the absorbing potential $W=e^{\eta\delta}-1$ at the distance $\delta$ beyond the bounds. |
| `absorbing_potential.stop_norm` | `1e-03` | The propagation ends once the norm on the grid falls below this value. |
| `write.wavefunction` | `"WFN.mat"` | File for the wavefunction at every time step. |

The run takes less than a second and is started by `zinq input_test.json`. Every line of the output lists the kinetic, potential, and total energy, the mean position and momentum, the populations of the three states, and the norm. The quantities are not renormalized, so they decay together with the norm once the absorption starts.

```
    ITER    EKIN (Eh)    EPOT (Eh)    ETOT (Eh)     POS (a0)  MOM (hb/a0)                           POP (-)   NORM (-)
       0     5.660410     0.166816     5.827226 [   12.0000] [ -140.0000] [   1.0000,    0.0000,    0.0000]    1.000e0
     189     3.142893     2.683451     5.826344 [    1.1876] [    7.8407] [   0.9980,    0.0016,    0.0004]    1.000e0
     299     5.501286     0.325935     5.827221 [    6.8558] [  137.7462] [   0.9956,    0.0035,    0.0009]    1.000e0
     399     4.971318     0.149076     5.120395 [   11.6356] [  125.3725] [   0.9074,    0.0033,    0.0008]   9.115e-1
     669     0.002437     0.000130     0.002566 [    0.0152] [    0.0914] [   0.0010,    0.0000,    0.0000]   9.816e-4
```

The mean position of the packet reaches its minimum of 1.19 bohr after about 190 steps, while its leading edge comes as close as about 0.5 bohr, slightly inside the classical turning point of 0.56 bohr at the mean energy, because the packet also contains higher energies. The packet leaves the interaction region with 0.35 % of the population in the $^1\Delta$ state and 0.09 % in the $^1\Sigma^+$ state, and its absorption starts after about 330 steps. The run ends at step 669, when the norm drops below $10^{-3}$. The initial kinetic energy $k_0^2/(2\mu)+\gamma/(4\mu)=5.66$ $E_h$ consists of the energy of the central momentum and the contribution of the finite width.

## Step 3: Wavefunction

The file `WFN.mat` holds the grid in its first column, followed by the real and imaginary parts of the three states at every time step, six columns per step. The animation of the $^3\Pi$ component is shown by

```
scipl-plot WFN.mat:0,1 -a 6 --xlabel 'r (a$_0$)' --ylabel '$\psi$ (a$_0^{-1/2}$)' --legends 0,1 'Re $\psi_{^3\Pi}$' 'Im $\psi_{^3\Pi}$'
```

where `0,1` select the real and imaginary parts of the first state at the first step, and `-a 6` animates the plot by advancing the selected columns by six, one time step of the three states, per frame. The columns `2,3` and `4,5` show the $^1\Delta$ and $^1\Sigma^+$ components, whose amplitude is much smaller, and the option `-o WFN.gif` saves the animation to a file, with `--fps` setting its frame rate. The packet moves toward small $r$, is compressed and reflected at the wall, and moves out as an oscillating packet. In the animation, the following points should be checked.

- The oscillations of the real and imaginary parts are resolved by several grid points everywhere. The wavelength $2\pi/k_0=0.045$ bohr spans about five grid points here, and at the highest energy of the flux analysis, $k\approx187$, it spans about 3.5 points, which is enough for the Fourier grid but leaves little margin for faster packets.
- The packet does not touch the inner edge of the grid at $r=0.1$ bohr.
- The outgoing packet decays smoothly in the absorbing region beyond $r=16$ bohr and does not send a visible reflected wave back toward small $r$.
- No part of the packet reaches the outer edge of the grid at $r=20$ bohr, where it would reenter at the inner edge through the periodic boundary of the Fourier grid.

## Step 4: Cross Sections

The input `input_cross.json` keeps the grid, the initial conditions, and the absorbing potential of the test, replaces the output of the wavefunction by the flux analysis, and adds the partial-wave summation.

```json
{
    "zinq": [
        {
            "quantum_dynamics": {
                "grid": {
                    "bounds": [[0.1, 20]],
                    "npoint": 2048
                },
                "initial_conditions": {
                    "position": [12],
                    "momentum": [-140],
                    "gamma": [400],
                    "state": 0
                },
                "potential": {
                    "file": {
                        "ndim": 1,
                        "path": "U_3S_1D.mat"
                    }
                },
                "mass": [1748.99],
                "iterations": 5000,
                "time_step": 0.8,
                "absorbing_potential": {
                    "bounds": [[0.1, 16]],
                    "exponent": 0.1,
                    "stop_norm": 1e-03
                },
                "flux_analysis": {
                    "flux_bounds": [[0.1, 14]],
                    "e_min": 5,
                    "e_max": 10,
                    "npoint": 6,
                    "logarithmic": true,
                    "asymptotic_offset": 0.1668
                },
                "partial_waves": {
                    "max": 800,
                    "step": 10,
                    "threads": 8,
                    "write": {
                        "cross_section": "CROSS.mat"
                    }
                }
            }
        }
    ]
}
```

The keys that differ from the test have the following meaning.

| Key | Value | Meaning |
| --- | --- | --- |
| `flux_analysis.flux_bounds` | `[[0.1, 14]]` | Dividing surfaces in bohr. The outgoing flux is measured at $r=14$ bohr, behind the initial packet and in front of the absorber, while the inner surface at the edge of the grid carries no flux. |
| `flux_analysis.e_min`, `e_max` | `5`, `10` | Range of collision energies in hartree, measured from the asymptote of the initial state. |
| `flux_analysis.npoint` | `6` | Number of collision energies. |
| `flux_analysis.logarithmic` | `true` | Spaces the energies logarithmically, which resolves the low energies, where the cross sections change fastest, more densely. |
| `flux_analysis.asymptotic_offset` | `0.1668` | Potential of the initial state at $r_0$ above its asymptote, $V_1(12)-V_1(\infty)$, in hartree, as explained below. |
| `partial_waves.max` | `800` | Largest total angular momentum $J_{\max}$, chosen by the convergence test below. When omitted, zinq estimates a conservative value, here 2340. |
| `partial_waves.step` | `10` | Every tenth $J$ is propagated, and the sum over $J$ is evaluated by the trapezoidal rule. |
| `partial_waves.threads` | `8` | Number of partial waves propagated in parallel. |
| `partial_waves.write.cross_section` | `"CROSS.mat"` | File for the cross sections. |

The `asymptotic_offset` deserves care. The Coulomb repulsion has not decayed at the initial position, so the packet starts with the potential energy $V_1(r_0)$ above the asymptote $V_1(\infty)=0$, which is part of its collision energy. zinq measures the collision energy from $V_1(r_0)$ lowered by the offset, so the offset must equal $V_1(r_0)-V_1(\infty)$ for the energies of the output to be the collision energies of ions at infinite separation, as described in the [theory](../../theory/quantum_dynamics/split_operator_method.md#energy-resolved-flux). Any other value shifts the energy axis by the difference. The value 0.1668 is the potential of the file at $r=12$ bohr, which the packet actually feels and which lies $1.5\cdot10^{-4}$ $E_h$ above the pure Coulomb value $2/12=0.1667$ because the curve is not exactly $2/r$ at this distance. The difference is negligible compared to the collision energies, so 0.1667 changes the cross sections by less than 0.1 %. The offset has to be recomputed whenever $r_0$ or the initial state changes. It must also be read from the potential that zinq actually uses, which matters when $r_0$ lies beyond the last point of the file. zinq continues the curves there along a straight line through the last two points instead of the Coulomb law, so a packet started at $r_0=32$ bohr on this file would feel $V_1\approx0.048$ $E_h$ instead of $2/32=0.0625$ $E_h$. The safest choice is a potential file that covers the whole grid, as here.

The run takes about three seconds on eight cores and is started by `zinq input_cross.json`. For every partial wave, the output lists the height of the centrifugal barrier at $r_0$, the maximum over the energies and the energy integral of the total probability of leaving the $^3\Pi$ state, and the time of the propagation. The partial waves finish in the order in which the threads complete them.

```
PARTIAL-WAVES RUNS FROM J=0 TO J=800 WITH STEP 10 USING 8 THREADS
 INDEX       J   VCENT (Eh)   PEAK P (-) INTEG P (Eh) TIME
000000       0     0.000000     4.645e-3     2.071e-2 365.174ms
...
000010     100     0.020051     6.338e-3     2.359e-2 262.66ms
...
000038     400     0.318438     7.155e-5     1.268e-4 229.981ms
...
000080     800     1.272163     4.216e-8     1.545e-7 166.411ms
```

The peak probability at $J=0$ is close to the sum 0.0044 of the final $^1\Delta$ and $^1\Sigma^+$ populations of the test propagation, which runs at the central energy of the packet near 5.8 $E_h$. The probability grows up to $J\approx100$ and then decays, and its energy integral drops by about two orders of magnitude at $J=400$ and by about five at $J=800$. A small probability does not prove convergence, because every partial wave enters the cross section with the weight $2J+1$, and the probabilities of high $J$ are concentrated at the highest energies, which the energy integral of the log hides. The convergence is therefore judged from the cross sections at `e_max`. Raising `max` from 400 to 800 increases the $^3\Pi\to{}^1\Sigma^+$ cross section at 10 $E_h$ by 9 %, while raising it further to 1200 changes all excitation cross sections by less than 0.1 %.

## Step 5: Results

The file `CROSS.mat` holds the collision energy and the cross sections in bohr² for the three final states, one row per energy.

| Collision Energy ($E_h$) | $^3\Pi\to{}^3\Pi$ | $^3\Pi\to{}^1\Delta$ | $^3\Pi\to{}^1\Sigma^+$ |
| --- | --- | --- | --- |
| 5.000 | 115.2 | 0.02688 | 0.003061 |
| 5.743 | 100.3 | 0.02544 | 0.002703 |
| 6.598 | 87.32 | 0.02385 | 0.002346 |
| 7.579 | 76.01 | 0.02219 | 0.002023 |
| 8.706 | 66.18 | 0.02054 | 0.001757 |
| 10.000 | 57.59 | 0.01928 | 0.001509 |

The excitation cross sections are plotted on a logarithmic scale by

```
scipl-plot CROSS.mat:1,2 --ylog 1 --xlabel 'Collision Energy (E$_h$)' --ylabel 'Cross Section (a$_0^2$)' --legends 0,1 '$^3\Pi\to{}^1\Delta$' '$^3\Pi\to{}^1\Sigma^+$'
```

where `--ylog 1` switches the $y$ axis to a logarithmic scale and `--xlabel` and `--ylabel` label the axes. Both cross sections decrease slowly with the collision energy, and the transition to $^1\Delta$ dominates by an order of magnitude. The first column is not a physical elastic cross section. The probability of remaining in the $^3\Pi$ state is close to one for every partial wave, so every partial wave adds about $\pi(2J+1)/k^2$, and the column is close to $\pi(J_{\max}+1)^2/k^2$ with $k^2=2\mu E$, which grows without bound with $J_{\max}$. This reflects the infinite range of the Coulomb interaction, which deflects the ions at any impact parameter, so the elastic cross section diverges, while the excitation cross sections converge because the couplings act only at short distances. The cross sections are those of the $^3\Pi$ molecular state. The excitation cross section of the Ne²⁺($^3P$) ion is obtained by multiplying them by the statistical weight 2/3 of the $^3\Pi$ state among the triplet states $^3\Sigma^-$ and $^3\Pi$ that correlate with Ne²⁺($^3P$) + H⁺.

## Production Runs and Wider Energy Ranges

The settings above are chosen so that the example runs in seconds, and a production calculation over a wider energy range changes several of them together. The energy window of the packet extends about $\sqrt{9.2\gamma}$ around $k_0$, where the weight $e^{-(k-k_0)^2/\gamma}$ of its momentum distribution falls to $10^{-4}$ of the maximum, so a wider window needs a larger `gamma` and higher energies a larger $|k_0|$. A narrow packet with a broad momentum distribution spreads quickly, and its slowest components return late, so the grid is extended to leave room between the start, the flux surface, and the absorber, and `iterations` is raised so that `stop_norm` ends the run. Higher momenta need a finer grid, with $\pi/\Delta r$ above the largest momentum of interest and at least about three points per wavelength, a shorter time step, whose energy conservation is checked again by the test propagation, and a steeper absorber that removes the fast components before the edge of the grid. More energies resolve the threshold behavior, and $J_{\max}$ grows with `e_max`. When `max` is omitted, zinq follows the potential of the initial state from $r_0$ toward the interaction region up to the classical turning point at $1.1$ `e_max` and takes the most restrictive barrier passed on the way. The purely repulsive curves of this system have no barrier, so the estimate falls back to $J_{\max}\approx k_{\max}r_0$ with $k_{\max}=\sqrt{2\mu\cdot1.1e_{\max}}$, the largest angular momentum for which the ions still come closer than the initial distance. The table compares the example with the production settings that cover 1 to 10 $E_h$ and 10 to 50 $E_h$, which differ from each other only in the grid, the packet, the time step, and the energies. The quenching cross sections from the $^1\Delta$ and $^1\Sigma^+$ states use the same settings with `state` set to 1 or 2, and `step` and `threads` stay at 10 and 8.

| Key | Example | 1 to 10 $E_h$ | 10 to 50 $E_h$ |
| --- | --- | --- | --- |
| `grid.bounds` | `[[0.1, 20]]` | `[[0.1, 40]]` | `[[0.1, 40]]` |
| `grid.npoint` | `2048` | `4096` | `8192` |
| `initial_conditions.position` | `[12]` | `[32]` | `[32]` |
| `initial_conditions.momentum` | `[-140]` | `[-140]` | `[-250]` |
| `initial_conditions.gamma` | `[400]` | `[4000]` | `[8000]` |
| `iterations` | `5000` | `1000000` | `1000000` |
| `time_step` | `0.8` | `0.2` | `0.1` |
| `absorbing_potential.bounds` | `[[0.1, 16]]` | `[[0.1, 34]]` | `[[0.1, 34]]` |
| `absorbing_potential.exponent` | `0.1` | `0.6` | `0.6` |
| `flux_analysis.flux_bounds` | `[[0.1, 14]]` | `[[0.1, 33]]` | `[[0.1, 33]]` |
| `flux_analysis.npoint` | `6` | `100` | `50` |
| `flux_analysis.e_min`, `e_max` | `5`, `10` | `1`, `10` | `10`, `50` |
| `flux_analysis.asymptotic_offset` | `0.1668` | `0.0625` | `0.0625` |
| `partial_waves.max` | `800` | omitted, 6264 | omitted, 14032 |

The two production windows reach collision energies of about 31 and 78 $E_h$, well above `e_max`, and their grids resolve momenta up to 322 and 645, above the momenta 187 and 418 at `e_max`. With the grid extended to 40 bohr, the potential file must also be extended to 40 bohr, for example by the Coulomb tail $2/r$ added to the asymptotic energy of each state, and the offset becomes $2/32=0.0625$ $E_h$ for such a file, for every initial state. The values of `max` in the table are this estimate for the $^3\Pi$ state, printed at the start of the partial-wave log, and they are conservative, since the couplings act only at short distances. The log shows probabilities below $10^{-13}$ for the largest $J$, and after a first run, `max` can be lowered, as long as the cross sections at `e_max` do not change. With the estimated values, the two $^3\Pi$ runs propagate 627 and 1404 partial waves with a total propagation time of about 1.7 and 4.7 hours, or about 12 and 35 minutes on eight evenly loaded threads. Each new setting is validated by its own test propagation and by the checks below before the partial waves are run.

## Checking the Results

The cross sections of this study are small, and errors of the setup can easily be larger than the result. The following checks catch the most common ones.

- **Energy conservation.** The total energy of the test propagation stays constant to about $2\cdot10^{-4}$ relative until the absorption starts. A larger drift means that the time step is too long for the kinetic and potential energies reached at the turning point.
- **Energy window.** zinq evaluates only the energies at which the weight $e^{-(k-k_0)^2/\gamma}$ of the momentum distribution of the packet exceeds $10^{-4}$ of the maximum, here $k_0\pm61$, which corresponds to kinetic energies of about 1.8 to 11.5 $E_h$ at $r_0$ and to collision energies of about 2.0 to 11.7 $E_h$. Energies outside this window are skipped, and energies near its edges are amplified noise. The range from `e_min` to `e_max` should lie well inside, which is achieved by adjusting `momentum` and `gamma`.
- **Unitarity.** For every partial wave, the probabilities of the three final states sum to one, $\sum_fP_J^f(E)=1$. Summing the cross sections over the final states therefore gives $\sum_f\sigma^f(E)=\frac{\pi}{k^2}\sum_{J=0}^{J_{\max}}(2J+1)=\frac{\pi}{k^2}(J_{\max}+1)^2$, where the last sum is exact also for the trapezoidal rule with `step` 10, provided that every partial wave up to $J_{\max}$ enters the flux analysis at every energy. zinq skips the energies at which the kinetic energy at $r_0$ is negative, so the centrifugal barrier $J_{\max}(J_{\max}+1)/(2\mu r_0^2)$ at the initial position must stay below `e_min` lowered by the offset, here 1.27 $E_h$ against 4.83 $E_h$. The ratio $k^2\sum_f\sigma^f/(\pi(J_{\max}+1)^2)$ is the average of the total probability over the partial waves weighted by $2J+1$ and must be one. Here it deviates from one by 0.03 % or less. A larger deviation indicates reflections from the absorber, flux lost through the grid edges, or an energy outside the window of the packet.
- **Convergence.** Each of the grid spacing, the time step, the absorber parameters, `step`, and `max` is varied, for example halved or doubled, and the cross sections must not change beyond the required accuracy. For `max`, the cross sections at `e_max` are the sensitive test, as shown above.
- **Transition region.** The populations of the test propagation are created near the turning point and change by at most $10^{-4}$ once the packet has moved out beyond about 4 bohr, which confirms that the couplings act at short distances. The flux is measured at the outer dividing surface of `flux_bounds`, $r=14$ bohr, not at the starting point $r_0=12$ bohr. The couplings at $r=14$ bohr are below $5\cdot10^{-6}$ $E_h$, so the populations crossing it are final. The dividing surface must always lie between $r_0$ and the absorber, here at 16 bohr.
