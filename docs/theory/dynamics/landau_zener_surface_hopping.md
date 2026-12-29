# Landau–Zener Surface Hopping

## Algorithmic Overview

Each trajectory moves on a single active state, as in [fewest switches surface hopping](fewest_switches_surface_hopping.md), but it carries no electronic amplitudes. The energy gaps between the active state and all other states are monitored over the last three steps. A hop is considered when a gap passes through a local minimum (adiabatic representation) or changes sign (diabatic representation). The Landau–Zener formula then gives the transition probability from the gap and its time derivatives. A random number decides whether a hop is attempted, and the momentum is adjusted as in fewest switches surface hopping. The output is the active state of every trajectory and the state populations of the ensemble.

## Theoretical Derivation

### Notation

The notation follows [Ehrenfest dynamics](ehrenfest_dynamics.md). The active state is $c$, a candidate state is $j$, the adiabatic gap is $Z(t)=|E_j(t)-E_c(t)|$, the diabatic gap is $G(t)=H_{cc}(t)-H_{jj}(t)$, and $\Delta t$ is the nuclear time step. Atomic units with $\hbar=1$ are used.

### Two-State Landau–Zener Model

Consider two diabatic states whose energy difference changes linearly in time, $H_{11}-H_{22}=\alpha t$, with a constant coupling $H_{12}$. The exact solution of the time-dependent Schrödinger equation from $t=-\infty$ to $t=+\infty$ gives the probability of remaining in the initial diabatic state, which equals the probability of a transition between the adiabatic states,

$$
P_{\text{LZ}}=\exp\left(-\frac{2\pi H_{12}^2}{|\alpha|}\right)
$$

The transition is adiabatic ($P\to0$) for strong coupling or slow passage and diabatic ($P\to1$) for weak coupling or fast passage.

### Adiabatic Formulation

The adiabatic gap of the model is

$$
Z(t)=\sqrt{\alpha^2t^2+4H_{12}^2}
$$

with its minimum $Z_{\min}=2|H_{12}|$ at $t=0$ and curvature $\ddot{Z}(0)=\alpha^2/Z_{\min}$. Eliminating $H_{12}$ and $\alpha$ expresses the probability in adiabatic quantities alone,

$$
P_{\text{LZ}}=\exp\left(-\frac{\pi}{2}\sqrt{\frac{Z_{\min}^3}{\ddot{Z}}}\right)
$$

so neither diabatic states nor couplings are required. Along a trajectory, a minimum of $Z$ is detected from three consecutive gaps $Z_0,Z_1,Z_2$ at times $-\Delta t,0,\Delta t$ when $Z_1<Z_0$ and $Z_2\ge Z_1$. The interpolating parabola $Z(t)=Z_1+bt+at^2$ with

$$
a=\frac{Z_2-2Z_1+Z_0}{2\Delta t^2},\quad b=\frac{Z_2-Z_0}{2\Delta t}
$$

gives the minimum gap and curvature

$$
Z_{\min}=Z_1-\frac{b^2}{4a},\quad\ddot{Z}=2a
$$

### Diabatic Formulation

In a diabatic representation, a crossing is a sign change of $G$ between two consecutive steps. The rate of change is $|\dot{G}|\approx|G_2-G_1|/\Delta t$. The crossing point lies at the fraction $|G_1|/(|G_1|+|G_2|)$ of the step, and the coupling $H_{cj}$ is interpolated linearly to it. A trajectory that follows the adiabatic state through the crossing changes its diabatic state. This happens with the probability

$$
P=1-\exp\left(-\frac{2\pi H_{cj}^2}{|\dot{G}|}\right)
$$

### Multiple Crossings

The active state can pass minima of the gaps to several states within the same step. The two-state probabilities can then be combined in three ways. The first keeps all of them and normalizes them if their sum exceeds one. The second keeps only the nearest crossing, the state with the smallest $Z_{\min}$. The third keeps only the state with the largest curvature $\ddot{Z}$. A hop is then selected randomly from the resulting probabilities, and the momentum adjustment derived for [fewest switches surface hopping](fewest_switches_surface_hopping.md) conserves the energy.
