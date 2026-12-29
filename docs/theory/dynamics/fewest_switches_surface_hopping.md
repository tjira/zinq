# Fewest Switches Surface Hopping

## Algorithmic Overview

In surface hopping, each trajectory moves on a single active electronic state but can jump to another one. It also carries a vector of complex electronic amplitudes. In every nuclear step, velocity Verlet moves the trajectory on the active surface. The time-derivative couplings are obtained from coupling vectors or from the overlaps of the electronic states at consecutive steps. The amplitudes are propagated by the electronic Schrödinger equation, and the change of the populations gives the probabilities of hopping to the other states. A random number decides whether a hop is attempted. If it is accepted, the momentum is adjusted to conserve the energy. An optional decoherence correction damps the inactive amplitudes. The output is the active state of every trajectory and the fraction of trajectories in each state over time.

## Theoretical Derivation

### Notation

The notation follows [Ehrenfest dynamics](ehrenfest_dynamics.md). The active state of a trajectory is $c$, other states are $j$, $\rho_{jk}=c_j^*c_k$ is the electronic density matrix, $\sigma_{jk}=\langle\phi_j|\partial_t\phi_k\rangle$ is the time-derivative coupling, and $\Delta t$ is the nuclear time step.

### Electronic Propagation

The amplitudes obey the same equations as in Ehrenfest dynamics, $\dot{c}_j=-iE_jc_j-\sum_k\sigma_{jk}c_k$ in the adiabatic and $\dot{\mathbf{c}}=-i\mathbf{H}\mathbf{c}$ in the diabatic representation. The nuclei, however, feel only the force of the active state, $\mathbf{F}=-\nabla_\mathbf{R}E_c$ or $-\nabla_\mathbf{R}H_{cc}$.

### Time-Derivative Couplings

With the nonadiabatic coupling vectors, $\sigma_{jk}=\dot{\mathbf{R}}\cdot\mathbf{d}_{jk}$. For a diabatic model Hamiltonian $\mathbf{V}(\mathbf{R})$ with adiabatic eigenvectors $\mathbf{U}$, differentiating $\mathbf{U}^T\mathbf{V}\mathbf{U}=\mathbf{E}$ gives the analytic coupling

$$
d_{jk,a}=\frac{\left[\mathbf{U}^T(\partial\mathbf{V}/\partial R_a)\mathbf{U}\right]_{jk}}{E_k-E_j},\quad j\neq k
$$

Without coupling vectors, $\boldsymbol{\sigma}$ follows from the overlaps of the states at consecutive steps, $S_{jk}=\langle\phi_j(t)|\phi_k(t-\Delta t)\rangle$. The central difference of $\langle\phi_j|\partial_t\phi_k\rangle$ at the midpoint $t-\frac{\Delta t}{2}$, antisymmetrized, is the Hammes-Schiffer–Tully scheme,

$$
\sigma_{jk}\approx\frac{S_{kj}-S_{jk}}{2\Delta t}
$$

If instead the states are assumed to evolve over the step with a constant antisymmetric generator, $\boldsymbol{\phi}(t)=\boldsymbol{\phi}(t-\Delta t)\exp(\Delta t\boldsymbol{\sigma})$, the overlap matrix $\mathbf{O}=\mathbf{S}^T$ with $O_{jk}=\langle\phi_j(t-\Delta t)|\phi_k(t)\rangle$ equals this exponential. The coupling is then its logarithm. For two states, this is the average coupling of the norm-preserving interpolation of Meek and Levine, and the logarithm extends it to any number of states,

$$
\boldsymbol{\sigma}=\frac{1}{\Delta t}\ln\mathbf{O}
$$

which is exact for this model. It remains accurate at narrow avoided crossings, where the finite difference fails. The logarithm $\ln\mathbf{O}$ is real and antisymmetric only if $\mathbf{O}$ is a proper rotation, $\det\mathbf{O}=+1$. The signs of the eigenvectors at time $t$ are arbitrary, so they are chosen to make the diagonal overlaps positive. If the determinant is still negative, the sign of the state with the weakest diagonal overlap is flipped.

### Fewest Switches Probabilities

The rate of change of the active population is

$$
\dot{\rho}_{cc}=2\text{Re}(c_c^*\dot{c}_c)=-\sum_{j\neq c}2\,\text{Re}(\rho_{cj})\sigma_{cj}
$$

in the adiabatic representation, where the energy term drops out because it is imaginary. Tully's fewest switches criterion requires the ensemble to reproduce the electronic populations with as few hops as possible. A hop from the active state is therefore possible only to states that gain population from it, in proportion to the flux between the two. The probability of a hop from $c$ to $j$ during $\Delta t$ is

$$
P_{c\to j}=\max\left(0,\frac{2\Delta t\,\text{Re}(\rho_{cj})\sigma_{cj}}{\rho_{cc}}\right)
$$

In the diabatic representation $\dot{\rho}_{cc}=2\sum_j\text{Im}(c_c^*H_{cj}c_j)$, and the corresponding probability is

$$
P_{c\to j}=\max\left(0,\frac{2\Delta t\,\text{Im}(c_cH_{cj}c_j^*)}{\rho_{cc}}\right)
$$

A uniform random number $\zeta\in[0,1)$ selects the target state $j$ for which $\sum_{k<j}P_{c\to k}\le\zeta<\sum_{k\le j}P_{c\to k}$, and no hop occurs if $\zeta$ exceeds the total probability. If the time step is too large, the total probability can exceed one, and the probabilities are then normalized to unit sum.

### Momentum Adjustment

A hop changes the potential energy by $\Delta E=E_j-E_c$, which must be compensated by the nuclear kinetic energy. Isotropic rescaling $\mathbf{P}'=\gamma\mathbf{P}$ gives

$$
\gamma=\sqrt{\frac{E_{\text{kin}}-\Delta E}{E_{\text{kin}}}}
$$

When the coupling vector $\mathbf{d}_{cj}$ is available, the semiclassical analysis of the nonadiabatic transition places the momentum change along it, $\mathbf{P}'=\mathbf{P}+\gamma\mathbf{d}_{cj}$. Energy conservation then becomes the quadratic equation

$$
a\gamma^2+b\gamma+\Delta E=0,\quad a=\frac{1}{2}\mathbf{d}_{cj}^T\mathbf{M}^{-1}\mathbf{d}_{cj},\quad b=\mathbf{P}^T\mathbf{M}^{-1}\mathbf{d}_{cj}
$$

whose root of smaller magnitude is the smallest adjustment. It is written in a form that avoids the loss of digits by cancellation, $\gamma=-2\Delta E/(b+\text{sgn}(b)\sqrt{b^2-4a\Delta E})$. If $b^2<4a\Delta E$ (or $E_{\text{kin}}<\Delta E$ for isotropic rescaling), the kinetic energy is not sufficient. The hop is then called frustrated and is rejected. Optionally, a frustrated hop reverses the momentum component along $\mathbf{d}_{cj}$, which corresponds to $\gamma=-b/a$ and leaves the kinetic energy unchanged.

In the diabatic representation $\Delta E=H_{jj}-H_{cc}$ and rescaling is isotropic. For a Hamiltonian with explicit time dependence, the energy comes from the external field, and hops are accepted without momentum adjustment.

### Energy-Based Decoherence

Surface hopping keeps the electronic amplitudes coherent after the nuclear wavepackets on different surfaces have separated. Granucci and Persico estimate the decoherence time of the inactive state $j$ from the energy gap and the nuclear kinetic energy,

$$
\tau_j=\frac{1+\alpha/E_{\text{kin}}}{|E_j-E_c|}
$$

with the empirical parameter $\alpha$, and after each step damp the inactive amplitudes and renormalize the active one,

$$
c_j'=c_je^{-\Delta t/(2\tau_j)},\quad c_c'=c_c\sqrt{\frac{N-\sum_{j\neq c}|c_j'|^2}{|c_c|^2}}
$$

where $N=\sum_k|c_k|^2$ is the total population before damping. The populations $|c_j|^2$ then decay with time constant $\tau_j$, the norm is preserved, and the phase of the active amplitude is kept. The original paper of Granucci and Persico prints the damping factor $e^{-\Delta t/\tau_j}$ for the amplitudes, which is a mistake. The populations would then decay with the time constant $\tau_j/2$ instead of $\tau_j$. Programs that follow the paper literally therefore decohere twice as fast for the same $\alpha$.
