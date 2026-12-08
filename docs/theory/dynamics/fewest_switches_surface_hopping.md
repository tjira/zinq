# Fewest Switches Surface Hopping

## Algorithmic Overview

Each trajectory moves on a single active electronic state while carrying a vector of complex electronic amplitudes. In every nuclear step, the trajectory is advanced by velocity Verlet on the active surface, and the time-derivative couplings are obtained from coupling vectors, wavefunction overlaps, or the logarithm of the overlap matrix. The amplitudes are propagated through the electronic Schrödinger equation, and hopping probabilities to all other states are computed from the population flux. A stochastic hop is attempted and, if accepted, the momentum is adjusted to conserve energy. An optional decoherence correction damps the inactive amplitudes. The output is the active state history and the fraction of trajectories in each state over time.

## Theoretical Derivation

### Notation

The notation follows [Ehrenfest dynamics](ehrenfest_dynamics.md). The active state of a trajectory is $c$, other states are $j$, $\rho_{jk}=c_j^*c_k$ is the electronic density matrix, $\sigma_{jk}=\langle\phi_j|\partial_t\phi_k\rangle$ is the time-derivative coupling, and $\Delta t$ is the nuclear time step.

### Electronic Propagation

The amplitudes obey the same equations as in Ehrenfest dynamics, $\dot{c}_j=-iE_jc_j-\sum_k\sigma_{jk}c_k$ in the adiabatic and $\dot{\mathbf{c}}=-i\mathbf{H}\mathbf{c}$ in the diabatic representation, but the nuclei feel only the force of the active state, $\mathbf{F}=-\nabla_\mathbf{R}E_c$ or $-\nabla_\mathbf{R}H_{cc}$.

### Time-Derivative Couplings

With the nonadiabatic coupling vectors, $\sigma_{jk}=\dot{\mathbf{R}}\cdot\mathbf{d}_{jk}$. For a diabatic model Hamiltonian $\mathbf{V}(\mathbf{R})$ with adiabatic eigenvectors $\mathbf{U}$, differentiating $\mathbf{U}^T\mathbf{V}\mathbf{U}=\mathbf{E}$ gives the analytic coupling

$$
d_{jk,a}=\frac{\left[\mathbf{U}^T(\partial\mathbf{V}/\partial R_a)\mathbf{U}\right]_{jk}}{E_k-E_j},\quad j\neq k
$$

Without coupling vectors, $\boldsymbol{\sigma}$ follows from the overlaps of the states at consecutive steps, $S_{jk}=\langle\phi_j(t)|\phi_k(t-\Delta t)\rangle$. The central difference of $\langle\phi_j|\partial_t\phi_k\rangle$ at the midpoint $t-\frac{\Delta t}{2}$, antisymmetrized, is the Hammes-Schiffer–Tully scheme,

$$
\sigma_{jk}\approx\frac{S_{kj}-S_{jk}}{2\Delta t}
$$

If instead the states are assumed to evolve over the step with a constant antisymmetric generator, $\boldsymbol{\phi}(t)=\boldsymbol{\phi}(t-\Delta t)\exp(\Delta t\boldsymbol{\sigma})$, the overlap matrix $\mathbf{O}=\mathbf{S}^T$ with $O_{jk}=\langle\phi_j(t-\Delta t)|\phi_k(t)\rangle$ equals this exponential. This gives the norm-preserving interpolation

$$
\boldsymbol{\sigma}=\frac{1}{\Delta t}\ln\mathbf{O}
$$

which is exact for this model and remains accurate at trivial and narrow avoided crossings, where the finite difference fails. $\ln\mathbf{O}$ is real and antisymmetric when $\mathbf{O}$ is a proper rotation, $\det\mathbf{O}=+1$, so the arbitrary signs of the eigenvectors at time $t$ are chosen to make the diagonal overlaps positive and, if necessary, the weakest diagonal overlap is flipped to obtain a positive determinant.

### Fewest Switches Probabilities

The rate of change of the active population is

$$
\dot{\rho}_{cc}=2\text{Re}(c_c^*\dot{c}_c)=-\sum_{j\neq c}2\,\text{Re}(\rho_{cj})\sigma_{cj}
$$

in the adiabatic representation, where the energy term drops out because it is imaginary. Tully's fewest switches criterion requires the ensemble to reproduce the electronic populations with the minimum number of hops. Hops therefore occur only out of a decreasing state, and in proportion to each pairwise flux, which gives the probability of a hop from $c$ to $j$ during $\Delta t$,

$$
P_{c\to j}=\max\left(0,\frac{2\Delta t\,\text{Re}(\rho_{cj})\sigma_{cj}}{\rho_{cc}}\right)
$$

In the diabatic representation $\dot{\rho}_{cc}=2\sum_j\text{Im}(c_c^*H_{cj}c_j)$, and the corresponding probability is

$$
P_{c\to j}=\max\left(0,\frac{2\Delta t\,\text{Im}(c_cH_{cj}c_j^*)}{\rho_{cc}}\right)
$$

A uniform random number $\zeta\in[0,1)$ selects the target state $j$ for which $\sum_{k<j}P_{c\to k}\le\zeta<\sum_{k\le j}P_{c\to k}$, and no hop occurs if $\zeta$ exceeds the total probability. If the total probability exceeds one, which happens only for time steps too large for the linearized flux, the probabilities are normalized to unit sum.

### Momentum Adjustment

A hop changes the potential energy by $\Delta E=E_j-E_c$, which must be compensated by the nuclear kinetic energy. Isotropic rescaling $\mathbf{P}'=\gamma\mathbf{P}$ gives

$$
\gamma=\sqrt{\frac{E_{\text{kin}}-\Delta E}{E_{\text{kin}}}}
$$

When the coupling vector $\mathbf{d}_{cj}$ is available, the semiclassical analysis of the nonadiabatic transition places the momentum change along it, $\mathbf{P}'=\mathbf{P}+\gamma\mathbf{d}_{cj}$. Energy conservation then becomes the quadratic equation

$$
a\gamma^2+b\gamma+\Delta E=0,\quad a=\frac{1}{2}\mathbf{d}_{cj}^T\mathbf{M}^{-1}\mathbf{d}_{cj},\quad b=\mathbf{P}^T\mathbf{M}^{-1}\mathbf{d}_{cj}
$$

whose root of smaller magnitude is the minimal adjustment, written in the cancellation-free form $\gamma=-2\Delta E/(b+\text{sgn}(b)\sqrt{b^2-4a\Delta E})$. If $b^2<4a\Delta E$ (or $E_{\text{kin}}<\Delta E$ for isotropic rescaling), the hop is frustrated and rejected. A frustrated hop may optionally reverse the momentum component along $\mathbf{d}_{cj}$, which corresponds to $\gamma=-b/a$ and leaves the kinetic energy unchanged. In the diabatic representation $\Delta E=H_{jj}-H_{cc}$ and rescaling is isotropic. For a Hamiltonian with explicit time dependence, the energy is supplied by the external field rather than the nuclei, and hops are accepted without momentum adjustment.

### Energy-Based Decoherence

Surface hopping keeps the electronic amplitudes coherent after the nuclear wavepackets on different surfaces have separated. Granucci and Persico estimate the decoherence time of the inactive state $j$ from the energy gap and the nuclear kinetic energy,

$$
\tau_j=\frac{1+\alpha/E_{\text{kin}}}{|E_j-E_c|}
$$

with the empirical parameter $\alpha$, and after each step damp the inactive amplitudes and renormalize the active one,

$$
c_j'=c_je^{-\Delta t/(2\tau_j)},\quad c_c'=c_c\sqrt{\frac{N-\sum_{j\neq c}|c_j'|^2}{|c_c|^2}}
$$

where $N=\sum_k|c_k|^2$ is the total population before damping. The populations $|c_j|^2$ then decay with time constant $\tau_j$, the norm is preserved, and the phase of the active amplitude is kept. The damping factor $e^{-\Delta t/\tau_j}$ printed in the original paper of Granucci and Persico is a mistake, because damping the amplitudes by it makes the populations decay with the time constant $\tau_j/2$ instead of the decoherence time $\tau_j$, so implementations that follow the paper literally decohere twice as fast for the same $\alpha$.
