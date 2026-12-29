# Ehrenfest Dynamics

## Algorithmic Overview

In Ehrenfest dynamics, the nuclei move on the average potential of several electronic states. Each trajectory has classical positions and momenta and a vector of complex electronic amplitudes, which start in one state. In every nuclear step, the electronic structure or model potential gives the state energies, gradients, and couplings at the current geometry. The amplitudes are propagated by the time-dependent Schrödinger equation in smaller electronic substeps. The nuclei are moved by velocity Verlet with the mean-field force, which is the average force over the electronic state. The output is the nuclear trajectory, the electronic populations $|c_k(t)|^2$, and the total energy, which is conserved.

## Theoretical Derivation

### Notation

The notation follows [classical molecular dynamics](classical_molecular_dynamics.md). Electronic states are labelled $j,k$, $\hat{H}_{\text{el}}(\mathbf{R})$ is the electronic Hamiltonian at fixed nuclei, and $\mathbf{c}(t)$ is the vector of complex amplitudes. Atomic units with $\hbar=1$ are used.

### Mixed Quantum–Classical Ansatz

The total wavefunction is approximated by a product of a nuclear and an electronic factor, $\Psi(\mathbf{r},\mathbf{R},t)\approx\chi(\mathbf{R},t)\psi(\mathbf{r},t;\mathbf{R})$, where each factor moves in the average field of the other. The product is inserted into the full Schrödinger equation, and the nuclear factor is replaced by a classical trajectory $\mathbf{R}(t)$. Expanding the electronic factor in an orthonormal basis $\{\phi_k(\mathbf{r};\mathbf{R})\}$,

$$
\psi(\mathbf{r},t)=\sum_kc_k(t)\phi_k(\mathbf{r};\mathbf{R}(t))
$$

leads to coupled electronic and nuclear equations of motion.

### Electronic Equation of Motion

Projecting $i\partial_t\psi=\hat{H}_{\text{el}}\psi$ onto $\langle\phi_j|$ and using the chain rule $\partial_t\phi_k=\dot{\mathbf{R}}\cdot\nabla_\mathbf{R}\phi_k$ gives

$$
\dot{c}_j=-i\sum_kH_{jk}c_k-\sum_k\sigma_{jk}c_k,\quad H_{jk}=\langle\phi_j|\hat{H}_{\text{el}}|\phi_k\rangle,\quad\sigma_{jk}=\langle\phi_j|\partial_t\phi_k\rangle=\dot{\mathbf{R}}\cdot\mathbf{d}_{jk}
$$

with the nonadiabatic coupling vectors $\mathbf{d}_{jk}=\langle\phi_j|\nabla_\mathbf{R}\phi_k\rangle$. For real states, differentiating $\langle\phi_j|\phi_k\rangle=\delta_{jk}$ shows that $\boldsymbol{\sigma}$ is antisymmetric, so the generator $-i\mathbf{H}-\boldsymbol{\sigma}$ is anti-Hermitian and $\sum_k|c_k|^2$ is conserved. In a diabatic basis, independent of $\mathbf{R}$, the couplings vanish and the equation reduces to $\dot{\mathbf{c}}=-i\mathbf{H}\mathbf{c}$. In the adiabatic basis $\hat{H}_{\text{el}}\phi_k=E_k\phi_k$, $\mathbf{H}$ is diagonal and

$$
\dot{c}_j=-iE_jc_j-\sum_k\sigma_{jk}c_k
$$

### Mean-Field Nuclear Force

The nuclei move classically on the expectation value of the electronic energy,

$$
E_{\text{pot}}=\langle\psi|\hat{H}_{\text{el}}|\psi\rangle=\sum_{jk}\rho_{jk}H_{jk},\quad\rho_{jk}=c_j^*c_k
$$

and the force is the expectation value of the force operator, $\mathbf{F}=-\langle\psi|\nabla_\mathbf{R}\hat{H}_{\text{el}}|\psi\rangle$. In a diabatic basis this is

$$
\mathbf{F}=-\sum_{jk}\text{Re}(\rho_{jk})\nabla_\mathbf{R}H_{jk}
$$

where only the real part survives because $\mathbf{H}$ is real symmetric. In the adiabatic basis, differentiating $\hat{H}_{\text{el}}\phi_k=E_k\phi_k$ and projecting onto $\phi_j$ gives the off-diagonal Hellmann–Feynman relation $\langle\phi_j|\nabla_\mathbf{R}\hat{H}_{\text{el}}|\phi_k\rangle=\delta_{jk}\nabla_\mathbf{R}E_k+(E_k-E_j)\mathbf{d}_{jk}$, so that

$$
\mathbf{F}=-\sum_k\rho_{kk}\nabla_\mathbf{R}E_k-\sum_{j\neq k}\text{Re}(\rho_{jk})(E_k-E_j)\mathbf{d}_{jk}
$$

The first term is the population-weighted adiabatic force, and the second transfers energy between the electrons and the nuclei through the coherences.

### Energy Conservation

With $\dot{\mathbf{P}}=\mathbf{F}$ and the electronic equation of motion, $\frac{d}{dt}\left(\frac{1}{2}\mathbf{P}^T\mathbf{M}^{-1}\mathbf{P}+E_{\text{pot}}\right)=\dot{\mathbf{R}}\cdot\mathbf{F}+\dot{\mathbf{R}}\cdot\langle\psi|\nabla_\mathbf{R}\hat{H}_{\text{el}}|\psi\rangle=0$, because the terms of $\dot{E}_{\text{pot}}$ that come from $\dot{\mathbf{c}}$ cancel by the hermiticity of $\hat{H}_{\text{el}}$. The total energy is therefore conserved exactly by the continuous equations.

### Populations

Starting from a single state $a$, $c_k(0)=\delta_{ka}$, the population of state $k$ is $P_k(t)=|c_k(t)|^2$ in the basis of the propagation. The nuclei follow a single averaged path. Ehrenfest dynamics therefore cannot describe a wavepacket that splits into parts on different surfaces. [Surface hopping](fewest_switches_surface_hopping.md) addresses this limitation.
