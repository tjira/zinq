# Split-Operator Method

## Algorithmic Overview

The split-operator method propagates a nuclear wavepacket on a grid. The wavepacket has one function per electronic state, defined on a uniform grid in $N$ coordinates. Each time step has three parts. The first half of the potential step multiplies the packet in position space. The packet is then Fourier transformed, multiplied by the full kinetic step in momentum space, and transformed back. The second half of the potential step completes the time step. Absorbing potentials remove the parts of the packet that reach the grid edges. Propagation in imaginary time relaxes the packet to the lowest eigenstates instead.

The wavepacket gives expectation values, populations, and the autocorrelation function with its spectrum. The flux through a dividing surface, transformed from time to energy, gives reaction probabilities and cross sections at every energy.

## Theoretical Derivation

### Notation

Grid coordinates are $\mathbf{x}=(x_0,\dots,x_{N-1})$ with masses $\mu_d$, the conjugate wavevectors are $\mathbf{k}$, and $\boldsymbol{\psi}(\mathbf{x},t)$ collects the diabatic components $\psi_s$ of $n_s$ electronic states. $\mathbf{V}(\mathbf{x})$ is the diabatic potential matrix with eigendecomposition $\mathbf{V}=\mathbf{U}\mathbf{W}\mathbf{U}^T$. Atomic units with $\hbar=1$ are used.

### Time-Dependent Schrödinger Equation

The wavepacket evolves as $i\partial_t\boldsymbol{\psi}=\hat{H}\boldsymbol{\psi}$ with

$$
\hat{H}=\hat{T}+\mathbf{V}(\mathbf{x}),\quad\hat{T}=-\sum_d\frac{1}{2\mu_d}\frac{\partial^2}{\partial x_d^2}
$$

where $\hat{T}$ acts identically on every electronic component. For a time-independent Hamiltonian the solution over a step $\Delta t$ is $\boldsymbol{\psi}(t+\Delta t)=e^{-i\hat{H}\Delta t}\boldsymbol{\psi}(t)$.

### Strang Splitting

$\hat{T}$ and $\mathbf{V}$ do not commute, but each is diagonal in its own representation. The Baker–Campbell–Hausdorff expansion of the symmetric product gives

$$
e^{-i\mathbf{V}\Delta t/2}e^{-i\hat{T}\Delta t}e^{-i\mathbf{V}\Delta t/2}=e^{-i\hat{H}\Delta t+\Delta t^3\hat{C}_3+\mathcal{O}(\Delta t^5)}
$$

where $\hat{C}_3$ is a linear combination of the double commutators $[\hat{T},[\hat{T},\mathbf{V}]]$ and $[\mathbf{V},[\mathbf{V},\hat{T}]]$. The even orders vanish by symmetry. The local error is therefore $\mathcal{O}(\Delta t^3)$ and the global error $\mathcal{O}(\Delta t^2)$. Every factor is unitary, so the norm is conserved exactly, and the scheme is time-reversible. For a Hamiltonian with explicit time dependence, the potential factors are evaluated at the times of the corresponding half steps.

### Potential Propagator

$\mathbf{V}$ is local, so its exponential acts pointwise. At each grid point the multistate exponential follows from the eigendecomposition,

$$
e^{-i\mathbf{V}(\mathbf{x})\Delta t/2}=\mathbf{U}(\mathbf{x})e^{-i\mathbf{W}(\mathbf{x})\Delta t/2}\mathbf{U}^T(\mathbf{x})
$$

which is exact and couples the electronic components through the off-diagonal elements of $\mathbf{V}$.

### Kinetic Propagator and Fourier Representation

On a uniform grid of $n_d$ points with spacing $\Delta x_d$ and periodic boundary conditions, the discrete Fourier transform diagonalizes the second derivative with eigenvalues $-k_d^2$ on the reciprocal grid $k_d=2\pi m/(n_d\Delta x_d)$, $m=-n_d/2,\dots,n_d/2-1$. The kinetic step is therefore

$$
\boldsymbol{\psi}\leftarrow\mathcal{F}^{-1}\left[e^{-i\Delta t\sum_dk_d^2/(2\mu_d)}\mathcal{F}[\boldsymbol{\psi}]\right]
$$

and its error is spectrally small for wavepackets whose momentum content lies within $|k_d|<\pi/\Delta x_d$. Spatial derivatives are obtained in the same way as $\partial_d\psi=\mathcal{F}^{-1}[ik_d\mathcal{F}[\psi]]$.

### Absorbing Boundaries

To prevent reflection or wrap-around of outgoing flux at the periodic grid edges, a complex absorbing potential is added to the diagonal of the Hamiltonian near the boundaries,

$$
\hat{H}_{\text{eff}}=\hat{H}-iW_{\text{cap}}(\mathbf{x}),\quad W_{\text{cap}}\ge0
$$

In the potential half step it multiplies the amplitude by the real factor $e^{-W_{\text{cap}}\Delta t/2}$, and the norm decreases at the rate $-\frac{d}{dt}\|\boldsymbol{\psi}\|^2=2\langle\boldsymbol{\psi}|W_{\text{cap}}|\boldsymbol{\psi}\rangle$, which measures the absorbed population.

### Imaginary-Time Relaxation

The substitution $t=-i\tau$ turns the propagator into $e^{-\hat{H}\tau}$. Expanding the packet in eigenstates, $\boldsymbol{\psi}=\sum_nb_n\boldsymbol{\phi}_n$, gives

$$
e^{-\hat{H}\tau}\boldsymbol{\psi}=e^{-E_0\tau}\left(b_0\boldsymbol{\phi}_0+\sum_{n>0}b_ne^{-(E_n-E_0)\tau}\boldsymbol{\phi}_n\right)
$$

so repeated propagation and renormalization converge to the lowest eigenstate with nonzero overlap at the rate $E_1-E_0$. Projecting out the previously converged states $\boldsymbol{\phi}_0,\dots,\boldsymbol{\phi}_{m-1}$ after every step converges to $\boldsymbol{\phi}_m$. The quality of a converged state is measured by the energy variance residual $\|(\hat{H}-\langle\hat{H}\rangle)\boldsymbol{\psi}\|$, which vanishes for any eigenstate.

### Autocorrelation Function and Spectrum

The autocorrelation function of the packet,

$$
C(t)=\langle\boldsymbol{\psi}(0)|\boldsymbol{\psi}(t)\rangle=\sum_n|b_n|^2e^{-iE_nt}
$$

has the eigenvalues as its frequencies, and its Fourier transform

$$
I(E)=\frac{1}{2\pi}\int_{-\infty}^{\infty}C(t)e^{iEt}dt=\sum_n|b_n|^2\delta(E-E_n)
$$

is the spectrum weighted by the populations $|b_n|^2$ of the initial packet. For a Hermitian Hamiltonian, $C(-t)=C(t)^*$, so the integral over negative times follows from the propagation forward in time. The propagation ends at a finite time $T$, which would cut off the integral abruptly. This is smoothed by the Gaussian window $w(t)=e^{-\beta(t/T)^2}$, which broadens every line to a Gaussian.

### Energy-Resolved Flux

The probability that the wavepacket reacts at total energy $E$ follows from the flux of the energy-resolved scattering wavefunction through a dividing surface. The time-to-energy Fourier transform

$$
\boldsymbol{\psi}(E,\mathbf{x})=\frac{1}{\sqrt{2\pi}}\int_0^\infty\boldsymbol{\psi}(\mathbf{x},t)e^{iEt}dt
$$

projects the packet onto the stationary scattering state of energy $E$, weighted by the energy amplitude of the initial packet. Integrating the probability current $j_d=\mu_d^{-1}\text{Im}(\boldsymbol{\psi}^*\partial_d\boldsymbol{\psi})$ over the faces of a dividing box with outward orientation and dividing by the incident energy distribution gives

$$
P(E)=\sum_d\frac{2\pi k_{\text{inc}}}{\mu_0\mu_d\,a(E)}\left(\int_{x_d=b_{d,1}}-\int_{x_d=b_{d,0}}\right)\text{Im}\left[\boldsymbol{\psi}^*(E,\mathbf{x})\partial_d\boldsymbol{\psi}(E,\mathbf{x})\right]dS_d
$$

where $a(E)$ is the momentum density of the initial packet. For an initial Gaussian $\psi_0\propto e^{-\gamma_0(x_0-x_{0,0})^2/2+ik_0x_0}$ along the scattering coordinate $x_0$, it is $a(k)=2\pi|\tilde{\psi}_0(k)|^2=\sqrt{4\pi/\gamma_0}\,e^{-(k-k_0)^2/\gamma_0}$, evaluated at the incident wavenumber $k_{\text{inc}}=\sqrt{2\mu_0(E-\Delta-V_J(x_{0,0}))}$. This is the local wavenumber of the packet at its initial position $x_{0,0}$. The factor $k_{\text{inc}}/\mu_0$ converts the momentum density to an energy density, because it is the inverse of $dk/dE$. $V_J$ is the centrifugal barrier of the partial wave below, and $\Delta$ is the `asymptotic_offset`.

The collision energy $E$ is measured from the reactant threshold $E_{\text{thr}}=V_i(\mathbf{x}_0)-\Delta$, where $V_i(\mathbf{x}_0)$ is the potential of the initial state at the center of the packet. The mean transverse kinetic energy $\sum_{d>0}\gamma_d/(4\mu_d)$ of the Gaussian is added to the threshold. In cylindrical coordinates, the two-dimensional radial Gaussian contributes $\gamma_d/(2\mu_d)$ instead. The energy $E$ is the true collision energy only if the threshold equals the asymptotic potential of the initial state, which requires $\Delta=V_i(\mathbf{x}_0)-V_i(\infty)$. This offset is nonzero for long-range interactions, such as the Coulomb repulsion $q/r$ of two ions.

For state-resolved probabilities, $\boldsymbol{\psi}$ is replaced by the component of the desired state. Adiabatic components $(\mathbf{U}^T\boldsymbol{\psi})_k$ are formed at every grid point. This neglects the derivative of $\mathbf{U}$, which vanishes on a dividing surface in the asymptotic region.

### Cylindrical Coordinates

For a collision with cylindrical symmetry, the coordinates $(z,r)$ with the Laplacian $\partial_z^2+\partial_r^2+r^{-1}\partial_r$ reduce the dimension by one. The scaled function $\psi=\sqrt{r}\,\Psi$ removes the first derivative, because

$$
\left(\frac{\partial^2}{\partial r^2}+\frac{1}{r}\frac{\partial}{\partial r}\right)\Psi=r^{-1/2}\left(\frac{\partial^2\psi}{\partial r^2}+\frac{\psi}{4r^2}\right)
$$

so that $\psi$ obeys a Cartesian-form equation with the effective potential

$$
V_{\text{eff}}(z,r)=V(z,r)-\frac{1}{8\mu_rr^2}
$$

The function $\Psi$ must be regular on the axis, which requires $\psi\propto\sqrt{r}$ for small $r$. The radial grid is therefore extended to $[-R,R]$ with the odd initial function $\psi=\text{sgn}(r)\sqrt{|r|}\Psi$. The Fourier kinetic propagator keeps the function odd, so $\psi$ vanishes on the axis at all times.

This alone is not sufficient for two reasons. The irregular solution $\sqrt{r}\ln r$ also vanishes on the axis. In addition, the Fourier representation of the second derivative is inaccurate for $\sqrt{r}$, so its error does not cancel the singular potential. The energies would then converge only logarithmically with the number of grid points.

The effective potential is therefore adjusted to the grid. The lowest state of a free particle in a cylinder of radius $R$ is known exactly, $\phi=\text{sgn}(r)\sqrt{|r|}J_0(\kappa r)$, where $\kappa=j_{0,1}/R$ and $j_{0,1}$ is the first zero of the Bessel function $J_0$. Its kinetic energy is $\kappa^2/(2\mu_r)$. The potential is chosen so that the kinetic energy operator $\hat{T}_r$ of the grid gives the same energy for this state, which replaces it at every grid point $r_j$ by

$$
-\frac{1}{8\mu_rr_j^2}\rightarrow\frac{\kappa^2}{2\mu_r}-\frac{(\hat{T}_r\phi)_j}{\phi_j}
$$

This contains no adjustable parameter. All regular functions have the same form near the axis, so the errors decrease with the square of the grid spacing. The matched potential is a part of the kinetic energy, and its expectation value is added to it.

The time step must resolve the largest radial kinetic energy $\pi^2/(2\mu_r\Delta r^2)$ of the grid, which requires approximately $\Delta t<2\mu_r\Delta r^2/\pi$. The matched potential grows as $1/\Delta r^2$ next to the axis. In real time, the error of the splitting decreases with the square of the ratio $\Delta t/(\mu_r\Delta r^2)$. Refining only the grid increases this ratio. For a converged result, the time step must therefore be reduced faster than the square of the grid spacing.

Transverse Gaussian normalization along $r$ is two-dimensional, which replaces the factor $\sqrt{\gamma/\pi}$ of a Cartesian transverse coordinate by $\gamma/\pi$.

### Cross Sections and Partial Waves

For a packet with Gaussian transverse profiles, the reaction probability divided by the transverse density at the center of the packet gives the cross section,

$$
\sigma(E)=\frac{P(E)}{\rho_\perp},\quad\rho_\perp=\prod_{d>0}\sqrt{\frac{\gamma_d}{\pi}}
$$

with the cylindrical factor $\gamma_{N-1}/\pi$ for the radial coordinate. Alternatively, the total angular momentum $J$ is conserved, and the radial problem for each $J$ carries the centrifugal barrier

$$
V_J(r)=\frac{J(J+1)}{2\mu r^2}
$$

on every electronic state. With `rotational_coupling` enabled, the off-diagonal elements of the diabatic potential are taken as the $J$-independent parts of the Coriolis couplings and scaled for each partial wave as

$$
V_{ab}^J(r)=\sqrt{J(J+1)}V_{ab}(r),\quad a\neq b
$$

where $V_{ab}(r)$ already contains the factor $1/(\mu r^2)$, the sign, and the parity factors of the electronic matrix elements $\langle a|\hat{L}_\pm|b\rangle$, so that the potential stays real and symmetric.

This form has limits. The exact factor is $\sqrt{J(J+1)-\Omega(\Omega\pm1)}$, which reduces to $\sqrt{J(J+1)}$ only for couplings between states with $\Omega=0$ and $\Omega=1$, such as $\Sigma$ and $\Pi$. The diagonal barrier neglects the $-\Omega^2$ term of states with nonzero $\Omega$. All off-diagonal elements are scaled, so the potential cannot contain other couplings besides the rotational ones. For $J=0$, the states decouple.

The partial-wave expansion of the integral cross section then reads

$$
\sigma(E)=\frac{\pi}{k^2}\sum_{J=0}^{J_{\max}}(2J+1)P_J(E),\quad k^2=2\mu E
$$

with the collision energy $E$ measured from the reactant threshold. When only every $\Delta J$-th partial wave is propagated, the sum over $J$ is evaluated by the trapezoidal rule.

The series can be stopped once the centrifugal barrier keeps the particles out of the interaction region. This happens when the centrifugal barrier at the position $r_{\text{peak}}$ of the potential barrier exceeds the largest available energy. The classical estimate is $J_{\max}\approx k_{\max}r_{\text{peak}}$, where $k_{\max}$ is the largest relevant wavenumber above the barrier. To find $r_{\text{peak}}$, zinq follows the potential of the initial state from the initial position toward the interaction region up to the classical turning point at the largest energy. It takes the most restrictive barrier passed on the way. Purely repulsive potentials have no barrier, and the initial position $r_0$ is used instead of $r_{\text{peak}}$. Every partial wave whose centrifugal barrier at $r_0$ lies below the energy can then enter the interaction region.
