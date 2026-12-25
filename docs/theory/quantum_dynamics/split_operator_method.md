# Split-Operator Method

## Algorithmic Overview

A nuclear wavepacket, one grid function per electronic state, is defined on a uniform grid in $N$ coordinates and propagated under a possibly multistate Hamiltonian. In each time step, half a potential step is applied pointwise in position space, the packet is Fourier transformed, a full kinetic step is applied pointwise in momentum space, the packet is transformed back, and the second half of the potential step is applied. Absorbing potentials remove outgoing flux at the grid edges. Propagation in imaginary time instead relaxes the packet to the lowest eigenstates. From the time-dependent wavepacket follow its expectation values and populations, the autocorrelation function and its spectrum, and, by a time-to-energy transform of the flux through a dividing surface, energy-resolved reaction probabilities and cross sections.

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

where $\hat{C}_3$ is a linear combination of the double commutators $[\hat{T},[\hat{T},\mathbf{V}]]$ and $[\mathbf{V},[\mathbf{V},\hat{T}]]$ and the even orders vanish by symmetry, so the local error is $\mathcal{O}(\Delta t^3)$ and the global error $\mathcal{O}(\Delta t^2)$. Every factor is unitary, so the norm is conserved exactly, and the scheme is time-reversible. For a Hamiltonian with explicit time dependence, the potential factors are evaluated at the times of the corresponding half steps.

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

is the spectrum weighted by the populations $|b_n|^2$ of the initial packet. For a Hermitian Hamiltonian, $C(-t)=C(t)^*$, so the integral over negative times follows from the propagation forward in time. Truncating the integral at a finite time $T$ is smoothed by the Gaussian window $w(t)=e^{-\beta(t/T)^2}$, which broadens every line to a Gaussian.

### Energy-Resolved Flux

The probability that the wavepacket reacts at total energy $E$ follows from the flux of the energy-resolved scattering wavefunction through a dividing surface. The time-to-energy Fourier transform

$$
\boldsymbol{\psi}(E,\mathbf{x})=\frac{1}{\sqrt{2\pi}}\int_0^\infty\boldsymbol{\psi}(\mathbf{x},t)e^{iEt}dt
$$

projects the packet onto the stationary scattering state of energy $E$, weighted by the energy amplitude of the initial packet. Integrating the probability current $j_d=\mu_d^{-1}\text{Im}(\boldsymbol{\psi}^*\partial_d\boldsymbol{\psi})$ over the faces of a dividing box with outward orientation and dividing by the incident energy distribution gives

$$
P(E)=\sum_d\frac{2\pi k_{\text{inc}}}{\mu_0\mu_d\,a(E)}\left(\int_{x_d=b_{d,1}}-\int_{x_d=b_{d,0}}\right)\text{Im}\left[\boldsymbol{\psi}^*(E,\mathbf{x})\partial_d\boldsymbol{\psi}(E,\mathbf{x})\right]dS_d
$$

For an initial Gaussian $\psi_0\propto e^{-\gamma_0(x_0-x_{0,0})^2/2+ik_0x_0}$ along the scattering coordinate $x_0$, the momentum density is normalized such that $a(k)=2\pi|\tilde{\psi}_0(k)|^2=\sqrt{4\pi/\gamma_0}\,e^{-(k-k_0)^2/\gamma_0}$, evaluated at the incident wavenumber $k_{\text{inc}}=\sqrt{2\mu_0(E-\Delta-V_J(x_{0,0}))}$, which is the local wavenumber of the packet at its initial position $x_{0,0}$. The factor $k_{\text{inc}}/\mu_0$ is the Jacobian $dk/dE$ inverted. The collision energy $E$ is measured from the reactant threshold $E_{\text{thr}}=V_i(\mathbf{x}_0)-\Delta$, where $V_i(\mathbf{x}_0)$ is the potential of the initial state at the center of the packet, $V_J$ is the centrifugal barrier of the partial wave below, and $\Delta$ is the `asymptotic_offset`, to which the threshold adds the mean transverse kinetic energy $\sum_{d>0}\gamma_d/(4\mu_d)$ of the Gaussian, where the two-dimensional radial Gaussian of cylindrical coordinates contributes $\gamma_d/(2\mu_d)$. The threshold equals the asymptotic potential of the initial state, and $E$ the true collision energy, only when $\Delta=V_i(\mathbf{x}_0)-V_i(\infty)$, which is nonzero for long-range interactions such as the Coulomb repulsion $q/r$ of two ions. State-resolved probabilities replace $\boldsymbol{\psi}$ by the component of the desired state, and adiabatic components $(\mathbf{U}^T\boldsymbol{\psi})_k$ are formed pointwise. This neglects the derivative of $\mathbf{U}$, which vanishes on a dividing surface in the asymptotic region.

### Cylindrical Coordinates

For a collision with cylindrical symmetry, the coordinates $(z,r)$ with the Laplacian $\partial_z^2+\partial_r^2+r^{-1}\partial_r$ reduce the dimension by one. The scaled function $\psi=\sqrt{r}\,\Psi$ removes the first derivative, because

$$
\left(\frac{\partial^2}{\partial r^2}+\frac{1}{r}\frac{\partial}{\partial r}\right)\Psi=r^{-1/2}\left(\frac{\partial^2\psi}{\partial r^2}+\frac{\psi}{4r^2}\right)
$$

so that $\psi$ obeys a Cartesian-form equation with the effective potential

$$
V_{\text{eff}}(z,r)=V(z,r)-\frac{1}{8\mu_rr^2}
$$

The regularity of $\Psi$ on the axis requires $\psi\propto\sqrt{r}$ for small $r$. The radial grid is extended to $[-R,R]$ with the odd initial function $\psi=\text{sgn}(r)\sqrt{|r|}\Psi$, and the Fourier kinetic propagator preserves this parity, so $\psi$ vanishes on the axis at all times. This condition alone does not select the regular solution, because the irregular one $\sqrt{r}\ln r$ vanishes on the axis as well. Moreover, the Fourier representation of the second derivative is inaccurate for $\sqrt{r}$, so its error does not cancel the singular potential, and the energies would converge only logarithmically with the number of grid points. The effective potential is therefore matched to the grid. The lowest state of a free particle in a cylinder of radius $R$ is $\phi=\text{sgn}(r)\sqrt{|r|}J_0(\kappa r)$, where $\kappa=j_{0,1}/R$ and $j_{0,1}$ is the first zero of the Bessel function $J_0$. It has the kinetic energy $\kappa^2/(2\mu_r)$, and requiring the same energy from the kinetic energy operator $\hat{T}_r$ of the grid replaces the effective potential at every grid point $r_j$ by

$$
-\frac{1}{8\mu_rr_j^2}\rightarrow\frac{\kappa^2}{2\mu_r}-\frac{(\hat{T}_r\phi)_j}{\phi_j}
$$

without any adjustable parameter. All regular functions have the same form near the axis, so the errors decrease with the square of the grid spacing. The matched potential is a part of the kinetic energy, to which its expectation value is added. The time step must resolve the largest radial kinetic energy $\pi^2/(2\mu_r\Delta r^2)$ of the grid, which requires approximately $\Delta t<2\mu_r\Delta r^2/\pi$. The matched potential grows as $1/\Delta r^2$ next to the axis, so the error of the splitting depends on the ratio $\Delta t/(\mu_r\Delta r^2)$ and decreases with its square in real time. It does not vanish when only the grid is refined, and a converged result requires that this ratio is decreased together with the grid spacing.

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

where $V_{ab}(r)$ already contains the factor $1/(\mu r^2)$, the sign, and the parity factors of the electronic matrix elements $\langle a|\hat{L}_\pm|b\rangle$, so that the potential stays real and symmetric. The factor $\sqrt{J(J+1)-\Omega(\Omega\pm1)}$ reduces to this form only for couplings between states with $\Omega=0$ and $\Omega=1$, such as $\Sigma$ and $\Pi$, and the diagonal barrier neglects the $-\Omega^2$ term of states with nonzero $\Omega$. All off-diagonal elements are scaled, so the potential cannot combine rotational with other couplings, and for $J=0$ the states decouple. The partial-wave expansion of the integral cross section then reads

$$
\sigma(E)=\frac{\pi}{k^2}\sum_{J=0}^{J_{\max}}(2J+1)P_J(E),\quad k^2=2\mu E
$$

with the collision energy $E$ measured from the reactant threshold. When only every $\Delta J$-th partial wave is propagated, the sum over $J$ is evaluated by the trapezoidal rule. The series converges once the centrifugal barrier at the barrier position $r_{\text{peak}}$ exceeds the largest available energy, which gives the classical estimate $J_{\max}\approx k_{\max}r_{\text{peak}}$ for the maximum relevant wavenumber $k_{\max}$ above the barrier. zinq locates $r_{\text{peak}}$ by following the potential of the initial state from the initial position toward the interaction region up to the classical turning point at the largest energy and takes the most restrictive barrier passed on the way. Without a barrier, as for purely repulsive potentials, the initial position $r_0$ replaces $r_{\text{peak}}$, since every partial wave whose centrifugal barrier at $r_0$ lies below the energy can enter the interaction region.
