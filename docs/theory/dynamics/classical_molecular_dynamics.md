# Classical Molecular Dynamics

## Algorithmic Overview

Classical molecular dynamics moves the nuclei as classical particles. The initial positions and momenta of an ensemble of trajectories are drawn from a Maxwell–Boltzmann or Wigner distribution around a reference geometry. Each trajectory is then propagated by the velocity Verlet integrator. The forces are the gradient of a potential energy surface, which comes from an ab initio method or an analytic model. A thermostat can couple the trajectories to a heat bath. The nonadiabatic methods of the following pages use the same scheme with different forces. The output contains the positions, momenta, energies, and state populations of every trajectory over time and their averages over the ensemble.

## Theoretical Derivation

### Notation

Nuclei $A$ have masses $M_A$, positions $\mathbf{R}_A$, and momenta $\mathbf{P}_A$. Collected into $3N$-vectors, they form $\mathbf{R}$ and $\mathbf{P}$, with the diagonal mass matrix $\mathbf{M}$ and the force $\mathbf{F}=-\nabla_\mathbf{R}V$. For model potentials, $\mathbf{R}$ are generalized coordinates with their own masses. $k_B$ is the Boltzmann constant and $\Delta t$ the time step.

### Classical Nuclear Equations of Motion

Within the Born–Oppenheimer approximation, the nuclei move on the potential $V(\mathbf{R})=E_{\text{el}}(\mathbf{R})$ of one electronic state. In the classical limit, the nuclei follow Hamilton's equations for the Hamiltonian $H=\frac{1}{2}\mathbf{P}^T\mathbf{M}^{-1}\mathbf{P}+V(\mathbf{R})$,

$$
\dot{\mathbf{R}}=\mathbf{M}^{-1}\mathbf{P},\quad\dot{\mathbf{P}}=-\nabla_\mathbf{R}V(\mathbf{R})=\mathbf{F}(\mathbf{R})
$$

which conserve $H$ and the phase-space volume. For a diabatic model Hamiltonian $\mathbf{V}(\mathbf{R})$ with eigenvectors $\mathbf{U}$, the adiabatic force on state $k$ follows from the Hellmann–Feynman theorem, $\partial E_k/\partial R=\left[\mathbf{U}^T(\partial\mathbf{V}/\partial R)\mathbf{U}\right]_{kk}$.

### Velocity Verlet Integrator

The Liouville operator of Hamilton's equations splits into a kick $\mathcal{L}_P=\mathbf{F}\cdot\nabla_\mathbf{P}$ and a drift $\mathcal{L}_R=\mathbf{M}^{-1}\mathbf{P}\cdot\nabla_\mathbf{R}$, each exactly integrable. The symmetric Trotter factorization

$$
e^{\Delta t(\mathcal{L}_R+\mathcal{L}_P)}=e^{\frac{\Delta t}{2}\mathcal{L}_P}e^{\Delta t\mathcal{L}_R}e^{\frac{\Delta t}{2}\mathcal{L}_P}+\mathcal{O}(\Delta t^3)
$$

gives the velocity Verlet scheme

$$
\mathbf{P}_{n+\frac{1}{2}}=\mathbf{P}_n+\frac{\Delta t}{2}\mathbf{F}(\mathbf{R}_n),\quad\mathbf{R}_{n+1}=\mathbf{R}_n+\Delta t\mathbf{M}^{-1}\mathbf{P}_{n+\frac{1}{2}},\quad\mathbf{P}_{n+1}=\mathbf{P}_{n+\frac{1}{2}}+\frac{\Delta t}{2}\mathbf{F}(\mathbf{R}_{n+1})
$$

Each part is the exact solution for a part of the Hamiltonian, so the scheme is symplectic and time-reversible. It conserves a slightly different Hamiltonian, which deviates from $H$ by $\mathcal{O}(\Delta t^2)$. The energy error therefore stays bounded and does not grow with time.

### Maxwell–Boltzmann Sampling

The canonical momentum distribution factorizes into independent Gaussians,

$$
\rho(\mathbf{P}_A)=\left(2\pi M_Ak_BT\right)^{-3/2}\exp\left(-\frac{\mathbf{P}_A^2}{2M_Ak_BT}\right)
$$

so every Cartesian component is drawn with zero mean and variance $M_Ak_BT$. The positions start at the reference geometry.

For molecules, the center-of-mass momentum and the rigid rotation $M_A\boldsymbol{\omega}\times(\mathbf{R}_A-\mathbf{R}_{\text{CM}})$ with $\boldsymbol{\omega}=\mathbf{I}^{-1}\mathbf{L}$ are projected out. In the mass-weighted momenta $\mathbf{M}^{-1/2}\mathbf{P}$, the sampled distribution is the same in all directions and the projection is orthogonal. The remaining $N_{\text{dof}}=3N-6$ components ($3N-5$ for a linear molecule) are therefore still Maxwell–Boltzmann distributed with $\langle E_{\text{kin}}\rangle=\frac{1}{2}N_{\text{dof}}k_BT$. A finite ensemble does not have exactly this mean energy. This is corrected by one common factor for all trajectories,

$$
\lambda=\sqrt{\frac{N_{\text{dof}}k_BT}{2\bar{E}_{\text{kin}}}},\quad\bar{E}_{\text{kin}}=\frac{1}{N_{\text{traj}}}\sum_{k=1}^{N_{\text{traj}}}E_{\text{kin},k}
$$

which preserves the canonical relative fluctuations $\sqrt{2/N_{\text{dof}}}$ of the individual trajectories.

### Wigner Sampling

Quantum nuclear delocalization and zero-point energy are included by sampling the Wigner quasiprobability distribution of the vibrational state. The harmonic expansion around the reference geometry decouples into normal modes $Q_k$ with frequencies $\omega_k$ (see [vibrational frequency analysis](../molecular_properties/vibrational_frequency_analysis.md)). The thermal Wigner function of a harmonic oscillator is a Gaussian,

$$
\rho_{\text{W}}(Q_k,P_k)=\frac{1}{2\pi\sigma_{Q,k}\sigma_{P,k}}\exp\left(-\frac{Q_k^2}{2\sigma_{Q,k}^2}-\frac{P_k^2}{2\sigma_{P,k}^2}\right)
$$

with the variances

$$
\sigma_{Q,k}^2=\frac{\hbar}{2\omega_k}\coth\frac{\hbar\omega_k}{2k_BT},\quad\sigma_{P,k}^2=\frac{\hbar\omega_k}{2}\coth\frac{\hbar\omega_k}{2k_BT}
$$

which reduce to the ground-state widths $\hbar/(2\omega_k)$ and $\hbar\omega_k/2$ at $T=0$ and to the classical widths $k_BT/\omega_k^2$ and $k_BT$ for $k_BT\gg\hbar\omega_k$. The sampled mass-weighted normal coordinates are transformed to Cartesian space by the normal-mode matrix $\mathbf{L}$,

$$
\mathbf{R}=\mathbf{R}_0+\mathbf{M}^{-1/2}\mathbf{L}\mathbf{Q},\quad\mathbf{P}=\mathbf{M}^{1/2}\mathbf{L}\mathbf{P}_Q
$$

where only real vibrational modes are sampled. For a model potential with Gaussian widths $\gamma_k=M_k\omega_k/\hbar$ given directly in its coordinates, the variances are $\sigma_{R,k}^2=1/(2\gamma_k)$ and $\sigma_{P,k}^2=\hbar^2\gamma_k/2$.

### Berendsen Thermostat

With the instantaneous temperature $k_BT_{\text{inst}}=2E_{\text{kin}}/N_{\text{dof}}$, the Berendsen thermostat scales the momenta by

$$
\lambda=\sqrt{\max\left(0,1+\frac{\Delta t}{\tau}\left(\frac{T_{\text{target}}}{T_{\text{inst}}}-1\right)\right)}
$$

Since $E_{\text{kin}}\propto\lambda^2$, one application changes the temperature by $\frac{\Delta t}{\tau}(T_{\text{target}}-T_{\text{inst}})$, a discretization of

$$
\frac{dT_{\text{inst}}}{dt}=\frac{T_{\text{target}}-T_{\text{inst}}}{\tau}
$$

so the temperature relaxes exponentially with time constant $\tau$. The scheme is deterministic, damps the canonical fluctuations $\langle\delta E_{\text{kin}}^2\rangle=\frac{1}{2}N_{\text{dof}}(k_BT)^2$, and does not sample the canonical ensemble.

### Langevin Thermostat

The Langevin equation adds friction and a stochastic force,

$$
\dot{\mathbf{P}}_A=\mathbf{F}_A-\gamma\mathbf{P}_A+\boldsymbol{\xi}_A(t),\quad\langle\xi_{A\alpha}(t)\xi_{B\beta}(t')\rangle=2\gamma M_Ak_BT\delta_{AB}\delta_{\alpha\beta}\delta(t-t')
$$

where the fluctuation–dissipation relation makes the canonical distribution stationary. The friction and noise part alone is an Ornstein–Uhlenbeck process whose exact solution over a time interval $h$ is

$$
\mathbf{P}_A(t+h)=c\,\mathbf{P}_A(t)+\sqrt{(1-c^2)M_Ak_BT}\,\boldsymbol{\zeta},\quad c=e^{-\gamma h}
$$

with $\boldsymbol{\zeta}$ a vector of standard normal variates. Splitting the Langevin generator symmetrically into Ornstein–Uhlenbeck half steps of $h=\Delta t/2$ around the velocity Verlet step gives a second-order, time-symmetric integrator that samples the canonical distribution up to discretization error. For molecules, the noise also creates rigid translation and rotation, which are projected out after each half step. The projection is orthogonal in the mass-weighted momenta, so the canonical distribution of the $N_{\text{dof}}$ internal degrees of freedom does not change.
