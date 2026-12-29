# Vibrational Frequency Analysis

## Algorithmic Overview

The vibrational frequencies follow from the Hessian, the matrix of second derivatives of the energy, at a stationary geometry. The Hessian is mass-weighted, and the rigid translations and rotations are projected out. Diagonalizing the resulting matrix gives the harmonic frequencies $\omega_k$ and the normal modes. The frequencies then enter the partition function at temperature $T$ and pressure $P$, in which the molecule is an ideal-gas particle, a rigid rotor, and a set of harmonic oscillators. This yields the zero-point energy, the thermal corrections to the internal energy, enthalpy, and Gibbs free energy, and the entropy.

## Theoretical Derivation

### Notation

Atoms are labelled $A,B$ with masses $M_A$ and Cartesian components $\alpha,\beta\in\{x,y,z\}$. The Cartesian Hessian at the reference geometry $\mathbf{x}_0$ is $H_{A\alpha,B\beta}=\partial^2E/\partial x_{A\alpha}\partial x_{B\beta}$, and $\mathbf{M}$ is the diagonal $3N\times3N$ matrix of atomic masses. Atomic units are used throughout.

### Finite Difference Hessian

The Hessian is evaluated by central finite differences with the step $h$ along the Cartesian unit vectors $\mathbf{e}_a$. The `numeric` variant differentiates the energy twice,

$$
H_{aa}=\frac{E(\mathbf{x}_0+h\mathbf{e}_a)-2E(\mathbf{x}_0)+E(\mathbf{x}_0-h\mathbf{e}_a)}{h^2},\qquad H_{ab}=\frac{E_{++}-E_{+-}-E_{-+}+E_{--}}{4h^2},
$$

where $E_{\pm\pm}=E(\mathbf{x}_0\pm h\mathbf{e}_a\pm h\mathbf{e}_b)$, which costs $2\cdot3N+4\binom{3N}{2}$ energies. The `seminumeric` variant differentiates the analytic gradient $\mathbf{g}$ once,

$$
H_{ab}=\frac{g_b(\mathbf{x}_0+h\mathbf{e}_a)-g_b(\mathbf{x}_0-h\mathbf{e}_a)}{2h},
$$

and symmetrizes the result as $\frac{1}{2}(\mathbf{H}+\mathbf{H}^T)$, which costs only $2\cdot3N$ gradients.

The default step of both variants, 1e-3 bohr, is a compromise between two errors. The truncation error of the central differences grows as $h^2$. The convergence error of the displaced calculations is amplified as $1/h$ for gradients and $1/h^2$ for energies. To compensate for this, their convergence threshold is tightened in proportion to $h$ and $h^2$, respectively.

For stiff or strongly anharmonic modes, as in excited states of multistate methods, the truncation error is visible already at 5e-3 bohr. The frequencies of such states should be checked by repeating the calculation with a smaller step.

### Harmonic Nuclear Motion

Expanding the potential to second order around a stationary point, where $\mathbf{g}=\mathbf{0}$, gives the classical Lagrangian of the displacements $\boldsymbol{\xi}=\mathbf{x}-\mathbf{x}_0$,

$$
L=\frac{1}{2}\dot{\boldsymbol{\xi}}^T\mathbf{M}\dot{\boldsymbol{\xi}}-\frac{1}{2}\boldsymbol{\xi}^T\mathbf{H}\boldsymbol{\xi}
$$

with the equations of motion $\mathbf{M}\ddot{\boldsymbol{\xi}}=-\mathbf{H}\boldsymbol{\xi}$. The mass-weighted coordinates $\boldsymbol{\eta}=\mathbf{M}^{1/2}\boldsymbol{\xi}$ reduce the kinetic energy to $\frac{1}{2}\dot{\boldsymbol{\eta}}^T\dot{\boldsymbol{\eta}}$ and turn the equations of motion into $\ddot{\boldsymbol{\eta}}=-\tilde{\mathbf{H}}\boldsymbol{\eta}$ with the mass-weighted Hessian

$$
\tilde{\mathbf{H}}=\mathbf{M}^{-1/2}\mathbf{H}\mathbf{M}^{-1/2},\quad\tilde{H}_{A\alpha,B\beta}=\frac{H_{A\alpha,B\beta}}{\sqrt{M_AM_B}}
$$

### Normal Modes

$\tilde{\mathbf{H}}$ is real and symmetric, so it has an orthonormal eigenbasis, $\tilde{\mathbf{H}}\mathbf{L}=\mathbf{L}\boldsymbol{\Lambda}$. The normal coordinates $\mathbf{Q}=\mathbf{L}^T\boldsymbol{\eta}$ decouple the motion into independent oscillators,

$$
\ddot{Q}_k=-\lambda_kQ_k,\quad\omega_k=\sqrt{\lambda_k}
$$

A negative eigenvalue corresponds to a direction of negative curvature, a saddle point of the potential energy surface. It is reported as an imaginary frequency, written as $\omega_k=-\sqrt{|\lambda_k|}$. The Cartesian displacement pattern of mode $k$ is $\mathbf{M}^{-1/2}\mathbf{l}_k$, and wavenumbers follow as $\tilde{\nu}_k=\omega_k/(2\pi c)$.

### Removal of Rigid-Body Motion

The energy is invariant to rigid translations and rotations, so the exact Hessian has a null space spanned by the six (five for a linear molecule) rigid displacements. Numerical Hessians, however, mix these directions with the vibrations. With the coordinates $\mathbf{r}_A$ relative to the center of mass and the principal axes $\mathbf{a}_k$ of the inertia tensor $\mathbf{I}=\sum_AM_A(r_A^2\mathbf{1}-\mathbf{r}_A\mathbf{r}_A^T)$, the rigid displacements in mass-weighted coordinates are

$$
\mathbf{t}_\alpha=\left(\sqrt{M_A}\mathbf{e}_\alpha\right)_A,\quad\mathbf{r}_k=\left(\sqrt{M_A}\,\mathbf{a}_k\times\mathbf{r}_A\right)_A
$$

These vectors are all orthogonal to each other, the translations with $\|\mathbf{t}_\alpha\|^2=\sum_AM_A$ and the rotations about the principal axes with $\|\mathbf{r}_k\|^2=I_k$. Translations are orthogonal to rotations because the origin is the center of mass. A rotation is included only if its principal moment $I_k$ does not vanish, which removes the rotation about the axis of a linear molecule. With $\mathbf{U}$ the orthonormalized rigid vectors, the projector $\mathbf{P}=\mathbf{1}-\mathbf{U}\mathbf{U}^T$ yields the projected Hessian

$$
\tilde{\mathbf{H}}^{\text{proj}}=\mathbf{P}\tilde{\mathbf{H}}\mathbf{P}
$$

whose rigid eigenvalues are exactly zero and whose remaining $3N-6$ or $3N-5$ eigenpairs are the vibrations.

### Partition Function

In the ideal-gas, rigid-rotor, harmonic-oscillator (RRHO) approximation, the molecular partition function factorizes as $q=q_{\text{trans}}q_{\text{rot}}q_{\text{vib}}q_{\text{elec}}$. Every thermodynamic quantity is then a sum of independent contributions. Per molecule, they are obtained from $U=k_BT^2\partial\ln q/\partial T$ and $S=k_B\ln q+U/T$. The molecules of a gas are indistinguishable, which adds $k_B(1-\ln\mathcal{N})$ to the entropy for $\mathcal{N}$ molecules in Stirling's approximation. This term is included in the translational entropy.

### Translation

For a particle of total mass $M$ in a box of volume $V$, the continuum limit of the particle-in-a-box levels gives

$$
q_{\text{trans}}=\left(\frac{2\pi Mk_BT}{h^2}\right)^{3/2}V
$$

so that $U_{\text{trans}}=\frac{3}{2}k_BT$. With $V=k_BT/P$ for one molecule of an ideal gas and Stirling's approximation, the Sackur–Tetrode entropy is

$$
S_{\text{trans}}=k_B\left[\ln\left(\left(\frac{2\pi Mk_BT}{h^2}\right)^{3/2}\frac{k_BT}{P}\right)+\frac{5}{2}\right]
$$

### Rotation

In the high-temperature limit of the rigid rotor, the partition function of a linear molecule with moment of inertia $I$ and of a nonlinear molecule with principal moments $I_A,I_B,I_C$ are

$$
q_{\text{rot}}^{\text{lin}}=\frac{8\pi^2Ik_BT}{\sigma h^2},\quad q_{\text{rot}}^{\text{nl}}=\frac{\sqrt{\pi}}{\sigma}\left(\frac{8\pi^2k_BT}{h^2}\right)^{3/2}\sqrt{I_AI_BI_C}
$$

where the symmetry number $\sigma$ counts the orientations that look the same after a proper rotation. Unless given explicitly, it is detected from the geometry. The program tries the rotations that move the atom farthest from the center of mass, and a second atom off its axis, onto atoms of the same elements. It counts the rotations that map every atom onto an equivalent atom within 0.05 Bohr. A linear molecule has $\sigma=2$ if it is centrosymmetric and $\sigma=1$ otherwise.

Since $q_{\text{rot}}\propto T$ or $T^{3/2}$, $U_{\text{rot}}=k_BT$ or $\frac{3}{2}k_BT$, and

$$
S_{\text{rot}}^{\text{lin}}=k_B\left(\ln q_{\text{rot}}+1\right),\quad S_{\text{rot}}^{\text{nl}}=k_B\left(\ln q_{\text{rot}}+\frac{3}{2}\right)
$$

A single atom has no rotational contribution.

### Vibration

Measuring the energy of each oscillator from the bottom of the well, the levels $\varepsilon_k(n+\frac{1}{2})$ with $\varepsilon_k=\hbar\omega_k$ give the geometric series

$$
q_{\text{vib}}=\prod_k\frac{e^{-x_k/2}}{1-e^{-x_k}},\quad x_k=\frac{\varepsilon_k}{k_BT}
$$

Differentiation separates the zero-point energy from the thermal part,

$$
E_{\text{ZPVE}}=\frac{1}{2}\sum_k\varepsilon_k,\quad U_{\text{vib}}=\sum_k\frac{\varepsilon_k}{e^{x_k}-1},\quad S_{\text{vib}}=k_B\sum_k\left[\frac{x_k}{e^{x_k}-1}-\ln\left(1-e^{-x_k}\right)\right]
$$

where the sums run over the real vibrational frequencies only.

### Electronic Contribution and State Functions

For a non-degenerate spatial ground state well separated from excited states, $q_{\text{elec}}$ equals the spin degeneracy $2S+1$, which contributes only the entropy $S_{\text{elec}}=k_B\ln(2S+1)$. The thermal corrections are

$$
E_{\text{corr}}=E_{\text{ZPVE}}+U_{\text{trans}}+U_{\text{rot}}+U_{\text{vib}},\quad H_{\text{corr}}=E_{\text{corr}}+k_BT,\quad G_{\text{corr}}=H_{\text{corr}}-TS
$$

where $k_BT=PV$ per molecule of an ideal gas and $S=S_{\text{trans}}+S_{\text{rot}}+S_{\text{vib}}+S_{\text{elec}}$. Adding the electronic energy $E_{\text{el}}$ gives the zero-point corrected energy $E_{\text{el}}+E_{\text{ZPVE}}$, the internal energy $E_{\text{el}}+E_{\text{corr}}$, the enthalpy $E_{\text{el}}+H_{\text{corr}}$, and the Gibbs free energy $E_{\text{el}}+G_{\text{corr}}$.
