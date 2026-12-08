# Complete Active Space Self-Consistent Field

## Algorithmic Overview

The Hartree–Fock orbitals, or the projected orbitals of a nearby geometry, are partitioned into doubly occupied core, partially occupied active, and empty virtual orbitals. Each macroiteration transforms the integrals to the current orbitals, solves the CAS-CI problem for the requested states, builds the state-averaged one- and two-particle density matrices, and evaluates the generalized Fock matrix and the orbital gradient. A rotation is then computed from the orbital Hessian and applied to the coefficients by a Cayley transform. The cycle stops when the state-averaged energy and the orbital gradient are converged, yielding the optimized orbitals $\mathbf{C}$, the CI vectors $\mathbf{c}_K$, and the state energies $E_K$, and optionally their nuclear gradients and nonadiabatic couplings.

## Theoretical Derivation

### Notation

Real orthonormal spatial molecular orbitals are labelled $i,j$ for the $n_{\text{core}}$ core orbitals, $u,v,x,y$ for the $n_{\text{act}}$ active orbitals, $a,b$ for the virtual orbitals, and $p,q,r,s$ in general. Molecular integrals are $h_{pq}$ and $(pq|rs)$ in chemists' notation. The singlet excitation operator is $\hat{E}_{pq}=\sum_\sigma a_{p\sigma}^\dagger a_{q\sigma}$. Spin is summed in all densities.

### Wavefunction

The CASSCF wavefunction of state $K$ is a linear combination of all determinants with a doubly occupied core, an empty virtual space, and $N_{\text{act}}$ electrons distributed over the active orbitals at fixed $M_S$,

$$
|\Psi_K\rangle=\sum_Ic_{IK}|\Phi_I\rangle
$$

and both the CI coefficients and the orbitals are optimized. Because the CAS is complete, the energy is invariant to rotations within the core, the active, and the virtual spaces: an active–active rotation is a linear transformation of the active orbitals and can be absorbed exactly into the CI coefficients. The non-redundant orbital parameters are therefore the core–active, core–virtual, and active–virtual rotations.

### Reduced Density Matrices and Energy

The spin-summed one- and two-particle density matrices of state $K$ are

$$
D_{pq}=\langle\Psi_K|\hat{E}_{pq}|\Psi_K\rangle,\quad d_{pqrs}=\langle\Psi_K|\hat{E}_{pq}\hat{E}_{rs}-\delta_{qr}\hat{E}_{ps}|\Psi_K\rangle
$$

so that $\hat{H}=\sum_{pq}h_{pq}\hat{E}_{pq}+\frac{1}{2}\sum_{pqrs}(pq|rs)(\hat{E}_{pq}\hat{E}_{rs}-\delta_{qr}\hat{E}_{ps})+V_{\text{NN}}$ gives $E_K=\sum_{pq}h_{pq}D_{pq}+\frac{1}{2}\sum_{pqrs}(pq|rs)d_{pqrs}+V_{\text{NN}}$. With a doubly occupied core, $D_{ij}=2\delta_{ij}$, $D_{iu}=0$, and the core parts of $\mathbf{d}$ factorize into products of $\mathbf{D}$. Defining the inactive Fock matrix

$$
F_{pq}^{\text{I}}=h_{pq}+\sum_i\left[2(pq|ii)-(pi|iq)\right]
$$

the energy reduces to an expression in which only active densities appear,

$$
E_K=\sum_i\left(h_{ii}+F_{ii}^{\text{I}}\right)+\sum_{uv}F_{uv}^{\text{I}}D_{uv}+\frac{1}{2}\sum_{uvxy}(uv|xy)d_{uvxy}+V_{\text{NN}}
$$

The CI problem is therefore a CI in the active space with the one-electron operator $\mathbf{F}^{\text{I}}$ and the constant core energy.

### State Averaging

For $n_{\text{state}}$ states with weights $w_K\ge0$ and $\sum_Kw_K=1$, the orbitals are optimized for the state-averaged energy

$$
E_{\text{SA}}=\sum_Kw_KE_K
$$

which depends on the orbitals only through the averaged densities $\bar{\mathbf{D}}=\sum_Kw_K\mathbf{D}^K$ and $\bar{\mathbf{d}}=\sum_Kw_K\mathbf{d}^K$. The CI vectors are the lowest eigenvectors of the active Hamiltonian, which makes $E_{\text{SA}}$ stationary with respect to CI variations that preserve orthonormality.

### Orbital Gradient

Orbitals are varied by an orthogonal transformation $\mathbf{C}\to\mathbf{C}\exp(\boldsymbol{\kappa})$ with $\boldsymbol{\kappa}=-\boldsymbol{\kappa}^T$, so that to first order $\phi_q\to\phi_q+\sum_p\kappa_{pq}\phi_p$. Inserting the transformed integrals $h_{pq}\to h_{pq}+\sum_r(\kappa_{rp}h_{rq}+\kappa_{rq}h_{pr})$, and analogously for each index of $(pq|rs)$, into the energy at fixed densities, and collecting the terms linear in $\kappa_{pq}$, defines the generalized Fock matrix

$$
F_{pq}=\sum_rD_{qr}h_{pr}+\sum_{rst}d_{qrst}(pr|st)
$$

in which the second index carries the density. The derivative with respect to the independent parameter $\kappa_{pq}$ is

$$
g_{pq}=\frac{\partial E}{\partial\kappa_{pq}}\bigg|_{\boldsymbol{\kappa}=\mathbf{0}}=2\left(F_{pq}-F_{qp}\right)
$$

With the core structure of the densities, the columns of $\mathbf{F}$ become

$$
F_{pi}=2\left(F_{pi}^{\text{I}}+F_{pi}^{\text{A}}\right),\quad F_{pu}=\sum_vF_{pv}^{\text{I}}D_{vu}+\sum_{vxy}(pv|xy)d_{uvxy},\quad F_{pa}=0
$$

where the active Fock matrix is $F_{pq}^{\text{A}}=\sum_{uv}D_{uv}\left[(pq|uv)-\frac{1}{2}(pu|vq)\right]$. The generalized Brillouin theorem states that the energy is stationary in the orbitals when $g_{pq}=0$ for all non-redundant pairs.

### Newton Step and Augmented Hessian

Expanding the energy to second order in the non-redundant parameters $\boldsymbol{\kappa}$ gives $E(\boldsymbol{\kappa})\approx E+\mathbf{g}^T\boldsymbol{\kappa}+\frac{1}{2}\boldsymbol{\kappa}^T\mathbf{A}\boldsymbol{\kappa}$. Here $\mathbf{A}$ is the orbital Hessian at fixed densities, obtained by differentiating $\mathbf{g}$ once more with respect to $\boldsymbol{\kappa}$ through the rotated integrals. The Newton step $\boldsymbol{\kappa}=-\mathbf{A}^{-1}\mathbf{g}$ is unreliable when $\mathbf{A}$ is not positive definite. The augmented Hessian method instead takes the lowest eigenvector of

$$
\begin{pmatrix}\mathbf{A}&\mathbf{g}\\\mathbf{g}^T&0\end{pmatrix}\begin{pmatrix}\boldsymbol{\kappa}\\1\end{pmatrix}=\epsilon\begin{pmatrix}\boldsymbol{\kappa}\\1\end{pmatrix}
$$

which yields $(\mathbf{A}-\epsilon\mathbf{I})\boldsymbol{\kappa}=-\mathbf{g}$ with $\epsilon\le0$, a level-shifted Newton step that always points downhill and reduces to the Newton step as $\mathbf{g}\to\mathbf{0}$ when $\mathbf{A}$ is positive definite. In the diagonal approximation, the Hessian elements become differences of diagonal Fock elements weighted by occupations, $A_{ai,ai}\approx4(F_{aa}-F_{ii})$, $A_{au,au}\approx2D_{uu}(F_{aa}-F_{uu})$, and $A_{ui,ui}\approx2(2-D_{uu})(F_{uu}-F_{ii})$, where the diagonal Fock elements are those of $\mathbf{F}^{\text{I}}+\mathbf{F}^{\text{A}}$.

### Cayley Transform

The exponential is replaced by the Cayley transform

$$
\mathbf{U}=\left(\mathbf{I}-\frac{1}{2}\boldsymbol{\kappa}\right)^{-1}\left(\mathbf{I}+\frac{1}{2}\boldsymbol{\kappa}\right),\quad\mathbf{C}\to\mathbf{C}\mathbf{U}
$$

which is exactly orthogonal for antisymmetric $\boldsymbol{\kappa}$, because $\mathbf{I}\pm\frac{1}{2}\boldsymbol{\kappa}$ commute and $(\mathbf{I}+\frac{1}{2}\boldsymbol{\kappa})^T=\mathbf{I}-\frac{1}{2}\boldsymbol{\kappa}$. It agrees with $\exp(\boldsymbol{\kappa})$ through second order, so the orthonormality of the orbitals is preserved without reorthogonalization.

### State-Averaged Gradients and CP-MCSCF

For a single state the energy is stationary in all parameters, and its nuclear derivative is the derivative of the integrals contracted with the densities and the generalized Fock matrix. For state averaging, the gradient of an individual state $E_K$ requires the response of the parameters, because they make $E_{\text{SA}}$ stationary but not $E_K$. The Lagrangian

$$
\mathcal{L}_K=E_K+\sum_{pq}z_{pq}g_{pq}^{\text{SA}}+\sum_{I<J}z_{IJ}\langle\Psi_I|\hat{H}|\Psi_J\rangle
$$

is made stationary with respect to all orbital and CI parameters. In the basis of CI eigenvectors, the CI–CI block of the SA Hessian is diagonal, with elements $2(w_I-w_J)(E_J-E_I)$ for the rotation between eigenvectors $I$ and $J$, and the block coupling this rotation to the orbitals is $2(w_I-w_J)\mathbf{g}^{IJ}$, where $\mathbf{g}^{IJ}$ is the orbital gradient of $\langle\Psi_I|\hat{H}|\Psi_J\rangle$ evaluated with the symmetrized transition densities of $I$ and $J$. Eliminating the CI multipliers by a Schur complement yields the orbital equations

$$
\left(\mathbf{A}-\sum_{I<J}\frac{2(w_I-w_J)}{E_J-E_I}\mathbf{g}^{IJ}\mathbf{g}^{IJT}\right)\mathbf{z}=-\mathbf{g}^K
$$

where $\mathbf{g}^K$ is the orbital gradient of state $K$. The subtracted term is the second-order change of the averaged eigenvalues when the CI vectors relax under the orbital rotation, which lowers the curvature of $E_{\text{SA}}$ when the weights do not increase with energy. The CI multipliers follow as $z_{IJ}=-2(w_I-w_J)\mathbf{g}^{IJT}\mathbf{z}/(E_J-E_I)$. They enter the gradient as the relaxed CI density $\mathbf{c}_K\mathbf{c}_K^T+\frac{1}{2}\sum_{I<J}z_{IJ}(\mathbf{c}_I\mathbf{c}_J^T+\mathbf{c}_J\mathbf{c}_I^T)$, while $\mathbf{z}$ enters through the orbital term $\mathbf{z}\cdot\partial\mathbf{g}^{\text{SA}}/\partial X$.
