# Complete Active Space Self-Consistent Field

## Algorithmic Overview

The Hartree–Fock orbitals, or the projected orbitals of a nearby geometry, are partitioned into doubly occupied core, partially occupied active, and empty virtual orbitals, either by orbital energy or, for the Hartree–Fock start, with user-selected orbitals in the active space, half as many occupied ones as active electrons, and the remaining occupied ones in the core. Each macroiteration transforms the integrals to the current orbitals, solves the CAS-CI problem for the requested states, builds the state-averaged one- and two-particle density matrices, and evaluates the generalized Fock matrix and the orbital gradient. A rotation is then computed from the augmented orbital Hessian, whose lowest eigenvector is approximated by a Davidson solver from Hessian–vector products without storing the Hessian, limited to a trust radius, and applied to the coefficients by a Cayley transform. The CAS-CI problem is solved again in the rotated orbitals, and the step is shortened until the state-averaged energy does not rise beyond a small tolerance set by rounding errors, as detailed in the trust-region section. The cycle stops when the state-averaged energy and the orbital gradient are converged, which establishes a stationary point that the stability analysis tests for being a local minimum, yielding the optimized orbitals $\mathbf{C}$, the CI vectors $\mathbf{c}_K$, and the state energies $E_K$, and optionally their nuclear gradients and nonadiabatic couplings.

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

Expanding the energy to second order in the non-redundant parameters $\boldsymbol{\kappa}$ gives the quadratic model

$$
E(\boldsymbol{\kappa})\approx E+\mathbf{g}^T\boldsymbol{\kappa}+\frac{1}{2}\boldsymbol{\kappa}^T\mathbf{A}\boldsymbol{\kappa}
$$

in which $\mathbf{A}$ is the orbital Hessian at fixed densities. The Newton step $\boldsymbol{\kappa}=-\mathbf{A}^{-1}\mathbf{g}$ is unreliable when $\mathbf{A}$ is not positive definite. The augmented Hessian method instead takes an eigenvector of

$$
\begin{pmatrix}\mathbf{A}&\mathbf{g}\\\mathbf{g}^T&0\end{pmatrix}\begin{pmatrix}\mathbf{x}\\x_0\end{pmatrix}=\epsilon\begin{pmatrix}\mathbf{x}\\x_0\end{pmatrix}
$$

with the lowest eigenvalue that the iterative solver finds and sets $\boldsymbol{\kappa}=\mathbf{x}/x_0$, which yields $(\mathbf{A}-\epsilon\mathbf{I})\boldsymbol{\kappa}=-\mathbf{g}$ with $\epsilon\le0$, because the unit vector of the last component already gives the Rayleigh quotient $0$. The division is undefined for an eigenvector with $x_0=0$, a pure orbital direction orthogonal to $\mathbf{g}$, and the step then falls back to the diagonal step described below. An iterative solver can also miss a lower eigenvalue whose eigenvector has no overlap with its subspace, so the eigenvalue found is the lowest one reachable from the start vectors rather than a certified global minimum. For an exact eigenvector this is a level-shifted Newton step that points downhill, since $\mathbf{g}^T\boldsymbol{\kappa}=\epsilon$, and reduces to the Newton step as $\mathbf{g}\to\mathbf{0}$ when $\mathbf{A}$ is positive definite. The Davidson solver below may stop with an unconverged Ritz vector, for which these identities hold only up to its residual, so the step direction, its slope, and its curvature are checked with an explicit Hessian–vector product instead of being inferred from $\epsilon$. When $\mathbf{A}$ has a negative eigenvalue whose eigenvector is nearly orthogonal to $\mathbf{g}$, $x_0$ is tiny and its sign, inherited from the residual of the iterative solution, is unreliable, so $\boldsymbol{\kappa}$ is negated whenever the computed $\mathbf{g}^T\boldsymbol{\kappa}$ is positive, which keeps the step on the descending side of the negative curvature.

### Orbital Hessian–Vector Product

The Hessian is never stored. Its product with a trial vector is obtained by differentiating the orbital gradient along the whole rotation $\boldsymbol{\kappa}$ at once. To first order the integrals change by the one-index transformation

$$
\tilde{h}_{pq}=\sum_r\left(\kappa_{rp}h_{rq}+\kappa_{rq}h_{pr}\right),\quad\tilde{B}_{pq}^P=\sum_r\left(\kappa_{rp}B_{rq}^P+\kappa_{rq}B_{pr}^P\right)
$$

where $B_{pq}^P$ are the density-fitted three-index integrals with $(pq|rs)=\sum_PB_{pq}^PB_{rs}^P$, so that $(pq|rs)$ changes by $\sum_P\left(\tilde{B}_{pq}^PB_{rs}^P+B_{pq}^P\tilde{B}_{rs}^P\right)$. Without density fitting, each of the four indices of $(pq|rs)$ is transformed in the same way. Inserting these first-order integrals into the generalized Fock matrix at fixed densities gives its directional derivative $\tilde{\mathbf{F}}$, and the derivative of the gradient evaluated in the rotated orbitals is $2(\tilde{F}_{pq}-\tilde{F}_{qp})$. This derivative is not symmetric in the two rotations. Because $\exp(\boldsymbol{\kappa}+\boldsymbol{\delta})=\exp(\boldsymbol{\kappa})\exp(\boldsymbol{\delta}-\frac{1}{2}[\boldsymbol{\kappa},\boldsymbol{\delta}]+\ldots)$, the second derivative of the energy equals it minus the term $\frac{1}{2}\sum_{p>q}g_{pq}[\boldsymbol{\kappa},\boldsymbol{\delta}]_{pq}$, which is antisymmetric in $\boldsymbol{\kappa}$ and $\boldsymbol{\delta}$. Removing it yields the symmetric Hessian–vector product

$$
(\mathbf{A}\boldsymbol{\kappa})_{pq}=2\left(\tilde{F}_{pq}-\tilde{F}_{qp}\right)-\frac{1}{2}[\mathbf{g},\boldsymbol{\kappa}]_{pq}
$$

in which $\mathbf{g}$ and $\boldsymbol{\kappa}$ are the full antisymmetric matrices. The redundant core–core and virtual–virtual elements of $\mathbf{g}$ vanish identically, and the active–active elements vanish because the CI vectors are eigenvectors of the active Hamiltonian. The cost of one product is dominated by the one-index transformation of the three-index integrals, $\mathcal{O}(n_{\text{MO}}^3n_{\text{aux}})$ with density fitting, against the $n_{\text{rot}}$ generalized Fock derivatives required to form $\mathbf{A}$ explicitly.

### Davidson Solution

The eigenpair of the augmented Hessian is found by the Davidson method from these products, started from the unit vector of the last component, which guarantees that the subspace contains a vector of Rayleigh quotient $0$, together with the unit vectors of the lowest diagonal elements. The residual is preconditioned by the diagonal approximation, in which the Hessian elements become differences of diagonal Fock elements weighted by occupations, $A_{ai,ai}\approx4(F_{aa}-F_{ii})$, $A_{au,au}\approx2D_{uu}(F_{aa}-F_{uu})$, and $A_{ui,ui}\approx2(2-D_{uu})(F_{uu}-F_{ii})$, where the diagonal Fock elements are those of $\mathbf{F}^{\text{I}}+\mathbf{F}^{\text{A}}$, with magnitudes raised to at least $0.1$ so that weakly occupied active orbitals do not produce near-singular corrections, and $0$ for the last component. The iterations stop when the residual norm falls below $\max(10^{-3}\|\mathbf{g}\|,10^{-10})$, a target that stays above floating-point resolution for a vanishing gradient, or after $50$ iterations, when the lowest Ritz vector is taken as it is, because the trust region below only needs a step that lowers the energy. One additional product gives the slope $\mathbf{g}^T\boldsymbol{\kappa}$ and the curvature $\boldsymbol{\kappa}^T\mathbf{A}\boldsymbol{\kappa}$ of the step directly, so that the predicted energy change of the step scaled by $s$,

$$
\Delta E_{\text{pred}}(s)=s\mathbf{g}^T\boldsymbol{\kappa}+\frac{1}{2}s^2\boldsymbol{\kappa}^T\mathbf{A}\boldsymbol{\kappa}
$$

does not rely on the eigenvalue relations, which hold only to the accuracy of the residual. If $x_0$ vanishes, or the step is zero or not finite, the step falls back to the diagonal Newton step $\kappa_{pq}=-g_{pq}/\max(0.1,|A_{pq,pq}|)$ with the approximate diagonal elements above and each element limited to $\pm0.2$, which is a descent direction because every denominator is positive.

### Trust Region

The augmented Hessian step is scaled by $s=\min(1,h/\|\boldsymbol{\kappa}\|)$ to lie within the trust radius $h$, which starts at $0.4$ and carries over between macroiterations, while the fallback diagonal step is taken unscaled. The rotated orbitals are formed by the Cayley transform, the CAS-CI problem is solved in them, and the actual change $\Delta E$ of the state-averaged energy is compared with the rounding tolerance $\tau=8\varepsilon_{\text{mach}}\max(1,|E|)$. A step is accepted if $\Delta E\le\tau$, except for an augmented Hessian step whose predicted change satisfies $\Delta E_{\text{pred}}(s)\ge-\tau$, which is accepted if $\Delta E\le10^3\tau$. Near convergence the energy change of order $\|\mathbf{g}\|^2$ falls below the resolution of the energy, and the CAS-CI energy carries rounding errors accumulated in the integral transformation and in building the CI matrix, which can exceed the single-operation estimate $\tau$, so the strict test would reject steps that the accurate quadratic model predicts to be harmless. The factor $10^3$ is an empirical allowance for this accumulated noise rather than a derived bound, which still limits the rise and leaves convergence to the orbital gradient. A rejected step is shortened by the factor $0.7$ and tried again, with at most $20$ trials in total, and a rejected augmented Hessian step also sets $h\to\max(0.7s\|\boldsymbol{\kappa}\|,10^{-3})$, where $s\|\boldsymbol{\kappa}\|$ is the length of the rejected step. If all trials of an augmented Hessian step are rejected, the diagonal step is tried in the same way, and the calculation stops with an error only if it is rejected as well. After an accepted augmented Hessian step with $\Delta E_{\text{pred}}(s)<-\tau$, the radius is updated from the ratio $r=\Delta E/\Delta E_{\text{pred}}(s)$ following Fletcher's rules, $h\to\max(0.7h,10^{-3})$ when $r<0.25$ and $h\to\min(1.2h,1)$ when $r>0.75$. A smaller predicted change makes $r$ a ratio of rounding errors, so $h$ is then left unchanged, as it is after a fallback diagonal step, and the floor of $10^{-3}$ keeps noise near convergence from freezing the orbitals. An accepted step therefore raises the energy by at most $\tau$, or by at most $10^3\tau$ when its predicted change is below the rounding tolerance, which prevents the oscillation between two orbital sets of clearly different energy that an unchecked step can fall into, although changes within these tolerances are not excluded. The CI vectors of the accepted orbitals are reused in the next macroiteration.

### Stability Analysis

A vanishing orbital gradient is shared by minima and saddle points, and a calculation that stops at a saddle point can slide to another solution when it is restarted, so its energy cannot be differentiated reliably. Unless `stability` is set to false, the converged solution is therefore tested with the orbital Hessian that includes the relaxation of the CI vectors, $\mathbf{A}-\sum_{I<J}2(w_I-w_J)\mathbf{g}^{IJ}\mathbf{g}^{IJT}/(E_J-E_I)$, whose elements are defined in the section on state-averaged gradients. The matrix is built in full and diagonalized. If its lowest eigenvalue is above $-10^{-5}\ \text{E}_{\text{h}}$, the solution is accepted as a local minimum, which does not exclude a lower minimum elsewhere. Otherwise the orbitals are rotated along the corresponding eigenvector by $0.4$, shortened as in the trust-region section until the energy falls, and the macroiterations are repeated from there. After three such restarts a remaining saddle point is kept with a warning. The test is skipped with a warning if degenerate CI states with different weights couple to the orbitals, because the relaxation term is then undefined.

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
