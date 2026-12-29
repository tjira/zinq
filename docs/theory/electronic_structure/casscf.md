# Complete Active Space Self-Consistent Field

## Algorithmic Overview

CASSCF optimizes the molecular orbitals and the CI coefficients together. The orbitals are divided into doubly occupied core orbitals, partially occupied active orbitals, and empty virtual orbitals. The calculation starts from the Hartree–Fock orbitals or, during optimizations and dynamics, from the orbitals of a nearby geometry. By default, the active orbitals are chosen by orbital energy. When starting from Hartree–Fock, the user can select them instead. The selection must contain half as many occupied orbitals as active electrons, and the remaining occupied orbitals form the core.

The orbitals are improved in repeated cycles called macroiterations. Each macroiteration first transforms the integrals to the current orbitals and solves the CI problem in the active space (CAS-CI) for the requested states. It then builds the density matrices averaged over the states, the generalized Fock matrix, and the orbital gradient. From these, an augmented Hessian method predicts an orbital rotation that lowers the energy. The length of the rotation is limited by a trust radius, and the rotation is applied by a Cayley transform. If the energy rises, the step is shortened and tried again.

The cycle stops when the state-averaged energy and the orbital gradient are converged. A stability analysis then tests whether the solution is a local minimum. The results are the optimized orbitals $\mathbf{C}$, the CI vectors $\mathbf{c}_K$, and the state energies $E_K$. Nuclear gradients and nonadiabatic couplings can be calculated as well.

## Theoretical Derivation

### Notation

Real orthonormal spatial molecular orbitals are labelled $i,j$ for the $n_{\text{core}}$ core orbitals, $u,v,x,y$ for the $n_{\text{act}}$ active orbitals, $a,b$ for the virtual orbitals, and $p,q,r,s$ in general. Molecular integrals are $h_{pq}$ and $(pq|rs)$ in chemists' notation. The singlet excitation operator is $\hat{E}_{pq}=\sum_\sigma a_{p\sigma}^\dagger a_{q\sigma}$. Spin is summed in all densities.

### Wavefunction

The CASSCF wavefunction of state $K$ is a linear combination of all determinants with a doubly occupied core, an empty virtual space, and $N_{\text{act}}$ electrons distributed over the active orbitals at fixed $M_S$,

$$
|\Psi_K\rangle=\sum_Ic_{IK}|\Phi_I\rangle
$$

and both the CI coefficients and the orbitals are optimized. Because the active space contains all possible determinants, the energy does not change when orbitals are mixed within the core, within the active, or within the virtual space. For example, a rotation between two active orbitals can be compensated exactly by the CI coefficients. Only the core–active, core–virtual, and active–virtual rotations therefore need to be optimized. They are called non-redundant.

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

in which $\mathbf{A}$ is the orbital Hessian at fixed densities. The Newton step $\boldsymbol{\kappa}=-\mathbf{A}^{-1}\mathbf{g}$ minimizes this model only if all eigenvalues of $\mathbf{A}$ are positive, which is often not the case far from the solution. The augmented Hessian method instead takes the eigenvector with the lowest eigenvalue of

$$
\begin{pmatrix}\mathbf{A}&\mathbf{g}\\\mathbf{g}^T&0\end{pmatrix}\begin{pmatrix}\mathbf{x}\\x_0\end{pmatrix}=\epsilon\begin{pmatrix}\mathbf{x}\\x_0\end{pmatrix}
$$

and sets $\boldsymbol{\kappa}=\mathbf{x}/x_0$. The step then satisfies $(\mathbf{A}-\epsilon\mathbf{I})\boldsymbol{\kappa}=-\mathbf{g}$, which is a Newton step with the Hessian shifted by $-\epsilon$. The lowest eigenvalue is never positive, because the vector $\mathbf{x}=\mathbf{0}$, $x_0=1$ already gives the value $0$. Since $\mathbf{g}^T\boldsymbol{\kappa}=\epsilon$, the step points downhill. Close to a minimum the shift vanishes, and the ordinary Newton step is recovered.

These relations hold only for an exact eigenvector, while the iterative solver gives an approximate one. The slope and the curvature of the step are therefore calculated explicitly with one more Hessian–vector product. If the slope $\mathbf{g}^T\boldsymbol{\kappa}$ is positive, the sign of the step is reversed so that it points downhill. If $x_0=0$, the step is undefined, and the simpler diagonal step described below is used. The solver can also miss the lowest eigenvalue if its eigenvector has no overlap with the start vectors.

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

The lowest eigenvector of the augmented Hessian is found by the Davidson method, which needs only Hessian–vector products. The start vectors are the unit vector of the last component and the unit vectors of the lowest diagonal elements.

The method also needs an approximate diagonal of the Hessian. It is estimated from the diagonal elements of $\mathbf{F}^{\text{I}}+\mathbf{F}^{\text{A}}$ and the occupations as $A_{ai,ai}\approx4(F_{aa}-F_{ii})$, $A_{au,au}\approx2D_{uu}(F_{aa}-F_{uu})$, and $A_{ui,ui}\approx2(2-D_{uu})(F_{uu}-F_{ii})$, and it is $0$ for the last component. The magnitudes of the Hessian elements are raised to at least $0.1$, because nearly empty or nearly full active orbitals would otherwise lead to divisions by almost zero.

The iterations stop when the residual norm falls below $\max(10^{-3}\|\mathbf{g}\|,10^{-14})$. After $50$ iterations, the best vector found so far is used. It does not have to be exact, because the trust region below only needs a step that lowers the energy. The predicted energy change of the step scaled by $s$ is

$$
\Delta E_{\text{pred}}(s)=s\mathbf{g}^T\boldsymbol{\kappa}+\frac{1}{2}s^2\boldsymbol{\kappa}^T\mathbf{A}\boldsymbol{\kappa}
$$

where $\mathbf{g}^T\boldsymbol{\kappa}$ is the slope and $\boldsymbol{\kappa}^T\mathbf{A}\boldsymbol{\kappa}$ the curvature. If $x_0$ vanishes, or the step is zero or not finite, the diagonal step $\kappa_{pq}=-g_{pq}/\max(0.1,|A_{pq,pq}|)$ is used instead, with the approximate diagonal elements above and each element limited to $\pm0.2$. It always points downhill, because every denominator is positive.

### Trust Region

The quadratic model is reliable only for small rotations. The length of the augmented Hessian step is therefore limited to the trust radius $h$ by the scaling factor $s=\min(1,h/\|\boldsymbol{\kappa}\|)$. The radius starts at $0.4$ and is carried over between macroiterations. The diagonal step is not scaled.

The CAS-CI problem is solved in the rotated orbitals, which gives the actual change $\Delta E$ of the state-averaged energy. The step is accepted if the energy does not rise, $\Delta E\le\tau$, where $\tau=8\varepsilon_{\text{mach}}\max(1,|E|)$ allows for rounding errors. Close to convergence, the predicted change of an augmented Hessian step can be smaller than $\tau$. Rounding errors then dominate the calculated energy change, so the larger limit $\Delta E\le10^3\tau$ is used. The factor $10^3$ is an empirical choice.

A rejected step is shortened by the factor $0.7$ and tried again, with at most $20$ trials in total. For an augmented Hessian step, the trust radius is also reduced to $0.7$ times the length of the rejected step. If all trials fail, the diagonal step is tried in the same way. If this fails too, the calculation stops with an error.

After an accepted augmented Hessian step, the radius is updated from the ratio $r=\Delta E/\Delta E_{\text{pred}}(s)$ of the actual and the predicted energy change. It shrinks to $0.7h$ when the prediction was poor, $r<0.25$, and grows to $1.2h$ when it was good, $r>0.75$. The radius always stays between $10^{-3}$ and $1$. It is not changed when the predicted change is within the rounding tolerance or when the diagonal step was used. The CI vectors of the accepted orbitals are reused in the next macroiteration.

### Stability Analysis

The orbital gradient is zero at a minimum of the energy, but also at a saddle point, where the energy still falls in some direction. A calculation can stop at a saddle point by accident. Its energy is then too high, and numerical derivatives can fail, because a restarted calculation may move to another solution.

The two cases differ in the curvature of the energy. At a minimum, the energy rises in every direction, so all eigenvalues of the Hessian are positive. At a saddle point, at least one eigenvalue is negative. The Hessian used here also accounts for the change of the CI vectors when the orbitals rotate,

$$
\mathbf{H}=\mathbf{A}-\sum_{I<J}\frac{2(w_I-w_J)}{E_J-E_I}\mathbf{g}^{IJ}\mathbf{g}^{IJT}
$$

where $\mathbf{g}^{IJ}$ is the coupling between the CI states $I$ and $J$ defined in the section on state-averaged gradients. The matrix is built in full and diagonalized, which can be slow for large active spaces.

If the lowest eigenvalue is above $-10^{-5}\ \text{E}_{\text{h}}$, the solution is accepted as a local minimum. A lower minimum may still exist elsewhere. Otherwise, the orbitals are rotated along the eigenvector of the lowest eigenvalue, and the macroiterations start again from there. The rotation has the length $0.4$ and is shortened until the energy falls.

The analysis restarts the calculation at most three times. If the solution is still a saddle point, it is kept and a warning is printed. The analysis is skipped with a warning if two CI states with different weights have the same energy and couple to the orbitals, because the denominator $E_J-E_I$ is then zero. It can be turned off by setting `stability` to `false`.

### Cayley Transform

The exponential is replaced by the Cayley transform

$$
\mathbf{U}=\left(\mathbf{I}-\frac{1}{2}\boldsymbol{\kappa}\right)^{-1}\left(\mathbf{I}+\frac{1}{2}\boldsymbol{\kappa}\right),\quad\mathbf{C}\to\mathbf{C}\mathbf{U}
$$

which is exactly orthogonal for antisymmetric $\boldsymbol{\kappa}$, because $\mathbf{I}\pm\frac{1}{2}\boldsymbol{\kappa}$ commute and $(\mathbf{I}+\frac{1}{2}\boldsymbol{\kappa})^T=\mathbf{I}-\frac{1}{2}\boldsymbol{\kappa}$. It agrees with $\exp(\boldsymbol{\kappa})$ through second order, so the orthonormality of the orbitals is preserved without reorthogonalization.

### State-Averaged Gradients and CP-MCSCF

For a single state, the energy is stationary in all parameters. Its nuclear gradient then needs only the derivatives of the integrals, contracted with the densities and the generalized Fock matrix. For state averaging, the parameters make the average $E_{\text{SA}}$ stationary, but not the energy $E_K$ of an individual state. The gradient of $E_K$ therefore also needs the response of the orbitals and CI vectors to the nuclear displacement. It is obtained from the Lagrangian

$$
\mathcal{L}_K=E_K+\sum_{pq}z_{pq}g_{pq}^{\text{SA}}+\sum_{I<J}z_{IJ}\langle\Psi_I|\hat{H}|\Psi_J\rangle
$$

which is made stationary with respect to all orbital and CI parameters. In the basis of the CI eigenvectors, the CI–CI block of the state-averaged Hessian is diagonal. Its element for the rotation between the eigenvectors $I$ and $J$ is $2(w_I-w_J)(E_J-E_I)$. The block that couples this rotation to the orbitals is $2(w_I-w_J)\mathbf{g}^{IJ}$, where $\mathbf{g}^{IJ}$ is the orbital gradient of $\langle\Psi_I|\hat{H}|\Psi_J\rangle$ calculated with the symmetrized transition densities. Eliminating the CI multipliers $z_{IJ}$ leaves equations for the orbital multipliers $\mathbf{z}$ alone,

$$
\left(\mathbf{A}-\sum_{I<J}\frac{2(w_I-w_J)}{E_J-E_I}\mathbf{g}^{IJ}\mathbf{g}^{IJT}\right)\mathbf{z}=-\mathbf{g}^K
$$

where $\mathbf{g}^K$ is the orbital gradient of state $K$. The subtracted term describes how the CI vectors adapt to the orbital rotation. The CI multipliers follow as $z_{IJ}=-2(w_I-w_J)\mathbf{g}^{IJT}\mathbf{z}/(E_J-E_I)$. They enter the gradient through the relaxed CI density $\mathbf{c}_K\mathbf{c}_K^T+\frac{1}{2}\sum_{I<J}z_{IJ}(\mathbf{c}_I\mathbf{c}_J^T+\mathbf{c}_J\mathbf{c}_I^T)$. The orbital multipliers enter through the term $\mathbf{z}\cdot\partial\mathbf{g}^{\text{SA}}/\partial X$.
