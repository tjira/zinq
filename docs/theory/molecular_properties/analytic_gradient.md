# Analytic Nuclear Gradients

This document describes the common analytic gradient engine shared by the determinant-based electronic structure methods. Every analytic gradient is evaluated by differentiating the electronic energy with forward-mode dual numbers for a chosen first-order orbital connection, and the orbital relaxation that the connection omits is restored either by the Coupled-Perturbed Hartree–Fock orbital derivatives or by a Z-vector Lagrange multiplier contraction.

## I. Structure of the Gradient

### 1. Dual-Number Energy Derivative with an Orbital Connection

For a nuclear coordinate $x$, the atomic orbital core Hamiltonian, the two-electron integrals or the fitting tensor, and the molecular orbital coefficients are packaged into dual numbers $\tilde{\mathbf{H}}=\mathbf{H}+\epsilon\frac{\partial\mathbf{H}}{\partial x}$, $\tilde{\mathbf{g}}=\mathbf{g}+\epsilon\frac{\partial\mathbf{g}}{\partial x}$ or $\tilde{\mathbf{B}}=\mathbf{B}+\epsilon\frac{\partial\mathbf{B}}{\partial x}$, and $\tilde{\mathbf{C}}=\mathbf{C}+\epsilon\mathbf{C}\mathbf{U}^x$, where $\mathbf{U}^x$ is the orbital connection that keeps the orbitals orthonormal to first order. Transforming the dual integrals with $\tilde{\mathbf{C}}$ and evaluating the energy of the method with them gives the gradient of the target state as

$$
\frac{dE}{dx}=\frac{\partial V_{\text{nuc}}}{\partial x}+\left[E(\tilde{\mathbf{h}},\tilde{\mathbf{g}})\right]_\epsilon+\Delta_{\text{rel}}^x
$$

where $[\cdot]_\epsilon$ extracts the first-order dual component and $\Delta_{\text{rel}}^x$ is the orbital relaxation that is not contained in the connection $\mathbf{U}^x$. For a determinant expansion with a symmetric determinant-space density $\mathbf{X}$ the dual energy is $\sum_{mn}X_{mn}\tilde{H}_{mn}$, with $\mathbf{X}=\mathbf{c}\mathbf{c}^T$ for an eigenvector $\mathbf{c}$ of the configuration interaction Hamiltonian.

For density fitting, the inverse square root of the Coulomb metric uses the spectral map $f(w)=w^{-1/2}$ above the metric cutoff and $f(w)=0$ otherwise. In the metric eigenbasis, each component of the metric derivative is multiplied by the divided difference $(f(w_p)-f(w_q))/(w_p-w_q)$, with the derivative $f'(w_p)$ for coincident eigenvalues on the same side of the cutoff. The mixed components describe rotation of the retained subspace into the discarded subspace. This derivative applies while the retained rank is locally constant. The Hartree–Fock gradient applies the same kernel to the fitted energy derivative by adjoint contraction when the metric is truncated.

### 2. Unrelaxed and Relaxed Orbital Connections

Differentiating the orthonormality condition $\mathbf{C}^T\mathbf{S}\mathbf{C}=\mathbf{I}$ only constrains the symmetric part of the connection to $\mathbf{U}^x+\mathbf{U}^{xT}=-\mathbf{S}^x$ with $\mathbf{S}^x=\mathbf{C}^T\frac{\partial\mathbf{S}}{\partial x}\mathbf{C}$. The unrelaxed connection $\mathbf{U}^{0,x}=-\frac{1}{2}\mathbf{S}^x$ satisfies this condition without solving any linear equations and is exact for energies that are stationary with respect to all orbital rotations, such as Hartree–Fock and state-specific CASSCF, in which case $\Delta_{\text{rel}}^x=0$. The relaxed connection $\mathbf{U}^x$ obtained from the Coupled-Perturbed Hartree–Fock equations follows the Hartree–Fock orbitals exactly, including the canonical occupied–occupied and virtual–virtual blocks, so that any energy built from Hartree–Fock orbitals and orbital energies is differentiated completely and again $\Delta_{\text{rel}}^x=0$. This route requires one CPHF solution per nuclear coordinate and is used for Møller–Plesset perturbation theory and for complete active space configuration interaction on Hartree–Fock orbitals, whose energies depend on the canonical orbital choice.

## II. Z-Vector Orbital Relaxation for Hartree–Fock References

### 3. Orbital Lagrangian

For a configuration interaction energy that is invariant to occupied–occupied and virtual–virtual rotations, only the antisymmetric occupied–virtual part of the connection matters. Writing the relaxed occupied–virtual block as $U_{ai}^x=U_{ai}^{0,x}+\Delta U_{ai}^x$, the remaining correction is an antisymmetric rotation $\kappa_{ai}=\Delta U_{ai}^x=-\kappa_{ia}$, and the relaxation term becomes $\Delta_{\text{rel}}^x=\sum_{ai}L_{ai}\Delta U_{ai}^x$ with the orbital Lagrangian $L_{ai}=\partial E/\partial\kappa_{ai}$. Expressing the energy through the spin-orbital reduced density matrices $\gamma_{pq}=\partial E/\partial h_{pq}$ and $\Gamma_{pqrs}=\partial E/\partial\langle pq|rs\rangle$ as $E=\sum_{pq}\gamma_{pq}h_{pq}+\sum_{pqrs}\Gamma_{pqrs}\langle pq|rs\rangle$, a rotation $\delta\phi_p=\sum_t\phi_t\kappa_{tp}$ changes the energy by $\delta E=\sum_{tp}\kappa_{tp}Y_{tp}$, where the permutational symmetry of real two-electron integrals gives

$$
Y_{tp}=\sum_q h_{tq}\tilde{\gamma}_{pq}+\sum_{qrs}\langle tq|rs\rangle\tilde{\Gamma}_{pqrs}
$$

with the symmetrized densities $\tilde{\gamma}_{pq}=\gamma_{pq}+\gamma_{qp}$ and $\tilde{\Gamma}_{pqrs}=\Gamma_{pqrs}+\Gamma_{qpsr}+\Gamma_{rqps}+\Gamma_{qrsp}$. The symmetrized densities are accumulated directly while traversing the determinant pairs of the Slater–Condon rules, so the unsymmetrized two-particle density is never stored, and only the virtual–occupied and occupied–virtual blocks of $\mathbf{Y}$ are formed. The Lagrangian is then $L_{ai}=Y_{ai}-Y_{ia}$. Generalized Hartree–Fock references use this spin-orbital Lagrangian directly, while restricted references rotate the alpha and beta spin orbitals of a spatial orbital together, so the spatial Lagrangian sums both spin components as $L_{ai}=\sum_\sigma(Y_{a_\sigma i_\sigma}-Y_{i_\sigma a_\sigma})$.

### 4. Z-Vector Equation

The occupied–virtual CPHF equations for the relaxed connection read $\mathbf{M}\mathbf{U}_{\text{vo}}^x=\mathbf{b}^x$ with the symmetric response matrix $M_{ai,bj}=(\epsilon_a-\epsilon_i)\delta_{ab}\delta_{ij}+(A+B)_{ai,bj}$. Since the equations are linear, the correction to the unrelaxed connection satisfies $\mathbf{M}\Delta\mathbf{U}^x=-\mathbf{R}^x$, where the residual at the unrelaxed connection is

$$
R_{ai}^x=F_{ai}^{x}+V_{ai}[\mathbf{U}^{0,x}]-\frac{1}{2}(\epsilon_a+\epsilon_i)S_{ai}^x
$$

with the derivative-integral Fock matrix $\mathbf{F}^x$ and the response potential $\mathbf{V}[\mathbf{U}^{0,x}]$ of the density built from the occupied columns of $\mathbf{C}\mathbf{U}^{0,x}$. Because $\mathbf{M}$ is symmetric, the relaxation term follows from a single coordinate-independent Z-vector equation as

$$
\mathbf{M}\mathbf{Z}=-\mathbf{L},\qquad\Delta_{\text{rel}}^x=\sum_{ai}Z_{ai}R_{ai}^x
$$

which is solved with the same iterative CPHF solver, the same response potential contraction, and the same DIIS acceleration as the coordinate-wise CPHF equations, with the right-hand side $-\mathbf{L}$ and no overlap term. One Z-vector solution per electronic state replaces the $3N_{\text{atoms}}$ CPHF solutions, and each coordinate needs only one response potential evaluation for $\mathbf{R}^x$. Restricted and generalized references with four-center or density-fitted integrals are handled identically, because both the Lagrangian and the response matrix are evaluated in the orbital basis of the reference.

## III. Assignment of Methods

### 5. Relaxation Treatment of the Implemented Methods

State-specific CASSCF uses the unrelaxed connection with $\Delta_{\text{rel}}^x=0$, and state-averaged CASSCF uses the unrelaxed connection with the coupled-perturbed MCSCF multipliers described in the CASSCF documentation, which add $-\mathbf{Z}^T\mathbf{B}^x$ and replace $\mathbf{X}$ by the relaxed CI density. Configuration interaction over excitation-level determinant spaces uses the unrelaxed connection with the Hartree–Fock Z-vector relaxation of Section 4. Complete active space configuration interaction on Hartree–Fock orbitals and Møller–Plesset perturbation theory use the relaxed CPHF connection, which remains the generic fallback for any energy that can be evaluated with dual numbers but whose orbital Lagrangian is not available.

## IV. Numerical Derivatives

### 6. Convergence of the Displaced Calculations

Every method also provides gradients, Hessians, and nonadiabatic coupling vectors by central finite differences with the displacement `step` $h$ of the `numeric` option, which defaults to $10^{-4}$ bohr for gradients and coupling vectors and to $10^{-3}$ bohr for Hessians. A finite difference divides the convergence error $\delta$ of the displaced calculations by the step, so that the gradient error is about $\delta/h$ and the diagonal Hessian error is about $4\delta/h^2$. The error is linear in the convergence of the orbitals whenever the differentiated energy is not variational in them, which holds for Møller–Plesset and configuration interaction energies on Hartree–Fock orbitals and for the individual states of a state-averaged CASSCF calculation, so the orbital convergence thresholds matter as much as the energy threshold. The reference and all displaced calculations are therefore converged to the `threshold` of the `numeric` option, which caps the energy and density threshold of the method and its Hartree–Fock reference, the orbital gradient threshold of CASSCF, and the residual threshold of the CI Davidson solver, but not its block `coupling`, while thresholds the user already set tighter are kept. When the option is omitted, it is chosen from the step as

$$
\delta=\max\left(\tau h^n/c,10^{-12}\right)
$$

with $\tau=10^{-5}$ Eh/bohr, $n=1$, and $c=1$ for gradients, $\tau=10^{-4}$ Eh/bohr², $n=2$, and $c=4$ for Hessians, and $\tau=10^{-5}$ bohr⁻¹, $n=1$, and $c=1$ for coupling vectors, which gives $10^{-9}$ for the default gradient and coupling steps and $2.5\cdot10^{-11}$ for the default Hessian step. The floor of $10^{-12}$ keeps the thresholds above the round-off of double precision total energies, and the chosen value is printed before the derivative components.
