# Analytic Nuclear Gradients

## Algorithmic Overview

The gradient $dE/d\mathbf{R}$ is the derivative of the energy with respect to the nuclear coordinates. For every coordinate $x$, the derivatives of the overlap, core Hamiltonian, and two-electron (or fitted three-index) integrals are evaluated. The Hartree–Fock gradient follows directly from these derivatives, the converged density, and the energy-weighted density.

For correlated methods, the integrals and orbital coefficients are replaced by dual numbers, which carry a value and its derivative. Evaluating the energy with these numbers gives its derivative as well. The change of the orbitals comes either from the CPHF equations, solved for each coordinate, or from a single Z-vector equation per state. When analytic derivatives are unavailable, gradients, Hessians, and nonadiabatic coupling vectors are obtained by central finite differences.

## Theoretical Derivation

### Notation

The notation follows the [Hartree–Fock method](../electronic_structure/hartree_fock.md). A nuclear Cartesian coordinate is $x$, and the superscript $x$ denotes a derivative of atomic integrals at fixed molecular orbital coefficients, for example $\mathbf{S}^{(x)}=\partial\mathbf{S}/\partial x$. The molecular orbital representation of such a derivative is $\mathbf{S}^x=\mathbf{C}^T\mathbf{S}^{(x)}\mathbf{C}$, and $\mathbf{F}^x=\mathbf{C}^T\mathbf{F}^{(x)}\mathbf{C}$ is the derivative of the Fock matrix with respect to the integrals at fixed density.

### Hartree–Fock Gradient

The Hartree–Fock energy $E[\mathbf{P}]$ is stationary with respect to orbital rotations. It depends on $x$ through the integrals and through the orthonormality constraint, because the basis functions move with the nuclei. Differentiating the Lagrangian of the [Hartree–Fock derivation](../electronic_structure/hartree_fock.md) at its stationary point gives

$$
\frac{dE}{dx}=\frac{\partial V_{\text{NN}}}{\partial x}+\text{Tr}\left(\mathbf{P}\mathbf{H}^{(x)}\right)+\frac{1}{2}\sum_{\mu\nu\lambda\sigma}(\mu\nu|\lambda\sigma)^{(x)}\left(P_{\mu\nu}P_{\lambda\sigma}-c_{\text{x}}P_{\mu\sigma}P_{\lambda\nu}\right)-\text{Tr}\left(\mathbf{W}\mathbf{S}^{(x)}\right)
$$

where $c_{\text{x}}$ is the exchange factor of the Fock build ($\frac{1}{2}$ for RHF and $1$ for GHF). The last term comes from the Lagrange multipliers of $\mathbf{C}_{\text{occ}}^T\mathbf{S}\mathbf{C}_{\text{occ}}=\mathbf{I}$. In the canonical basis they equal the orbital energies, which gives the energy-weighted density matrix

$$
W_{\mu\nu}=f\sum_i\epsilon_iC_{\mu i}C_{\nu i}
$$

with the occupation factor $f$ of $\mathbf{P}$. No orbital derivatives are needed because $\partial E/\partial\mathbf{C}$ vanishes at convergence.

### Coupled-Perturbed Hartree–Fock Equations

Energies that are not stationary in the orbitals require the orbital response. The derivative of the coefficients is parametrized as $\partial\mathbf{C}/\partial x=\mathbf{C}\mathbf{U}^x$. Differentiating $\mathbf{C}^T\mathbf{S}\mathbf{C}=\mathbf{I}$ constrains only the symmetric part,

$$
\mathbf{U}^x+\mathbf{U}^{xT}=-\mathbf{S}^x
$$

Differentiating the canonical condition $\mathbf{C}^T\mathbf{F}\mathbf{C}=\boldsymbol{\epsilon}$ gives, for every pair $p,q$,

$$
\epsilon_q^x\delta_{pq}=F_{pq}^x+V_{pq}[\mathbf{U}^x]+\epsilon_qU_{qp}^x+\epsilon_pU_{pq}^x
$$

where $\mathbf{V}[\mathbf{U}^x]=\mathbf{C}^T\left(\mathbf{J}[\mathbf{P}^x]-c_{\text{x}}\mathbf{K}[\mathbf{P}^x]\right)\mathbf{C}$ is the two-electron response to the first-order density $\mathbf{P}^x=f(\mathbf{C}\mathbf{U}^x)_{\text{occ}}\mathbf{C}_{\text{occ}}^T+f\mathbf{C}_{\text{occ}}(\mathbf{C}\mathbf{U}^x)_{\text{occ}}^T$. Eliminating $U_{qp}^x=-S_{qp}^x-U_{pq}^x$ yields, for $p\neq q$,

$$
U_{pq}^x=\frac{F_{pq}^x+V_{pq}[\mathbf{U}^x]-\epsilon_qS_{pq}^x}{\epsilon_q-\epsilon_p}
$$

and the diagonal elements give $U_{pp}^x=-\frac{1}{2}S_{pp}^x$ and the orbital energy derivatives

$$
\epsilon_p^x=F_{pp}^x+V_{pp}[\mathbf{U}^x]-\epsilon_pS_{pp}^x
$$

The density $\mathbf{P}^x$ depends only on the occupied–virtual block, because occupied–occupied rotations leave $\mathbf{P}$ invariant up to the overlap term. The equations are therefore solved self-consistently for $U_{ai}^x$, which is a linear system $\mathbf{M}\mathbf{U}_{\text{vo}}^x=\mathbf{b}^x$ with the symmetric orbital Hessian

$$
M_{ai,bj}=(\epsilon_a-\epsilon_i)\delta_{ab}\delta_{ij}+(A+B)_{ai,bj}
$$

where $\mathbf{A}+\mathbf{B}$ is the derivative of $V_{ai}$ with respect to $U_{bj}$. The remaining blocks then follow explicitly from the converged $\mathbf{V}$.

### Degenerate Orbitals

When $\epsilon_p=\epsilon_q$ within the same occupied or virtual space, the denominator vanishes and the canonical orbitals are not differentiable. The degenerate block must first be rotated into the eigenbasis $\mathbf{Q}^x$ of the first-order Fock perturbation $\tilde{F}_{pq}^x=F_{pq}^x+V_{pq}-\frac{1}{2}(\epsilon_p+\epsilon_q)S_{pq}^x$ restricted to that block. In this basis the off-diagonal elements vanish, the orbitals are differentiable, and the orbital energy derivatives are the eigenvalues of $\tilde{\mathbf{F}}^x$.

### Dual-Number Differentiation

A dual number $a+b\varepsilon$ with $\varepsilon^2=0$ propagates exact first derivatives through every arithmetic operation, because $f(a+b\varepsilon)=f(a)+f'(a)b\varepsilon$ (see [dual numbers](../numerical_methods/dual_numbers.md)). For a coordinate $x$, all inputs of a correlated energy are promoted,

$$
\tilde{\mathbf{H}}=\mathbf{H}+\varepsilon\mathbf{H}^{(x)},\quad\tilde{\mathbf{g}}=\mathbf{g}+\varepsilon\mathbf{g}^{(x)},\quad\tilde{\mathbf{C}}=\mathbf{C}+\varepsilon\mathbf{C}\mathbf{U}^x,\quad\tilde{\boldsymbol{\epsilon}}=\boldsymbol{\epsilon}+\varepsilon\boldsymbol{\epsilon}^x
$$

and the energy is evaluated with the transformed dual integrals $\tilde{\mathbf{h}}=\tilde{\mathbf{C}}^T\tilde{\mathbf{H}}\tilde{\mathbf{C}}$ and $\tilde{\mathbf{g}}$ transformed in the same way,

$$
\frac{dE}{dx}=\frac{\partial V_{\text{NN}}}{\partial x}+\left[E(\tilde{\mathbf{h}},\tilde{\mathbf{g}},\tilde{\boldsymbol{\epsilon}})\right]_\varepsilon+\Delta_{\text{rel}}^x
$$

where $[\cdot]_\varepsilon$ extracts the $\varepsilon$ component and $\Delta_{\text{rel}}^x$ is any orbital relaxation not contained in $\mathbf{U}^x$. For a determinant expansion the dual energy is linear in the Hamiltonian matrix, $E=\sum_{IJ}X_{IJ}\tilde{H}_{IJ}$, with the determinant-space density $\mathbf{X}=\mathbf{c}\mathbf{c}^T$ of the state.

### Orbital Connections

The constraint on the symmetric part allows different choices of $\mathbf{U}^x$, called connections. The unrelaxed connection $\mathbf{U}^{0,x}=-\frac{1}{2}\mathbf{S}^x$ requires no linear equations. It is exact for energies stationary in all orbital rotations, for which $\Delta_{\text{rel}}^x=0$.

The relaxed connection from CPHF follows the canonical Hartree–Fock orbitals exactly, including the occupied–occupied and virtual–virtual blocks. Every energy built from Hartree–Fock orbitals and orbital energies is then differentiated completely, also with $\Delta_{\text{rel}}^x=0$. The cost is one CPHF solution per coordinate.

### Z-Vector Relaxation

For an energy invariant to occupied–occupied and virtual–virtual rotations, only the occupied–virtual part of the response matters. Writing $U_{ai}^x=U_{ai}^{0,x}+\Delta U_{ai}^x$, the correction satisfies $\mathbf{M}\Delta\mathbf{U}^x=-\mathbf{R}^x$ with the CPHF residual at the unrelaxed connection

$$
R_{ai}^x=F_{ai}^x+V_{ai}[\mathbf{U}^{0,x}]-\frac{1}{2}(\epsilon_a+\epsilon_i)S_{ai}^x
$$

and the relaxation is $\Delta_{\text{rel}}^x=\sum_{ai}L_{ai}\Delta U_{ai}^x$ with the orbital Lagrangian $L_{ai}=\partial E/\partial\kappa_{ai}$. Because $\mathbf{M}$ is symmetric, $\mathbf{L}^T\mathbf{M}^{-1}\mathbf{R}^x=(\mathbf{M}^{-1}\mathbf{L})^T\mathbf{R}^x$, and a single coordinate-independent equation replaces the $3N_{\text{atom}}$ CPHF solutions,

$$
\mathbf{M}\mathbf{Z}=-\mathbf{L},\quad\Delta_{\text{rel}}^x=\sum_{ai}Z_{ai}R_{ai}^x
$$

The Lagrangian follows from the spin-orbital densities $\gamma_{pq}=\partial E/\partial h_{pq}$ and $\Gamma_{pqrs}=\partial E/\partial\langle pq|rs\rangle$. A rotation $\delta\phi_p=\sum_t\phi_t\kappa_{tp}$ changes the energy by $\sum_{tp}\kappa_{tp}Y_{tp}$ with

$$
Y_{tp}=\sum_qh_{tq}\tilde{\gamma}_{pq}+\sum_{qrs}\langle tq|rs\rangle\tilde{\Gamma}_{pqrs},\quad\tilde{\gamma}_{pq}=\gamma_{pq}+\gamma_{qp},\quad\tilde{\Gamma}_{pqrs}=\Gamma_{pqrs}+\Gamma_{qpsr}+\Gamma_{rqps}+\Gamma_{qrsp}
$$

where the symmetrization collects the four integral positions related by the permutational symmetry of real $\langle pq|rs\rangle$. Antisymmetry of $\boldsymbol{\kappa}$ gives $L_{ai}=Y_{ai}-Y_{ia}$, summed over both spins of a spatial orbital pair for restricted references.

### Density-Fitting Metric Derivative

The fitted tensor $B_{\mu\nu}^Q=\sum_P(\mu\nu|P)\varphi(\mathbf{G})_{PQ}$ uses the matrix function $\varphi(w)=w^{-1/2}$ of the Coulomb metric $G_{PQ}=(P|Q)$ of the auxiliary functions $P,Q$, with $\varphi(w)=0$ for eigenvalues below the linear-dependence cutoff. By the Daleckii–Krein theorem, with $\mathbf{G}=\mathbf{O}\text{diag}(w)\mathbf{O}^T$, the derivative is

$$
\varphi(\mathbf{G})^{(x)}=\mathbf{O}\left[\boldsymbol{\Lambda}\circ\left(\mathbf{O}^T\mathbf{G}^{(x)}\mathbf{O}\right)\right]\mathbf{O}^T,\quad\Lambda_{kl}=\frac{\varphi(w_k)-\varphi(w_l)}{w_k-w_l}
$$

with $\Lambda_{kk}=\varphi'(w_k)$ and the Hadamard product $\circ$. For two retained eigenvalues the divided difference simplifies to $-\varphi(w_k)\varphi(w_l)/(\sqrt{w_k}+\sqrt{w_l})$. The expression is valid while the retained rank is locally constant.

### Finite Differences

Central differences with step $h$ approximate first derivatives with error $\mathcal{O}(h^2)$,

$$
\frac{\partial E}{\partial x_a}\approx\frac{E(x_a+h)-E(x_a-h)}{2h}
$$

and second derivatives as

$$
\frac{\partial^2E}{\partial x_a^2}\approx\frac{E_+-2E_0+E_-}{h^2},\quad\frac{\partial^2E}{\partial x_a\partial x_b}\approx\frac{E_{++}-E_{+-}-E_{-+}+E_{--}}{4h^2}
$$

The nonadiabatic coupling vector $d_{IJ}^a=\langle\Psi_I|\partial\Psi_J/\partial x_a\rangle$ is antisymmetric. From the overlaps between the displaced wavefunctions it is approximated by

$$
d_{IJ}^a\approx\frac{\langle\Psi_I(x_a-h)|\Psi_J(x_a+h)\rangle-\langle\Psi_J(x_a-h)|\Psi_I(x_a+h)\rangle}{4h}
$$

where each overlap between determinant expansions at different geometries is $\sum_{KL}c_{KI}c_{LJ}\det\mathbf{S}^{KL}$, and $\mathbf{S}^{KL}$ is the matrix of spin-orbital overlaps between the occupied orbitals of determinants $K$ and $L$.
