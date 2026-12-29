# Density Functional Theory

## Algorithmic Overview

Kohn–Sham density functional theory uses the same self-consistent field cycle as Hartree–Fock but describes exchange and correlation by a functional of the electron density. The cycle starts from an initial density. In every iteration, the density, its gradient, and the kinetic energy density are evaluated on a molecular grid centered on the atoms. Numerical integration gives the exchange-correlation energy $E_{\text{xc}}$ and its potential matrix $\mathbf{V}^{\text{xc}}$. The Kohn–Sham matrix $\mathbf{F}$ is the sum of this potential, the core Hamiltonian, the Coulomb matrix, and a fraction $a_{\text{x}}$ of exact exchange. The Roothaan–Kohn–Sham equations $\mathbf{F}\mathbf{C}=\mathbf{S}\mathbf{C}\boldsymbol{\epsilon}$ are then solved for new orbitals. At convergence, the method yields the orbitals $\mathbf{C}$, the orbital energies $\boldsymbol{\epsilon}$, the density $\mathbf{P}$, and the total energy $E_{\text{KS}}$.

## Theoretical Derivation

### Notation

The notation follows the [Hartree–Fock method](hartree_fock.md). Atomic basis functions $\chi_\mu$ are real, the density matrix $\mathbf{P}$ is the spin-summed closed-shell density, and $\rho(\mathbf{r})$ is the total electron density. The external potential of the nuclei is $v(\mathbf{r})=-\sum_AZ_A|\mathbf{r}-\mathbf{R}_A|^{-1}$.

### Hohenberg–Kohn Theorems

For $N$ electrons in the external potential $v$, the Hamiltonian is $\hat{H}_v=\hat{T}+\hat{V}_{\text{ee}}+\sum_iv(\mathbf{r}_i)$. Let $v_1$ and $v_2$ differ by more than a constant and have non-degenerate ground states $\Psi_1\neq\Psi_2$ with the same density $\rho$. The variational principle applied to each Hamiltonian with the ground state of the other gives

$$
E_1<\langle\Psi_2|\hat{H}_{v_1}|\Psi_2\rangle=E_2+\int(v_1-v_2)\rho\,d\mathbf{r},\quad E_2<\langle\Psi_1|\hat{H}_{v_2}|\Psi_1\rangle=E_1+\int(v_2-v_1)\rho\,d\mathbf{r}
$$

and their sum yields the contradiction $E_1+E_2<E_1+E_2$. The ground-state density therefore determines $v$ up to a constant, and with it every ground-state property. The Levy constrained search defines the universal functional on all $N$-representable densities,

$$
F[\rho]=\min_{\Psi\to\rho}\langle\Psi|\hat{T}+\hat{V}_{\text{ee}}|\Psi\rangle
$$

so that $E_0=\min_\rho\left(F[\rho]+\int v\rho\,d\mathbf{r}\right)$, with the minimum attained at the ground-state density.

### Kohn–Sham Decomposition

The Kohn–Sham construction introduces a system of non-interacting electrons with the same density, described by a single determinant of orthonormal orbitals $\psi_i$. For a closed shell with $N/2$ doubly occupied spatial orbitals, the density and the non-interacting kinetic energy are

$$
\rho(\mathbf{r})=2\sum_i^{N/2}\psi_i(\mathbf{r})^2,\quad T_{\text{s}}[\rho]=-\sum_i^{N/2}\langle\psi_i|\nabla^2|\psi_i\rangle
$$

The universal functional is partitioned into $T_{\text{s}}$, the classical Hartree energy, and the remainder, which defines the exchange-correlation functional,

$$
F[\rho]=T_{\text{s}}[\rho]+\frac{1}{2}\iint\frac{\rho(\mathbf{r})\rho(\mathbf{r}')}{|\mathbf{r}-\mathbf{r}'|}d\mathbf{r}d\mathbf{r}'+E_{\text{xc}}[\rho]
$$

$E_{\text{xc}}=(T-T_{\text{s}})+(V_{\text{ee}}-J)$ contains exchange, correlation, and the kinetic correlation energy. Every term except $E_{\text{xc}}$ is known exactly.

### Semilocal Functional Form

Approximate functionals are integrals of an energy density per unit volume $f$ that depends on local ingredients,

$$
E_{\text{xc}}[\rho]=\int f(\rho,\sigma,\tau,\upsilon)\,d\mathbf{r}=\int\rho\,\varepsilon_{\text{xc}}\,d\mathbf{r}
$$

where $\varepsilon_{\text{xc}}$ is the energy per particle. The ingredients are the density gradient invariant $\sigma=\nabla\rho\cdot\nabla\rho$, the Laplacian $\upsilon=\nabla^2\rho$, and the kinetic energy density $\tau=\frac{1}{2}\sum_in_i|\nabla\psi_i|^2$. The local density approximation (LDA) depends on $\rho$ alone, generalized gradient approximations (GGA) add $\sigma$, and meta-GGAs add $\tau$ and possibly $\upsilon$. A global hybrid replaces a fraction $a_{\text{x}}$ of semilocal exchange by exact exchange evaluated with the Kohn–Sham orbitals,

$$
E_{\text{xc}}^{\text{hyb}}=(1-a_{\text{x}})E_{\text{x}}^{\text{DFA}}+E_{\text{c}}^{\text{DFA}}+a_{\text{x}}E_{\text{x}}^{\text{HF}}
$$

In what follows, $E_{\text{xc}}$ and $f$ denote the semilocal part $(1-a_{\text{x}})E_{\text{x}}^{\text{DFA}}+E_{\text{c}}^{\text{DFA}}$ evaluated on the grid, while the exact exchange enters through the exchange matrix.

### Kohn–Sham Equations in a Basis

Expanding $\psi_i=\sum_\mu C_{\mu i}\chi_\mu$ and $\mathbf{P}=2\mathbf{C}_{\text{occ}}\mathbf{C}_{\text{occ}}^T$, the density and its derivatives are bilinear in the basis functions,

$$
\rho=\sum_{\mu\nu}P_{\mu\nu}\chi_\mu\chi_\nu,\quad\nabla\rho=2\sum_{\mu\nu}P_{\mu\nu}\chi_\mu\nabla\chi_\nu,\quad\tau=\frac{1}{2}\sum_{\mu\nu}P_{\mu\nu}\nabla\chi_\mu\cdot\nabla\chi_\nu,\quad\upsilon=2\sum_{\mu\nu}P_{\mu\nu}\left(\chi_\mu\nabla^2\chi_\nu+\nabla\chi_\mu\cdot\nabla\chi_\nu\right)
$$

where the symmetry of $\mathbf{P}$ was used to merge the two terms of each product rule. The total energy is

$$
E_{\text{KS}}[\mathbf{P}]=\text{Tr}(\mathbf{P}\mathbf{H})+\frac{1}{2}\text{Tr}\left(\mathbf{P}\mathbf{J}[\mathbf{P}]\right)-\frac{a_{\text{x}}}{4}\text{Tr}\left(\mathbf{P}\mathbf{K}[\mathbf{P}]\right)+E_{\text{xc}}[\rho]+V_{\text{NN}}
$$

where $\mathbf{J}$ and $\mathbf{K}$ are defined as in Hartree–Fock and the factor $\frac{1}{4}=\frac{1}{2}\cdot\frac{1}{2}$ is the closed-shell exchange factor. The variational derivation is identical to Hartree–Fock and gives $\mathbf{F}\mathbf{C}=\mathbf{S}\mathbf{C}\boldsymbol{\epsilon}$ with $\mathbf{F}=\partial E_{\text{KS}}/\partial\mathbf{P}$. The only new term is the derivative of $E_{\text{xc}}$, obtained by the chain rule through each ingredient,

$$
V_{\mu\nu}^{\text{xc}}=\frac{\partial E_{\text{xc}}}{\partial P_{\mu\nu}}=\int\left(\frac{\partial f}{\partial\rho}\frac{\partial\rho}{\partial P_{\mu\nu}}+\frac{\partial f}{\partial\sigma}2\nabla\rho\cdot\frac{\partial\nabla\rho}{\partial P_{\mu\nu}}+\frac{\partial f}{\partial\tau}\frac{\partial\tau}{\partial P_{\mu\nu}}+\frac{\partial f}{\partial\upsilon}\frac{\partial\upsilon}{\partial P_{\mu\nu}}\right)d\mathbf{r}
$$

Inserting the symmetrized derivatives of the ingredients with respect to $P_{\mu\nu}$ gives the working expression

$$
V_{\mu\nu}^{\text{xc}}=\int\left[f_\rho\chi_\mu\chi_\nu+2f_\sigma\nabla\rho\cdot\nabla(\chi_\mu\chi_\nu)+\left(\frac{1}{2}f_\tau+2f_\upsilon\right)\nabla\chi_\mu\cdot\nabla\chi_\nu+f_\upsilon\left(\chi_\mu\nabla^2\chi_\nu+\chi_\nu\nabla^2\chi_\mu\right)\right]d\mathbf{r}
$$

with $f_x=\partial f/\partial x$. The Kohn–Sham matrix is therefore

$$
\mathbf{F}=\mathbf{H}+\mathbf{J}[\mathbf{P}]-\frac{a_{\text{x}}}{2}\mathbf{K}[\mathbf{P}]+\mathbf{V}^{\text{xc}}
$$

Because $\mathbf{F}-\mathbf{H}-\mathbf{V}^{\text{xc}}$ is the derivative of the quadratic Coulomb and exchange terms, the energy is evaluated as

$$
E_{\text{KS}}=\frac{1}{2}\text{Tr}\left(\mathbf{P}(\mathbf{H}+\mathbf{F}-\mathbf{V}^{\text{xc}})\right)+E_{\text{xc}}+V_{\text{NN}}
$$

### Molecular Quadrature

The integrands of $E_{\text{xc}}$ and $\mathbf{V}^{\text{xc}}$ are not analytic in Gaussian functions and are integrated numerically. Becke's partition of unity writes every integrand as a sum of atomic contributions, $F(\mathbf{r})=\sum_Aw_A(\mathbf{r})F(\mathbf{r})$ with $\sum_Aw_A=1$. The cell functions are

$$
w_A(\mathbf{r})=\frac{W_A(\mathbf{r})}{\sum_BW_B(\mathbf{r})},\quad W_A=\prod_{B\neq A}s(\nu_{AB}),\quad s(\nu)=\frac{1}{2}\left(1-p(p(p(\nu)))\right),\quad p(x)=\frac{3}{2}x-\frac{1}{2}x^3
$$

with the elliptic coordinate $\mu_{AB}=(r_A-r_B)/R_{AB}$, where $r_A=|\mathbf{r}-\mathbf{R}_A|$, and the heteronuclear size adjustment

$$
\nu_{AB}=\mu_{AB}+a_{AB}(1-\mu_{AB}^2),\quad a_{AB}=\frac{u_{AB}}{u_{AB}^2-1},\quad u_{AB}=\frac{R_A^{\text{BS}}-R_B^{\text{BS}}}{R_A^{\text{BS}}+R_B^{\text{BS}}}
$$

where $R^{\text{BS}}$ are Bragg–Slater radii and $a_{AB}$ is truncated to $|a_{AB}|\le\frac{1}{2}$, which keeps $\nu_{AB}$ monotonic in $\mu_{AB}$. Each atomic integral is evaluated in spherical coordinates around its nucleus as a product of a radial and a Lebedev angular rule. The radial coordinate is mapped from $x\in(-1,1)$ by $r=r_m(1+x)/(1-x)$, with the midpoint $r_m$ equal to half the Bragg–Slater radius of the atom (the full radius for hydrogen), and integrated by the Gauss–Chebyshev rule of the first kind,

$$
x_k=\cos\frac{(k+\frac{1}{2})\pi}{n_r},\quad\int_0^\infty r^2g(r)dr\approx\sum_{k=0}^{n_r-1}\frac{\pi}{n_r}\sqrt{1-x_k^2}\frac{2r_m}{(1-x_k)^2}r_k^2g(r_k)
$$

The total quadrature weight of the point $g$ at $\mathbf{r}_g=\mathbf{R}_A+r_k\hat{\mathbf{n}}_l$ is $w_g=4\pi w_k^{\text{rad}}w_l^{\text{Leb}}w_A(\mathbf{r}_g)$, with Lebedev weights normalized to unit sum. The integrals then become sums over the grid,

$$
E_{\text{xc}}\approx\sum_gw_g\rho(\mathbf{r}_g)\varepsilon_{\text{xc}}(\mathbf{r}_g),\quad V_{\mu\nu}^{\text{xc}}\approx\sum_gw_g\left[\cdots\right]_{\mathbf{r}=\mathbf{r}_g}
$$
