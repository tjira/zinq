# Møller–Plesset Perturbation Theory

## Algorithmic Overview

Møller–Plesset perturbation theory adds electron correlation to a converged Hartree–Fock reference, which supplies the canonical orbitals $\mathbf{C}$ and orbital energies $\boldsymbol{\epsilon}$. The Hamiltonian is split into the sum of Fock operators and a remaining perturbation, called the fluctuation potential. The correlation energy is expanded in powers of this perturbation. The second-order energy is a simple sum over the occupied–virtual two-electron integrals. Higher orders are obtained by the Rayleigh–Schrödinger recursion, which is solved exactly in the space of excited determinants. Wigner's $2n+1$ rule gives additional energies without computing further wavefunctions. The output is the sequence of total energies $E_{\text{MP}n}=E_{\text{HF}}+\sum_{k=2}^nE^{(k)}$ and, optionally, their nuclear gradients.

## Theoretical Derivation

### Notation

The notation follows the [Hartree–Fock method](hartree_fock.md). Spin orbitals $\phi_p$ are canonical, $f_{pq}=\epsilon_p\delta_{pq}$, and $\langle pq||rs\rangle=\langle pq|rs\rangle-\langle pq|sr\rangle$. Determinants are labelled by $I,J$, the Hartree–Fock determinant is $|\Phi_0\rangle$, and $\mathbf{c}^{(m)}$ is the vector of coefficients of the $m$-th order wavefunction correction in the determinant basis.

### Møller–Plesset Partitioning

The electronic Hamiltonian is split as $\hat{H}=\hat{H}_0+\hat{V}$ with the zeroth-order operator taken as the sum of Fock operators,

$$
\hat{H}_0=\sum_p\epsilon_pa_p^\dagger a_p,\quad\hat{V}=\hat{H}-\hat{H}_0
$$

Every determinant $|\Phi_I\rangle$ built from canonical orbitals is an eigenfunction of $\hat{H}_0$, with eigenvalue equal to the sum of its occupied orbital energies,

$$
\hat{H}_0|\Phi_I\rangle=E_I^{(0)}|\Phi_I\rangle,\quad E_I^{(0)}=\sum_{p\in I}\epsilon_p
$$

so $\hat{H}_0$ is diagonal in the determinant basis, and in that basis the matrix elements of the perturbation are $V_{IJ}=H_{IJ}-E_I^{(0)}\delta_{IJ}$. The first two orders reproduce the Hartree–Fock energy, $E_0^{(0)}+E^{(1)}=\langle\Phi_0|\hat{H}|\Phi_0\rangle=E_{\text{HF}}$, so correlation begins at second order.

### Rayleigh–Schrödinger Recursion

Inserting $E=\sum_m\lambda^mE^{(m)}$ and $|\Psi\rangle=\sum_m\lambda^m|\Psi^{(m)}\rangle$ into $(\hat{H}_0+\lambda\hat{V})|\Psi\rangle=E|\Psi\rangle$ and collecting powers of $\lambda$ gives, for $m\ge1$,

$$
(\hat{H}_0-E_0^{(0)})|\Psi^{(m)}\rangle=-\hat{V}|\Psi^{(m-1)}\rangle+\sum_{j=1}^mE^{(j)}|\Psi^{(m-j)}\rangle
$$

With intermediate normalization, $\langle\Phi_0|\Psi^{(m)}\rangle=\delta_{m0}$ and $|\Psi^{(0)}\rangle=|\Phi_0\rangle$. Projecting onto $\langle\Phi_0|$ annihilates the left side and yields the energy

$$
E^{(m)}=\langle\Phi_0|\hat{V}|\Psi^{(m-1)}\rangle=\left(\mathbf{V}\mathbf{c}^{(m-1)}\right)_0
$$

Projecting onto $\langle\Phi_I|$ with $I\neq0$ and using the diagonal form of $\hat{H}_0$ yields the amplitude equations

$$
c_I^{(m)}=\frac{\left(\mathbf{V}\mathbf{c}^{(m-1)}\right)_I-\sum_{j=1}^{m}E^{(j)}c_I^{(m-j)}}{E_0^{(0)}-E_I^{(0)}},\quad\left(\mathbf{V}\mathbf{c}\right)_I=\left(\mathbf{H}\mathbf{c}\right)_I-E_I^{(0)}c_I
$$

where the term $j=m$ vanishes because $c_I^{(0)}=0$ for $I\neq0$. Because $\hat{H}$ contains at most two-body operators, $\hat{V}$ couples determinants whose excitation levels differ by at most two, so $\mathbf{c}^{(m)}$ has support only on determinants up to excitation level $2m$.

### Wigner's $2n+1$ Rule

The wavefunction through order $n$ determines the energy through order $2n+1$. For $p\le q\le p+1$, repeated use of the amplitude equations and their adjoints gives

$$
E^{(p+q+1)}=\langle\Psi^{(p)}|\hat{V}|\Psi^{(q)}\rangle-\sum_{k=1}^p\sum_{l=1}^qE^{(p+q+1-k-l)}\langle\Psi^{(k)}|\Psi^{(l)}\rangle
$$

which with $p=q=n$ gives $E^{(2n+1)}$ and with $p=n-1,q=n$ gives $E^{(2n)}$. Computing the wavefunction to $n=\lfloor m_{\max}/2\rfloor$ therefore suffices for all energies up to order $m_{\max}$, and the required determinant space contains the excitations up to level $2n$.

### Second-Order Energy

For $m=1$ the amplitude equation with $\mathbf{c}^{(0)}=\mathbf{e}_0$ gives $c_I^{(1)}=V_{I0}/(E_0^{(0)}-E_I^{(0)})$. Brillouin's theorem removes all singles, and the Slater–Condon rules give $\langle\Phi_{ij}^{ab}|\hat{H}|\Phi_0\rangle=\langle ab||ij\rangle$ for doubles with $i<j$ and $a<b$. Then $E^{(2)}=\sum_IV_{0I}c_I^{(1)}$ becomes

$$
E^{(2)}=\frac{1}{4}\sum_{ijab}\frac{|\langle ij||ab\rangle|^2}{\epsilon_i+\epsilon_j-\epsilon_a-\epsilon_b}
$$

where the factor $\frac{1}{4}$ compensates the unrestricted sums over $i,j$ and $a,b$. For a closed-shell reference, integrating out the spin in each of the $\alpha\alpha$, $\beta\beta$, and $\alpha\beta$ pair blocks and expressing the result in spatial orbitals with $(ia|jb)=\langle ij|ab\rangle$ gives

$$
E^{(2)}=\sum_{ijab}\frac{(ia|jb)\left[2(ia|jb)-(ib|ja)\right]}{\epsilon_i+\epsilon_j-\epsilon_a-\epsilon_b}
$$

with $i,j$ now running over doubly occupied and $a,b$ over virtual spatial orbitals.

### Density-Fitted Second-Order Energy

With the fitted three-index tensor $B_{\mu\nu}^Q$ of the reference, the occupied–virtual integrals factorize as

$$
(ia|jb)\approx\sum_QB_{ia}^QB_{jb}^Q,\quad B_{ia}^Q=\sum_{\mu\nu}C_{\mu i}B_{\mu\nu}^QC_{\nu a}
$$

and for every pair $ij$ the virtual block $\mathbf{M}^{ij}=\mathbf{B}_i\mathbf{B}_j^T$, with $(\mathbf{B}_i)_{aQ}=B_{ia}^Q$, is a single matrix product that replaces the four-index transformation.

### Nuclear Derivatives

For a nuclear coordinate $X$, every energy $E^{(m)}$ is a function of the integrals $h_{\mu\nu}$, $(\mu\nu|\lambda\sigma)$ and of the reference quantities $\mathbf{C}$ and $\boldsymbol{\epsilon}$. Its total derivative follows from the chain rule,

$$
\frac{dE^{(m)}}{dX}=\frac{\partial E^{(m)}}{\partial X}\bigg|_{\mathbf{C},\boldsymbol{\epsilon}}+\sum_{\mu p}\frac{\partial E^{(m)}}{\partial C_{\mu p}}\frac{\partial C_{\mu p}}{\partial X}+\sum_p\frac{\partial E^{(m)}}{\partial\epsilon_p}\frac{\partial\epsilon_p}{\partial X}
$$

where $\partial\mathbf{C}/\partial X$ and $\partial\boldsymbol{\epsilon}/\partial X$ are the coupled-perturbed Hartree–Fock responses derived in the [analytic gradient](../molecular_properties/analytic_gradient.md) theory.
