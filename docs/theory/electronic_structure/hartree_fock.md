# Hartree–Fock Method

## Algorithmic Overview

The Hartree–Fock method approximates the wavefunction by a single determinant and finds the orbitals with the lowest energy. The geometry, basis set, charge, and multiplicity define the overlap matrix $\mathbf{S}$, the core Hamiltonian $\mathbf{H}$, and the two-electron integrals $(\mu\nu|\lambda\sigma)$. The calculation starts from an initial density matrix $\mathbf{P}$. In every iteration, the Fock matrix $\mathbf{F}[\mathbf{P}]$ is built, and the eigenvalue problem $\mathbf{F}\mathbf{C}=\mathbf{S}\mathbf{C}\boldsymbol{\epsilon}$ is solved for new orbitals, which give a new density. The cycle is repeated until the energy and the density no longer change. The result is the molecular orbital coefficients $\mathbf{C}$, the orbital energies $\boldsymbol{\epsilon}$, the density $\mathbf{P}$, and the total energy $E_{\text{HF}}$.

## Theoretical Derivation

### Notation

Atomic basis functions $\chi_\mu(\mathbf{r})$ are labelled by $\mu,\nu,\lambda,\sigma$ and their number is $n$. Molecular spin orbitals $\phi_p(\mathbf{x})$ with $\mathbf{x}=(\mathbf{r},\omega)$ are labelled by $p,q,r,s$ in general, by $i,j,k,l$ when occupied, and by $a,b,c,d$ when virtual. $N$ is the number of electrons. All orbitals are real. Without magnetic fields, real stationary solutions always exist, although complex orbitals could in principle give a lower energy. Atomic two-electron integrals are written in chemists' notation,

$$
(\mu\nu|\lambda\sigma)=\iint\chi_\mu(\mathbf{r}_1)\chi_\nu(\mathbf{r}_1)\frac{1}{r_{12}}\chi_\lambda(\mathbf{r}_2)\chi_\sigma(\mathbf{r}_2)d\mathbf{r}_1d\mathbf{r}_2
$$

and spin-orbital integrals in physicists' notation, $\langle pq|rs\rangle=(pr|qs)$, with the antisymmetrized combination $\langle pq||rs\rangle=\langle pq|rs\rangle-\langle pq|sr\rangle$.

### Electronic Hamiltonian

Within the Born–Oppenheimer approximation, nuclei with charges $Z_A$ at positions $\mathbf{R}_A$ are fixed and the electronic Hamiltonian in atomic units is

$$
\hat{H}=\sum_{i=1}^N\hat{h}(i)+\sum_{i<j}^N\frac{1}{r_{ij}}+V_{\text{NN}},\quad\hat{h}=-\frac{1}{2}\nabla^2-\sum_A\frac{Z_A}{|\mathbf{r}-\mathbf{R}_A|},\quad V_{\text{NN}}=\sum_{A<B}\frac{Z_AZ_B}{R_{AB}}
$$

In second quantization over an orthonormal spin-orbital basis, with $\{a_p,a_q^\dagger\}=\delta_{pq}$ and $\{a_p,a_q\}=\{a_p^\dagger,a_q^\dagger\}=0$, the same operator reads

$$
\hat{H}=\sum_{pq}h_{pq}a_p^\dagger a_q+\frac{1}{4}\sum_{pqrs}\langle pq||rs\rangle a_p^\dagger a_q^\dagger a_sa_r+V_{\text{NN}}
$$

where $h_{pq}=\langle\phi_p|\hat{h}|\phi_q\rangle$. The factor $\frac{1}{4}$ follows from $\frac{1}{2}\sum\langle pq|rs\rangle a_p^\dagger a_q^\dagger a_sa_r$ by antisymmetrizing over $r\leftrightarrow s$.

### Energy of a Single Determinant

The Hartree–Fock ansatz is the determinant $|\Phi_0\rangle=a_1^\dagger a_2^\dagger\cdots a_N^\dagger|0\rangle$. Its one-particle reduced density matrix in the spin-orbital basis is $\gamma_{qp}=\langle\Phi_0|a_p^\dagger a_q|\Phi_0\rangle=\delta_{pq}n_p$ with $n_p\in\{0,1\}$. For a single determinant, Wick's theorem expresses the two-particle density matrix by antisymmetrized products of the one-particle one,

$$
\langle\Phi_0|a_p^\dagger a_q^\dagger a_sa_r|\Phi_0\rangle=\gamma_{rp}\gamma_{sq}-\gamma_{sp}\gamma_{rq}
$$

Inserting both into $\langle\Phi_0|\hat{H}|\Phi_0\rangle$ and using the antisymmetry $\langle pq||sr\rangle=-\langle pq||rs\rangle$ to merge the two terms of the factorization gives

$$
E_{\text{HF}}=\sum_ih_{ii}+\frac{1}{2}\sum_{ij}\langle ij||ij\rangle+V_{\text{NN}}
$$

### Algebraic Approximation

The spin orbitals are expanded in a finite set of $2n$ spin-blocked basis functions $\chi_\mu(\mathbf{r})\alpha(\omega)$ and $\chi_\mu(\mathbf{r})\beta(\omega)$, $\phi_p(\mathbf{x})=\sum_\mu C_{\mu p}\chi_\mu(\mathbf{x})$. The coefficient matrix $\mathbf{C}$ has dimension $2n\times2n$, and its rows hold all $\alpha$ functions followed by all $\beta$ functions. The orthonormality constraint $\langle\phi_p|\phi_q\rangle=\delta_{pq}$ becomes

$$
\mathbf{C}^T\mathbf{S}\mathbf{C}=\mathbf{I},\quad S_{\mu\nu}=\langle\chi_\mu|\chi_\nu\rangle
$$

where $\mathbf{S}$ is block diagonal in spin. The atomic density matrix collects the occupied coefficients,

$$
\mathbf{P}=\mathbf{C}_{\text{occ}}\mathbf{C}_{\text{occ}}^T,\quad P_{\mu\nu}=\sum_iC_{\mu i}C_{\nu i}
$$

Substituting the expansion into the one-electron term gives $\sum_ih_{ii}=\sum_{\mu\nu}P_{\mu\nu}H_{\mu\nu}=\text{Tr}(\mathbf{P}\mathbf{H})$ with $H_{\mu\nu}=\langle\chi_\mu|\hat{h}|\chi_\nu\rangle$. In the two-electron term each sum over an occupied index of the form $\sum_iC_{\mu i}C_{\nu i}$ contracts to $P_{\mu\nu}$, and the spin integration restricts $(\mu\nu|\lambda\sigma)$ to pairs $\mu\nu$ and $\lambda\sigma$ of equal spin, so that

$$
\frac{1}{2}\sum_{ij}\langle ij||ij\rangle=\frac{1}{2}\sum_{\mu\nu\lambda\sigma}\left[P_{\mu\nu}P_{\lambda\sigma}(\mu\nu|\lambda\sigma)-P_{\mu\sigma}P_{\lambda\nu}(\mu\nu|\lambda\sigma)\right]
$$

Defining the Coulomb and exchange matrices as linear functionals of the density,

$$
J_{\mu\nu}[\mathbf{P}]=\sum_{\lambda\sigma}(\mu\nu|\lambda\sigma)P_{\lambda\sigma},\quad K_{\mu\nu}[\mathbf{P}]=\sum_{\lambda\sigma}(\mu\lambda|\sigma\nu)P_{\lambda\sigma}
$$

the energy becomes a quadratic function of the density,

$$
E_{\text{HF}}[\mathbf{P}]=\text{Tr}(\mathbf{P}\mathbf{H})+\frac{1}{2}\text{Tr}\left(\mathbf{P}\left(\mathbf{J}[\mathbf{P}]-\mathbf{K}[\mathbf{P}]\right)\right)+V_{\text{NN}}
$$

### Stationarity and the Fock Matrix

The energy is minimized with respect to $\mathbf{C}_{\text{occ}}$ subject to $\mathbf{C}_{\text{occ}}^T\mathbf{S}\mathbf{C}_{\text{occ}}=\mathbf{I}$. With a symmetric matrix of Lagrange multipliers $\boldsymbol{\varepsilon}$, the Lagrangian is

$$
\mathcal{L}=E_{\text{HF}}[\mathbf{C}_{\text{occ}}\mathbf{C}_{\text{occ}}^T]-\text{Tr}\left(\boldsymbol{\varepsilon}\left(\mathbf{C}_{\text{occ}}^T\mathbf{S}\mathbf{C}_{\text{occ}}-\mathbf{I}\right)\right)
$$

Because $\mathbf{J}$ and $\mathbf{K}$ are linear and symmetric in the sense $\text{Tr}(\mathbf{A}\mathbf{J}[\mathbf{B}])=\text{Tr}(\mathbf{B}\mathbf{J}[\mathbf{A}])$, the differential of the energy is $dE_{\text{HF}}=\text{Tr}(\mathbf{F}\,d\mathbf{P})$ with the Fock matrix

$$
\mathbf{F}=\frac{\partial E_{\text{HF}}}{\partial\mathbf{P}}=\mathbf{H}+\mathbf{J}[\mathbf{P}]-\mathbf{K}[\mathbf{P}]
$$

Using $d\mathbf{P}=d\mathbf{C}_{\text{occ}}\mathbf{C}_{\text{occ}}^T+\mathbf{C}_{\text{occ}}d\mathbf{C}_{\text{occ}}^T$ and the symmetry of $\mathbf{F}$ gives $dE_{\text{HF}}=2\text{Tr}(d\mathbf{C}_{\text{occ}}^T\mathbf{F}\mathbf{C}_{\text{occ}})$, and the constraint term contributes $-2\text{Tr}(d\mathbf{C}_{\text{occ}}^T\mathbf{S}\mathbf{C}_{\text{occ}}\boldsymbol{\varepsilon})$. Setting $\partial\mathcal{L}/\partial\mathbf{C}_{\text{occ}}=\mathbf{0}$ yields

$$
\mathbf{F}\mathbf{C}_{\text{occ}}=\mathbf{S}\mathbf{C}_{\text{occ}}\boldsymbol{\varepsilon}
$$

The energy depends on $\mathbf{C}_{\text{occ}}$ only through $\mathbf{P}$, which is invariant under $\mathbf{C}_{\text{occ}}\to\mathbf{C}_{\text{occ}}\mathbf{U}$ for any orthogonal $\mathbf{U}$, while $\boldsymbol{\varepsilon}\to\mathbf{U}^T\boldsymbol{\varepsilon}\mathbf{U}$. Choosing $\mathbf{U}$ as the eigenvectors of $\boldsymbol{\varepsilon}$ diagonalizes the multipliers. Extending the same equation to the full space of $2n$ orbitals defines the virtual orbitals as the remaining eigenvectors and gives the Roothaan–Hall equations

$$
\mathbf{F}\mathbf{C}=\mathbf{S}\mathbf{C}\boldsymbol{\epsilon},\quad\boldsymbol{\epsilon}=\text{diag}(\epsilon_1,\dots,\epsilon_{2n})
$$

The occupied orbitals are the $N$ eigenvectors of lowest eigenvalue (aufbau principle). Because $\mathbf{F}$ depends on $\mathbf{P}$, the equations are nonlinear and are solved by fixed-point iteration, the self-consistent field (SCF) method.

### Brillouin's Theorem and the Commutator Condition

In the canonical basis $\langle\phi_p|\hat{f}|\phi_q\rangle=\epsilon_p\delta_{pq}$, where the Fock operator in spin-orbital form is $f_{pq}=h_{pq}+\sum_k\langle pk||qk\rangle$. The Hamiltonian coupling between the reference and a single excitation $|\Phi_i^a\rangle=a_a^\dagger a_i|\Phi_0\rangle$ evaluated by Wick's theorem is

$$
\langle\Phi_i^a|\hat{H}|\Phi_0\rangle=h_{ai}+\sum_k\langle ak||ik\rangle=f_{ai}=0
$$

which is Brillouin's theorem. In the atomic basis the vanishing of all occupied–virtual Fock elements is equivalent to the commutation of $\mathbf{F}$ and $\mathbf{P}$ in the metric $\mathbf{S}$. Since $\mathbf{C}^T\mathbf{S}\mathbf{P}\mathbf{S}\mathbf{C}$ projects onto the occupied block and $\mathbf{C}^T\mathbf{F}\mathbf{C}$ is block diagonal at convergence, the orbital gradient is

$$
\mathbf{G}=\mathbf{F}\mathbf{P}\mathbf{S}-\mathbf{S}\mathbf{P}\mathbf{F}
$$

and stationarity holds if and only if $\mathbf{G}=\mathbf{0}$.

### Restricted Closed-Shell Reduction

For a closed-shell singlet every spatial orbital $\psi_i$ is occupied by an $\alpha$ and a $\beta$ electron. The spin-blocked matrices then contain two identical spatial blocks of dimension $n$, and the spin sums can be carried out analytically. Defining the spin-summed spatial density

$$
\mathbf{P}=2\mathbf{C}_{\text{occ}}\mathbf{C}_{\text{occ}}^T
$$

with $\mathbf{C}$ now of dimension $n\times n$ and $N/2$ occupied columns, the Coulomb term receives contributions from both spins while the exchange term couples only equal spins, so each spin block of the Fock matrix is

$$
\mathbf{F}=\mathbf{H}+\mathbf{J}[\mathbf{P}]-\frac{1}{2}\mathbf{K}[\mathbf{P}]
$$

In both cases the energy evaluates to the same trace expression

$$
E_{\text{HF}}=\frac{1}{2}\text{Tr}\left(\mathbf{P}(\mathbf{H}+\mathbf{F})\right)+V_{\text{NN}}
$$

which follows from $\mathbf{F}-\mathbf{H}$ being the derivative of the quadratic two-electron term, whose value is therefore $\frac{1}{2}\text{Tr}(\mathbf{P}(\mathbf{F}-\mathbf{H}))$. The general (two-component, spin-blocked) formulation is called generalized Hartree–Fock (GHF), and the closed-shell reduction restricted Hartree–Fock (RHF). In GHF the number of $\alpha$ and $\beta$ electrons implied by the multiplicity $M=2S+1$ is

$$
N_\alpha=\frac{N+M-1}{2},\quad N_\beta=N-N_\alpha
$$

and by default the lowest $N_\alpha$ orbitals of the $\alpha$ block and the lowest $N_\beta$ orbitals of the $\beta$ block of the Fock matrix are occupied in every iteration, which conserves $\hat{S}_z$. With `fix_spin` disabled, the $N$ lowest spin orbitals are occupied instead, and $\hat{S}_z$ can change. In both cases $\hat{S}^2$ is not constrained, so the converged determinant need not have a definite total spin.
