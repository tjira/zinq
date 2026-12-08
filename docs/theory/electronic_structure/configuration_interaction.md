# Configuration Interaction

## Algorithmic Overview

A converged Hartree–Fock reference supplies the orbitals $\mathbf{C}$, and the one- and two-electron integrals are transformed to the spin-orbital basis. A determinant space is generated, either from the excitations of selected levels relative to the reference or as a complete active space. The Hamiltonian is represented in this space through the Slater–Condon rules and its lowest eigenpairs are found, by dense diagonalization or by the Davidson method with sigma vectors evaluated directly from the integrals. An optional penalty on $\hat{S}^2$ selects a target multiplicity. The output is the set of state energies $E_K$ and CI vectors $\mathbf{c}_K$, and optionally their nuclear gradients and nonadiabatic couplings.

## Theoretical Derivation

### Notation

The notation follows the [Hartree–Fock method](hartree_fock.md). Spin orbitals are labelled $p,q,r,s$, the Hartree–Fock determinant $|\Phi_0\rangle$ occupies $i,j,k,l$, and $a,b,c,d$ are virtual. Determinants are labelled $I,J$ and states $K,L$. The integrals are $h_{pq}$ and $\langle pq||rs\rangle$ in the orthonormal spin-orbital basis.

### Linear Variational Ansatz

The wavefunction is expanded in a finite set of orthonormal determinants,

$$
|\Psi_K\rangle=\sum_Ic_{IK}|\Phi_I\rangle
$$

and the Rayleigh quotient $E[\mathbf{c}]=\mathbf{c}^T\mathbf{H}\mathbf{c}/\mathbf{c}^T\mathbf{c}$ with $H_{IJ}=\langle\Phi_I|\hat{H}|\Phi_J\rangle$ is made stationary. Its gradient $2(\mathbf{H}\mathbf{c}-E\mathbf{c})/\mathbf{c}^T\mathbf{c}$ vanishes at the eigenvectors of the symmetric eigenvalue problem

$$
\mathbf{H}\mathbf{c}_K=E_K\mathbf{c}_K,\quad\mathbf{c}_K^T\mathbf{c}_L=\delta_{KL}
$$

By the Hylleraas–Undheim–MacDonald interlacing theorem, the $K$-th eigenvalue is an upper bound to the $K$-th exact eigenvalue of $\hat{H}$, and no eigenvalue increases when the determinant space is enlarged.

### Determinant Spaces

Relative to the reference, an excitation of level $k$ replaces $k$ occupied by $k$ virtual spin orbitals,

$$
|\Phi_{ij\cdots}^{ab\cdots}\rangle=a_a^\dagger a_b^\dagger\cdots a_j\cdots a_i|\Phi_0\rangle
$$

and a truncated CI space is the reference together with all excitations of selected levels, for example levels 1 and 2 in CISD. Because $N$ electrons in $M$ spin orbitals admit $\binom{N}{k}\binom{M-N}{k}$ excitations of level $k$, full CI is reached when all levels up to $\min(N,M-N)$ are included. A complete active space (CAS) keeps the lowest $n_{\text{core}}$ spatial orbitals doubly occupied, leaves the virtual orbitals above the active space empty, and distributes $N_{\text{act}}$ electrons over $n_{\text{act}}$ active spatial orbitals in all ways compatible with a fixed $M_S$. It is the direct product of $\binom{n_{\text{act}}}{N_\alpha^{\text{act}}}$ $\alpha$ strings and $\binom{n_{\text{act}}}{N_\beta^{\text{act}}}$ $\beta$ strings of the active electrons with $N_\alpha^{\text{act}}-N_\beta^{\text{act}}=2M_S$.

### Slater–Condon Rules

Let $|\Phi_J\rangle$ differ from $|\Phi_I\rangle$ by an excitation that, after reordering, is $|\Phi_J\rangle=\pm a_{p'}^\dagger\cdots a_p\cdots|\Phi_I\rangle$. Normal-ordering the Hamiltonian with respect to $|\Phi_I\rangle$ by Wick's theorem shows that only the parts of $\hat{H}$ whose uncontracted operators match the excitation survive. Together with the antisymmetry of $\langle pq||rs\rangle$ this gives the three non-vanishing cases. For $I=J$,

$$
H_{II}=\sum_{p\in I}h_{pp}+\frac{1}{2}\sum_{p,q\in I}\langle pq||pq\rangle
$$

for a single difference $p\to r$,

$$
H_{IJ}=\Gamma\left(h_{pr}+\sum_{q\in I}\langle pq||rq\rangle\right)
$$

and for a double difference $pq\to rs$,

$$
H_{IJ}=\Gamma\langle pq||rs\rangle
$$

while all higher differences vanish because $\hat{H}$ is a two-body operator. The phase $\Gamma=(-1)^{n_{\text{perm}}}$ is the parity of the permutation that brings the annihilated and created operators into maximum coincidence, where $n_{\text{perm}}$ is the number of occupied orbitals passed over when applying $a_r^\dagger a_p$ to the ordered string of $|\Phi_I\rangle$. The constant $V_{\text{NN}}$ is added to every eigenvalue.

### Direct Sigma Vectors

Iterative eigensolvers require only the product $\boldsymbol{\sigma}=\mathbf{H}\mathbf{c}$. Writing $\hat{H}=\sum_{pq}h_{pq}a_p^\dagger a_q+\frac{1}{4}\sum_{pqrs}\langle pq||rs\rangle a_p^\dagger a_q^\dagger a_sa_r$ and acting on each determinant, $\sigma_I=\sum_JH_{IJ}c_J$ is accumulated over the singles and doubles connected to $|\Phi_J\rangle$ that are members of the space, without storing $\mathbf{H}$. The single-replacement element factorizes into $h_{pr}$ and the sum $\sum_{q\in I}\langle pq||rq\rangle$, which depends only on the occupied orbitals.

### Davidson Method

For the lowest $n_{\text{root}}$ eigenpairs of a large symmetric $\mathbf{H}$, the Davidson method builds an orthonormal subspace $\mathbf{V}=(\mathbf{v}_1,\dots,\mathbf{v}_m)$, diagonalizes the projected matrix $\mathbf{G}=\mathbf{V}^T\mathbf{H}\mathbf{V}$ as $\mathbf{G}\mathbf{y}_k=\theta_k\mathbf{y}_k$, and forms the Ritz vectors $\mathbf{x}_k=\mathbf{V}\mathbf{y}_k$ and residuals

$$
\mathbf{r}_k=\mathbf{H}\mathbf{x}_k-\theta_k\mathbf{x}_k
$$

The Ritz values are variational upper bounds by the Cauchy interlacing theorem. A correction $\mathbf{t}$ solving the Jacobi–Davidson correction equation in the diagonal approximation $\mathbf{D}=\text{diag}(\mathbf{H})$ and orthogonal to $\mathbf{x}_k$ is given by Olsen's formula

$$
\mathbf{t}=(\theta_k\mathbf{I}-\mathbf{D})^{-1}\mathbf{r}_k-\varepsilon(\theta_k\mathbf{I}-\mathbf{D})^{-1}\mathbf{x}_k,\quad\varepsilon=\frac{\mathbf{x}_k^T(\theta_k\mathbf{I}-\mathbf{D})^{-1}\mathbf{r}_k}{\mathbf{x}_k^T(\theta_k\mathbf{I}-\mathbf{D})^{-1}\mathbf{x}_k}
$$

where the second term removes the component along $\mathbf{x}_k$ that would otherwise make the step collinear with the current Ritz vector. The correction is orthogonalized against $\mathbf{V}$ and appended. Iteration continues until $\|\mathbf{r}_k\|$ falls below the threshold for all requested roots.

### Spin Penalty

$\hat{H}$ commutes with $\hat{S}^2$ and $\hat{S}_z$, but a determinant space need not be closed under $\hat{S}^2$ and solutions of unwanted multiplicity can be lower in energy. The penalized operator

$$
\hat{H}_\lambda=\hat{H}+\lambda\left(\hat{S}^2-S(S+1)\right)
$$

with $\lambda>0$ leaves the energies of exact eigenstates of the target spin $S$ unchanged and shifts states of spin $S'$ by $\lambda[S'(S'+1)-S(S+1)]$. The determinant space is built with $M_S=S$, so it contains no states with $S'<S$ and every state of another spin is shifted upward. Using $\hat{S}^2=\hat{S}_-\hat{S}_++\hat{S}_z^2+\hat{S}_z$, the determinant matrix elements are

$$
\langle\Phi_I|\hat{S}^2|\Phi_I\rangle=M_S(M_S+1)+N_\beta-N_{\text{pair}}
$$

where $N_{\text{pair}}$ counts doubly occupied spatial orbitals. The only off-diagonal elements connect determinants that differ by exchanging the spins of two singly occupied spatial orbitals, $\langle\Phi_J|\hat{S}^2|\Phi_I\rangle=\Gamma$, where $\Gamma$ is the Slater–Condon phase of the double replacement in which each annihilated spin orbital is paired with the created spin orbital of the same spatial orbital. The physical energy of each root is then reported as the penalty-free expectation value $\mathbf{c}_K^T\mathbf{H}\mathbf{c}_K$.
