# Population Analysis

## Algorithmic Overview

The converged atomic density matrix $\mathbf{P}$ and the overlap matrix $\mathbf{S}$ of a calculation are partitioned among the atoms. Mulliken and Löwdin analyses assign the electrons of every basis function to the atom on which the function is centered and subtract the result from the nuclear charge, yielding net atomic charges $q_A$. Mayer and Wiberg analyses measure the shared electron density between two atoms, yielding bond orders $B_{AB}$. Each analysis reduces to a trace or a sum of products of the elements of $\mathbf{P}\mathbf{S}$ or $\mathbf{S}^{1/2}\mathbf{P}\mathbf{S}^{1/2}$ over the basis functions of the atoms involved.

## Theoretical Derivation

### Notation

The notation follows the [Hartree–Fock method](../electronic_structure/hartree_fock.md). Atoms are labelled $A,B$ with nuclear charges $Z_A$, and $\mu\in A$ denotes a basis function centered on atom $A$. For restricted references $\mathbf{P}$ is the spin-summed spatial density. For generalized references $\mathbf{P}$ and $\mathbf{S}$ are the spin-blocked matrices of dimension $2n$, in which every spin function $\chi_\mu\alpha$ and $\chi_\mu\beta$ is assigned to the atom of $\chi_\mu$.

### Partition of the Electron Count

The electron density in the atomic basis is $\rho(\mathbf{r})=\sum_{\mu\nu}P_{\mu\nu}\chi_\mu(\mathbf{r})\chi_\nu(\mathbf{r})$, and integrating it gives the electron count as a trace,

$$
N=\int\rho(\mathbf{r})d\mathbf{r}=\sum_{\mu\nu}P_{\mu\nu}S_{\nu\mu}=\text{Tr}(\mathbf{P}\mathbf{S})
$$

Any similarity transformation of $\mathbf{P}\mathbf{S}$ preserves this trace, and different choices of transformation define different partitions of $N$ into contributions of individual basis functions.

### Mulliken Populations

The Mulliken partition assigns the diagonal elements of $\mathbf{P}\mathbf{S}$ to the basis functions. The overlap population $P_{\mu\nu}S_{\nu\mu}$ between functions on different atoms is thereby divided equally between them, because $\mathbf{P}$ and $\mathbf{S}$ are symmetric. The gross population of atom $A$ and its net charge are

$$
N_A=\sum_{\mu\in A}(\mathbf{P}\mathbf{S})_{\mu\mu},\quad q_A=Z_A-N_A
$$

and $\sum_Aq_A$ equals the molecular charge.

### Löwdin Populations

The Löwdin partition first transforms to the symmetrically orthonormalized basis $\tilde{\chi}_\mu=\sum_\nu\chi_\nu(\mathbf{S}^{-1/2})_{\nu\mu}$, which among all orthonormal bases deviates least from $\{\chi_\mu\}$ in the least-squares sense. In this basis the density matrix is

$$
\tilde{\mathbf{P}}=\mathbf{S}^{1/2}\mathbf{P}\mathbf{S}^{1/2}
$$

which is the similarity transform $\mathbf{S}^{1/2}(\mathbf{P}\mathbf{S})\mathbf{S}^{-1/2}$ of $\mathbf{P}\mathbf{S}$, so $\text{Tr}\tilde{\mathbf{P}}=N$. Its diagonal elements are non-negative because $\tilde{\mathbf{P}}$ is positive semidefinite, and they define

$$
N_A=\sum_{\mu\in A}\tilde{P}_{\mu\mu},\quad q_A=Z_A-N_A
$$

with $\mathbf{S}^{1/2}=\mathbf{O}\boldsymbol{\Lambda}^{1/2}\mathbf{O}^T$ obtained from the eigendecomposition $\mathbf{S}=\mathbf{O}\boldsymbol{\Lambda}\mathbf{O}^T$.

### Mayer Bond Orders

For a single determinant, the spin-orbital density $\boldsymbol{\gamma}$ in an orthonormal basis is idempotent, $\boldsymbol{\gamma}^2=\boldsymbol{\gamma}$. In a non-orthogonal basis the corresponding statement is $(\mathbf{P}^\sigma\mathbf{S})^2=\mathbf{P}^\sigma\mathbf{S}$ for the density $\mathbf{P}^\sigma$ of each spin, so that $N=\sum_\sigma\text{Tr}(\mathbf{P}^\sigma\mathbf{S}\mathbf{P}^\sigma\mathbf{S})$ as well. Partitioning this quadratic trace into atomic blocks,

$$
N=\sum_\sigma\sum_{AB}\sum_{\mu\in A}\sum_{\nu\in B}(\mathbf{P}^\sigma\mathbf{S})_{\mu\nu}(\mathbf{P}^\sigma\mathbf{S})_{\nu\mu}
$$

distributes the electrons into atomic ($A=B$) and shared ($A\neq B$) contributions. The shared terms of the blocks $AB$ and $BA$ together define the Mayer bond order. For a closed shell with the spin-summed density $\mathbf{P}=\mathbf{P}^\alpha+\mathbf{P}^\beta$ and $\mathbf{P}^\alpha=\mathbf{P}^\beta=\frac{1}{2}\mathbf{P}$, the spin-resolved sum $2\sum_\sigma(\mathbf{P}^\sigma\mathbf{S})_{\mu\nu}(\mathbf{P}^\sigma\mathbf{S})_{\nu\mu}$ equals

$$
B_{AB}=\sum_{\mu\in A}\sum_{\nu\in B}(\mathbf{P}\mathbf{S})_{\mu\nu}(\mathbf{P}\mathbf{S})_{\nu\mu}
$$

which gives 1 for a single bond between two closed-shell centers. For a generalized density with spin-blocked $\mathbf{P}$, $\mathbf{S}$, and indices over spin functions, the same normalization requires the factor 2,

$$
B_{AB}=2\sum_{\mu\in A}\sum_{\nu\in B}(\mathbf{P}\mathbf{S})_{\mu\nu}(\mathbf{P}\mathbf{S})_{\nu\mu}
$$

which includes the spin-mixing blocks $\mathbf{P}^{\alpha\beta}$ and reduces to the unrestricted expression when they vanish.

### Wiberg Bond Indices

The Wiberg index applies the same construction in the Löwdin basis, where the overlap is the identity and $(\mathbf{P}\mathbf{S})_{\mu\nu}(\mathbf{P}\mathbf{S})_{\nu\mu}$ becomes $\tilde{P}_{\mu\nu}^2$,

$$
W_{AB}=f\sum_{\mu\in A}\sum_{\nu\in B}\tilde{P}_{\mu\nu}^2,\quad\tilde{\mathbf{P}}=\mathbf{S}^{1/2}\mathbf{P}\mathbf{S}^{1/2}
$$

with $f=1$ for the spin-summed restricted density and $f=2$ for the spin-blocked generalized density, by the same argument as for the Mayer bond order.
