# Universal Force Field

## Algorithmic Overview

The Universal Force Field (UFF) of Rappé, Casewit, Colwell, Goddard, and Skiff quickly gives a chemically sensible structure for any element of the periodic table. The structure is a good starting point for an optimization with an electronic structure method. Every atom gets a type from its element, hybridization, and environment. All force constants and reference geometries are then built from a small set of atomic parameters by combination rules.

To determine the types, the covalent bonds and bond orders, the steric numbers, the aromatic rings, and the resonant centers are inferred from the geometry. The energy is a sum of bond stretching, angle bending, torsion, inversion, and van der Waals terms. It is minimized with respect to the Cartesian coordinates by the limited-memory BFGS method.

## Theoretical Derivation

### Notation

Atoms are $i,j,k,l$ with positions $\mathbf{x}_i$, $r_{ij}=|\mathbf{x}_i-\mathbf{x}_j|$ is an interatomic distance, $\theta$ a bond angle, $\phi$ a dihedral angle, and $\omega$ an inversion angle. Each atom type carries a bond radius $r_i$, a natural angle $\theta_i^0$, a van der Waals distance $x_i$ and well depth $D_i$, an effective charge $Z_i$, torsional barriers $V_i$ and $U_i$, and a GMP electronegativity $\chi_i$. Energies are in kcal/mol and distances in Å.

### Atom Types

A type label consists of the element symbol, a geometry character (1 linear, 2 trigonal, R resonant, 3 tetrahedral, 4 square planar, 6 octahedral), and, for some elements, a formal oxidation state, e.g. `C_3`, `N_R`, or `Fe6+2`. The geometry follows from the steric number of the atom, the number of its σ bonds plus lone pairs. For an atom with $n$ bonded neighbors, typical valence $v$, $l$ lone pairs, and bond order sum $s$,

$$
N_{\text{st}}=n+\max(0,v-s)+\max\left(0,l-\left\lceil\frac{\max(0,s-v)}{2}\right\rceil\right)
$$

The second term counts unsatisfied valences that will be saturated by hydrogen, and the third removes the lone pairs that hypervalent bonding consumes, as in sulfoxides or nitro groups. Steric numbers 2, 3, and 4 correspond to the hybridizations sp, sp², and sp³. A ring with six π electrons is aromatic by Hückel's rule. An atom with an endocyclic double bond donates one electron, and a singly bonded atom with a lone pair, such as the nitrogen of pyrrole, donates two. Aromatic atoms are resonant, and the bonds between them have order 1.5. A nitrogen with a lone pair conjugated to a trigonal neighbor, as in amides and anilines, is also resonant, and the amide C–N bond has order 1.41.

### Energy Expression

The total energy is

$$
E=E_R+E_\theta+E_\phi+E_\omega+E_{\text{vdW}}
$$

where electrostatics are omitted, as in the standard parameterization without partial charges.

### Bond Stretching

The rest length of a bond of order $n$ between atoms $i$ and $j$ is the sum of the radii, corrected by Pauling's bond order term and the O'Keefe–Breese electronegativity term,

$$
r_{ij}^0=(r_i+r_j)(1-\lambda\ln n)-\frac{r_ir_j(\sqrt{\chi_i}-\sqrt{\chi_j})^2}{\chi_ir_i+\chi_jr_j},\quad\lambda=0.1332
$$

The force constant follows from a generalization of Badger's rule. Modeling the bond as the Coulomb interaction of effective charges, $E=GZ_iZ_j/r$, gives the second derivative $2GZ_iZ_j/r^3$ at the rest length. The energy is

$$
E_R=\frac{1}{2}k_{ij}(r_{ij}-r_{ij}^0)^2,\quad k_{ij}=\frac{2GZ_iZ_j}{(r_{ij}^0)^3},\quad G=332.06\text{ kcal Å/mol}
$$

### Angle Bending

For the angle $\theta$ at center $j$ between bonds to $i$ and $k$, the 1–3 distance at the natural angle is $(r_{ik}^0)^2=(r_{ij}^0)^2+(r_{jk}^0)^2-2r_{ij}^0r_{jk}^0\cos\theta_0$. The second derivative of the Coulomb model $GZ_iZ_k/r_{ik}$ with respect to $\theta$, divided by $r_{ij}^0r_{jk}^0$, gives the force constant

$$
K_{ijk}=\frac{2GZ_iZ_k}{(r_{ik}^0)^5}\left[3r_{ij}^0r_{jk}^0(1-\cos^2\theta_0)-(r_{ik}^0)^2\cos\theta_0\right]
$$

A general center uses the Fourier expansion

$$
E_\theta=K_{ijk}\left(C_0+C_1\cos\theta+C_2\cos2\theta\right)
$$

The coefficients follow from requiring a minimum at $\theta_0$, $\partial E_\theta/\partial\theta=0$, together with the curvature $\partial^2E_\theta/\partial\theta^2=K_{ijk}$ there and $E_\theta(\theta_0)=0$. This gives

$$
C_2=\frac{1}{4\sin^2\theta_0},\quad C_1=-4C_2\cos\theta_0,\quad C_0=C_2(2\cos^2\theta_0+1)
$$

Linear centers use $E_\theta=K_{ijk}(1+\cos\theta)$. Trigonal planar centers, and square planar or octahedral centers, use

$$
E_\theta=\frac{K_{ijk}}{n^2}\left[1-\cos(n\theta)\right]
$$

with $n=3$ and $n=4$, respectively. The minima lie at all multiples of $2\pi/n$. Square planar and octahedral centers can therefore have both cis (90°) and trans (180°) arrangements.

### Torsions

The torsion about a bond $j$–$k$ is

$$
E_\phi=\frac{V}{2}\left[1-\cos(n\phi_0)\cos(n\phi)\right]
$$

with the barrier $V$ divided among all dihedrals about the bond. The parameters depend on the hybridizations of $j$ and $k$:

- Two sp³ atoms use $V=\sqrt{V_jV_k}$, $n=3$, and $\phi_0=60°$. For a single bond between two group 16 atoms, $n=2$ and $\phi_0=90°$, with $V_j=2$ kcal/mol for oxygen and $6.8$ kcal/mol otherwise.
- Two sp² atoms use $V=5\sqrt{U_jU_k}(1+4.18\ln n_{jk})$, $n=2$, and $\phi_0=180°$, which increases the barrier with the π bond order $n_{jk}$.
- An sp² and an sp³ atom use $V=1$ kcal/mol, $n=6$, and $\phi_0=0°$. Two exceptions apply. A single bond between an sp³ group 16 atom and an sp² atom outside group 16 uses the sp² barrier with $n=2$ and $\phi_0=90°$. A single bond whose sp² atom is itself bonded to another sp² atom, as in propene, uses $V=2$ kcal/mol, $n=3$, and $\phi_0=180°$.

### Inversions

A three-coordinate center $j$ with neighbors $i$, $k$, and $l$ has the inversion angle $\omega$ between the bond $j$–$l$ and the plane $ijk$. With the bond vectors $\mathbf{a}$, $\mathbf{b}$, and $\mathbf{c}$ from $j$ to $i$, $k$, and $l$, the normal is $\mathbf{m}=\mathbf{a}\times\mathbf{b}$, and

$$
\cos\omega=\sin Y,\quad\cos Y=\frac{\mathbf{m}\cdot\mathbf{c}}{|\mathbf{m}||\mathbf{c}|}
$$

The energy

$$
E_\omega=K\left(C_0+C_1\cos\omega+C_2\cos2\omega\right)
$$

is summed over the three choices of the out-of-plane neighbor $l$. Planar sp² carbon, nitrogen, and oxygen centers use $C_0=1$, $C_1=-1$, $C_2=0$, and $K=6/3$ kcal/mol, or $50/3$ kcal/mol for a carbon bonded to a carbonyl oxygen. Pyramidal group 15 centers place the minimum at their natural angle $\omega_0$, with $C_2=1$, $C_1=-4\cos\omega_0$, $C_0=-(C_1\cos\omega_0+C_2\cos2\omega_0)$, and $K=22/[3(C_0+C_1+C_2)]$ kcal/mol. The natural angle $\omega_0$ is 84.4339° for phosphorus, 86.9735° for arsenic, 87.7047° for antimony, and 90° for bismuth.

### Van der Waals Interactions

Atom pairs separated by more than two bonds interact through the Lennard-Jones 12–6 potential

$$
E_{\text{vdW}}=D_{ij}\left[\left(\frac{x_{ij}}{r}\right)^{12}-2\left(\frac{x_{ij}}{r}\right)^6\right],\quad x_{ij}=\sqrt{x_ix_j},\quad D_{ij}=\sqrt{D_iD_j}
$$

with its minimum $-D_{ij}$ at $r=x_{ij}$. Pairs beyond $4x_{ij}$ are neglected. To avoid a jump of the energy at this cutoff, each pair energy is shifted by its value at $r=4x_{ij}$, which does not change the forces.

### Minimization

The energy is minimized with the limited-memory BFGS method. With the most recent $m$ steps $\mathbf{s}_k=\mathbf{x}_{k+1}-\mathbf{x}_k$ and gradient changes $\mathbf{y}_k=\mathbf{g}_{k+1}-\mathbf{g}_k$, the BFGS inverse Hessian update

$$
\mathbf{H}_{k+1}=(\mathbf{I}-\rho_k\mathbf{s}_k\mathbf{y}_k^T)\mathbf{H}_k(\mathbf{I}-\rho_k\mathbf{y}_k\mathbf{s}_k^T)+\rho_k\mathbf{s}_k\mathbf{s}_k^T,\quad\rho_k=\frac{1}{\mathbf{y}_k^T\mathbf{s}_k}
$$

is applied implicitly to the gradient by the two-loop recursion. The initial matrix is $\mathbf{H}_0=\gamma\mathbf{I}$ with $\gamma=\mathbf{s}^T\mathbf{y}/\mathbf{y}^T\mathbf{y}$ of the latest pair, which gives the search direction $\mathbf{d}=-\mathbf{H}\mathbf{g}$ in $\mathcal{O}(mn)$ operations. The update stays positive definite only if the curvature condition $\mathbf{s}_k^T\mathbf{y}_k>0$ holds, so pairs that violate it are discarded. The step length $\alpha$ is reduced by backtracking until the Armijo sufficient decrease condition holds,

$$
E(\mathbf{x}+\alpha\mathbf{d})\le E(\mathbf{x})+c_1\alpha\mathbf{g}^T\mathbf{d},\quad c_1=10^{-4}
$$
