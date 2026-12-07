# Universal Force Field

This document explains the Universal Force Field (UFF) of Rappé, Casewit, Goddard, Skiff, and Rappé (J. Am. Chem. Soc. 114, 10024, 1992) and how the molecular viewer uses it to clean up the geometry of molecules built in the edit mode. UFF is a classical force field whose parameters are derived from simple atomic properties, so it covers every element of the periodic table and produces chemically sensible structures within milliseconds, which makes it an ideal starting point before an electronic structure geometry optimization.

---

## I. Atom Typing

### 1. Atom Type Labels

Every atom is assigned a five-character label, where the first two characters hold the element symbol (padded with an underscore for one-letter elements), the third character encodes the hybridization or coordination geometry (1 for linear, 2 for trigonal, R for resonant, 3 for tetrahedral, 4 for square planar, and 6 for octahedral), and the last characters hold the formal oxidation state of metals, e.g. `C_3`, `N_R`, or `Fe6+2`. Each type carries a bond radius $r_i$, a natural bond angle $\theta_i^0$, a van der Waals distance $x_i$ and well depth $D_i$, an effective charge $Z_i$, torsional barriers $V_i$ and $U_i$, and a GMP electronegativity $\chi_i$.

### 2. Hybridization from Bond Perception

The viewer perceives covalent bonds and integer bond orders from the interatomic distances, and the type of every atom follows from its steric number. For an atom with $n$ bonded neighbors, typical valence $v$, $l$ lone pairs, and bond order sum $s$, the steric number is

$$
N=n+\max(0,v-s)+\max\left(0,l-\left\lceil\frac{\max(0,s-v)}{2}\right\rceil\right)
$$

where the second term counts open valences that will later carry hydrogens and the last term removes lone pairs consumed by hypervalent bonding, such as in sulfoxides, sulfones, or nitro groups. Steric numbers of 2, 3, and 4 give the hybridizations 1, 2, and 3. Phosphorus types follow the bond order sum (`P_3+3`, `P_3+5`), sulfur uses `S_R` and `S_2` for resonant and trigonal centers and otherwise follows the bond order sum (`S_3+2`, `S_3+4`, `S_3+6`), hydrogen bridging two boron atoms becomes `H_b`, and elements without hybridization rules take their first non-octahedral type of the parameter table up to four neighbors and their octahedral type above.

### 3. Aromaticity and Resonance

Five- and six-membered rings are found as the smallest ring closed by every bond. A ring is aromatic when it holds six pi electrons, evaluated iteratively so each atom with a double bond inside the ring itself or inside a bond-fused five- or six-membered ring already marked aromatic donates one electron and each singly bonded atom with a lone pair, such as the nitrogen of pyrrole or the oxygen of furan, donates two. Atoms of aromatic rings receive the resonant type R and the bonds between them the order 1.5. A nitrogen with a lone pair bonded to a trigonal atom, as in amides or anilines, is also resonant, and the bond between a resonant nitrogen and a carbonyl carbon gets the amide order 1.41.

---

## II. Energy Expression

The total energy in kcal/mol for Cartesian positions in Angstrom is the sum

$$
E=E_R+E_\theta+E_\phi+E_\omega+E_{vdW}
$$

of bond stretching, angle bending, torsion, inversion, and van der Waals terms, while electrostatics are omitted as in the standard UFF without partial charges.

### 4. Bond Stretching

Each bond between atoms $i$ and $j$ with bond order $n$ is a harmonic spring $E_R=\frac{1}{2}k_{ij}(r-r_{ij})^2$ whose rest length

$$
r_{ij}=r_i+r_j-\lambda(r_i+r_j)\ln n-\frac{r_ir_j(\sqrt{\chi_i}-\sqrt{\chi_j})^2}{\chi_ir_i+\chi_jr_j}
$$

contains the Pauling bond order correction with $\lambda=0.1332$ and the O'Keefe–Breese electronegativity correction. The force constant follows the generalized Badger rule

$$
k_{ij}=\frac{2GZ_iZ_j}{r_{ij}^3}
$$

with $G=332.06$ kcal Å/mol.

### 5. Angle Bending

For the angle $\theta$ between bonds $i$–$j$ and $j$–$k$ with the natural angle $\theta_0$ of the center $j$, the force constant is

$$
K_{ijk}=\frac{2GZ_iZ_k}{r_{ik}^5}\left[3r_{ij}r_{jk}(1-\cos^2\theta_0)-r_{ik}^2\cos\theta_0\right]
$$

where $r_{ik}^2=r_{ij}^2+r_{jk}^2-2r_{ij}r_{jk}\cos\theta_0$. A general center uses the Fourier expansion

$$
E_\theta=K_{ijk}\left(C_0+C_1\cos\theta+C_2\cos2\theta\right)
$$

with $C_2=1/(4\sin^2\theta_0)$, $C_1=-4C_2\cos\theta_0$, and $C_0=C_2(2\cos^2\theta_0+1)$, which has its minimum at $\theta_0$. Centers with $\theta_0=180°$ use $E_\theta=K_{ijk}(1+\cos\theta)$, while trigonal planar centers with $\theta_0=120°$ and square planar or octahedral centers with $\theta_0=90°$ and at least four neighbors use

$$
E_\theta=\frac{K_{ijk}}{n^2}\left[1-\cos(n\theta)\right]
$$

with $n=3$ and $n=4$. Since all forms are polynomials in $\cos\theta$, the implementation stores each bend as a quartic polynomial in $\cos\theta$. The gradient of every bend vanishes at $\theta=180°$, so the center of a straight angle whose energy drops on bending is displaced by 0.02 Å perpendicular to the bonds before the minimization starts.

### 6. Torsions

The torsion about a bond $j$–$k$ between sp2 or sp3 main-group atoms is

$$
E_\phi=\frac{V}{2}\left[1-\cos(n\phi_0)\cos(n\phi)\right]
$$

where the barrier $V$ is divided by the number of dihedrals about the bond. A bond between two sp3 atoms uses $V=\sqrt{V_jV_k}$, $n=3$, and $\phi_0=60°$, while single bonds between two group 16 atoms use $n=2$, $\phi_0=90°$, and $V_j=2$ kcal/mol for oxygen or 6.8 kcal/mol otherwise. A bond between two sp2 atoms uses

$$
V=5\sqrt{U_jU_k}(1+4.18\ln n_{jk})
$$

with $n=2$ and $\phi_0=180°$. A bond between an sp2 and an sp3 atom uses $V=1$ kcal/mol, $n=6$, and $\phi_0=0°$, except for a single bond between an sp3 group 16 atom and an sp2 atom outside group 16, which uses the sp2 barrier with $n=2$ and $\phi_0=90°$, and a single bond where the sp2 central atom is bonded to an sp2 end atom, as in propene, which uses $V=2$ kcal/mol, $n=3$, and $\phi_0=180°$. The gradient of a torsion vanishes on its barrier top, where $E_\phi=V$, as in an eclipsed ethane, so the end atom $l$ of every such torsion is rotated by 0.02 Å about the bond $j$–$k$ before the minimization starts.

### 7. Inversions

Every three-coordinate sp2 carbon, nitrogen, or oxygen and every three-coordinate group 15 atom $j$ gets three inversion terms, one for each neighbor $l$ leaving the plane of the other two neighbors $i$ and $k$. With the Wilson angle $\omega$ between the bond $j$–$l$ and the plane $ijk$, the energy is

$$
E_\omega=K\left(C_0+C_1\cos\omega+C_2\cos2\omega\right)
$$

where planar centers use $C_0=1$, $C_1=-1$, $C_2=0$, and $K=6/3$ kcal/mol, or $K=50/3$ kcal/mol for a carbon bonded to a carbonyl oxygen. Group 15 centers use $C_2=1$, $C_1=-4\cos\omega_0$, $C_0=-(C_1\cos\omega_0+C_2\cos2\omega_0)$, and $K=22/[3(C_0+C_1+C_2)]$ kcal/mol, with $\omega_0$ equal to 84.4339° for phosphorus, 86.9735° for arsenic, 87.7047° for antimony, and 90° for bismuth. The gradient follows from $\cos\omega=\sin Y$, where $\cos Y=\mathbf{m}\cdot\mathbf{c}/(|\mathbf{m}||\mathbf{c}|)$ for the bond vectors $\mathbf{a}$, $\mathbf{b}$, and $\mathbf{c}$ from $j$ to $i$, $k$, and $l$ and the plane normal $\mathbf{m}=\mathbf{a}\times\mathbf{b}$.

### 8. Van der Waals Interactions

All atom pairs separated by more than two bonds interact through the Lennard-Jones potential

$$
E_{vdW}=D_{ij}\left[\left(\frac{x_{ij}}{r}\right)^{12}-2\left(\frac{x_{ij}}{r}\right)^6\right]
$$

with the geometric mean combination rules $x_{ij}=\sqrt{x_ix_j}$ and $D_{ij}=\sqrt{D_iD_j}$, and pairs beyond $4x_{ij}$ are neglected, where every pair energy is shifted by its value at $r=4x_{ij}$ so that it vanishes continuously at the cutoff without changing the forces.

---

## III. Minimization

### 9. Limited-Memory BFGS

The energy is minimized with the limited-memory BFGS method, which builds the search direction $\mathbf{d}=-\mathbf{H}\mathbf{g}$ from the last eight position differences $\mathbf{s}_k$ and gradient differences $\mathbf{y}_k$ with the two-loop recursion and the initial inverse Hessian $\gamma\mathbf{I}$, where $\gamma=\mathbf{s}^T\mathbf{y}/\mathbf{y}^T\mathbf{y}$ of the latest pair. The step is scaled so that no atom moves by more than 0.3 Å and is halved until the Armijo condition

$$
E(\mathbf{x}+\alpha\mathbf{d})\le E(\mathbf{x})+10^{-4}\alpha\mathbf{g}^T\mathbf{d}
$$

holds. Pairs violating the curvature condition $\mathbf{s}^T\mathbf{y}>0$ are discarded, the history is reset whenever the direction is not a descent direction, and the minimization stops when the largest atomic gradient falls below 0.01 kcal/(mol Å), when a step lowers the energy by less than $10^{-7}$ kcal/mol, when no lower energy is found, or after 2000 steps. The energy terms are accumulated in double precision so that the line search still resolves energy differences near the minimum, while positions and gradients are kept in single precision.
