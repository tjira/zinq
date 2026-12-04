# Geometry Optimization

This document provides a highly detailed, mathematically rigorous, yet simple and intuitive explanation of geometry optimization methods and how they are implemented in our framework. If you want to understand how a computer can automatically adjust the positions of atoms in a molecule to find its most stable, lowest-energy shape, this guide is written step-by-step for you.

---

## I. Optimization Methods

To understand geometry optimization, we must first think of the potential energy of a molecule as a hilly landscape, which we call the potential energy surface. The coordinates of the atoms define our position on this landscape, and the total energy of the molecule is the height of the hills. When we build a molecule in a computer, our initial guess for the positions of the atoms will usually place us somewhere on the side of a hill. In nature, molecules want to be in their most stable state, which corresponds to the lowest possible energy at the bottom of a valley (a local minimum). Geometry optimization is the process of calculating the forces on the atoms and moving them step-by-step downhill until we reach the bottom of the valley.

### 1. Steepest Descent Method

The steepest descent method is the simplest optimization algorithm. It works by calculating the gradient of the energy with respect to the coordinates of the atoms (which is the negative of the force acting on the atoms) and moving the coordinates directly in the downhill direction. At each iteration $k$, the coordinates are updated as

$$
\mathbf{x}_{k+1}=\mathbf{x}_k-\alpha\mathbf{g}_k
$$

where $\mathbf{x}_k$ is a vector containing the coordinates of all the atoms, $\mathbf{g}_k$ is the gradient of the energy at those coordinates, and $\alpha$ is a small number representing the step size. This method is highly robust when we are far away from the minimum because it always points downhill. However, as we get closer to the bottom of the valley, it tends to oscillate back and forth across the valley floor, resulting in very slow convergence.

### 2. Broyden–Fletcher–Goldfarb–Shanno Method

To avoid the oscillations of the steepest descent method, we use the Broyden–Fletcher–Goldfarb–Shanno (BFGS) method. BFGS is a quasi-Newton method that uses information about both the slope (gradient) and the curvature of the energy surface. The curvature is represented by the Hessian matrix, which contains the second derivatives of the energy. Instead of calculating the expensive Hessian matrix from scratch at every step, BFGS builds an approximation of the inverse Hessian matrix, which we denote as $\mathbf{H}_k$. The coordinates are updated at each step as

$$
\mathbf{x}_{k+1}=\mathbf{x}_k-\alpha\mathbf{H}_k\mathbf{g}_k
$$

where the inverse Hessian matrix $\mathbf{H}_k$ scales and rotates the step direction to point directly towards the minimum, allowing the optimizer to take large, efficient steps. The step factor is $\alpha=1$, the full quasi-Newton step that gives BFGS its superlinear convergence near the minimum, unless the step has to be shortened by the trust radius or by backtracking as described in the safeguards below.

---

## II. Hessian Update and Convergence

### 3. BFGS Update Formula

At the start of the optimization, we do not know the curvature of the energy surface. By default the first inverse Hessian $\mathbf{H}_0$ is built from the Lindh model Hessian described in Section III, which already knows the typical stiffness of bonds, angles, and torsions. With the `hessian` option set to `identity`, the very first step instead uses the identity matrix as the approximate inverse Hessian $\mathbf{H}_0$. The identity carries the wrong units and magnitude, since typical Cartesian force constants of bonds and angles are between roughly $0.1$ and $0.7$ Hartree/bohr², so as soon as the first curvature pair is known, and before it is used in the update, the initial matrix is replaced by the self-scaled guess

$$
\mathbf{H}_0=\frac{\mathbf{y}_0^{\text{T}}\mathbf{s}_0}{\mathbf{y}_0^{\text{T}}\mathbf{y}_0}\mathbf{I}
$$

which is the inverse of the average curvature along the first step (Shanno–Phua scaling) and gives early steps of the right length. This scaling is applied only to the identity guess, because the model Hessian already has the right units and magnitude. As we take steps, we measure the change in our positions and the change in the gradients to learn about the curvature of the landscape. We define the position change vector as $\mathbf{s}_k=\mathbf{x}_{k+1}-\mathbf{x}_k$ and the gradient change vector as $\mathbf{y}_k=\mathbf{g}_{k+1}-\mathbf{g}_k$. The approximate inverse Hessian matrix is updated at each step using the formula

$$
\mathbf{H}_{k+1}=\mathbf{H}_k-\rho_k\left(\mathbf{s}_k\mathbf{u}_k^{\text{T}}+\mathbf{u}_k\mathbf{s}_k^{\text{T}}\right)+c_k\mathbf{s}_k\mathbf{s}_k^{\text{T}}
$$

where the intermediate variables are defined as $\mathbf{u}_k=\mathbf{H}_k\mathbf{y}_k$, $\rho_k=1/(\mathbf{y}_k^{\text{T}}\mathbf{s}_k)$, and $c_k=(\mathbf{y}_k^{\text{T}}\mathbf{u}_k/\mathbf{y}_k^{\text{T}}\mathbf{s}_k+1)/(\mathbf{y}_k^{\text{T}}\mathbf{s}_k)$. This update formula ensures that the approximate inverse Hessian remains symmetric and positive-definite, guaranteeing that every step we take is guaranteed to go downhill.

### 4. Implementation Details and Safeguards

In our codebase, a molecule's coordinates are stored as a 2D matrix of shape `N_atoms x 3`. For the matrix-vector multiplications required by the BFGS algorithm, we temporarily flatten this matrix into a 1D vector of length `3 * N_atoms`. To prevent numerical errors, the code implements safeguards such that if the dot product of the coordinate change and gradient change $\mathbf{y}_k^{\text{T}}\mathbf{s}_k$ is negative or smaller than $10^{-12}$, or if the cosine of the angle between $\mathbf{s}_k$ and $\mathbf{y}_k$ is below $0.05$, we skip the BFGS update for that step. This prevents division by zero and ensures that the inverse Hessian does not become corrupted due to numerical noise or tiny steps near the minimum.

The quasi-Newton step is only trustworthy in a region where the quadratic model of the energy holds, so its length is clamped to the trust radius $\Delta$ (the `trust_radius` option, $0.3$ by default, in bohr for Cartesian coordinates and in the mixed bohr and radian units of the step vector for internal coordinates), which gives the step factor

$$
\alpha=\min\left(1,\frac{\Delta}{\|\mathbf{H}_k\mathbf{g}_k\|}\right)
$$

and prevents the large overshoots that an inaccurate early Hessian would otherwise cause. If the energy of the new geometry is nevertheless higher than the energy of the previous accepted geometry, the step is rejected and retried from the previous geometry along the same Cartesian displacement with half the step factor, repeated until the energy decreases. The approximate inverse Hessian is kept during this backtracking, because the curvature it has learned is still valid and discarding it would restart the optimization from steepest descent.

### 5. Convergence Criteria

To determine when we have reached the bottom of the valley, we monitor the forces acting on the atoms. The optimization is considered converged when the root-mean-square (RMS) and maximum values of the gradient components fall below a user-specified threshold. At this point, the forces on the atoms are virtually zero, meaning the molecule has reached a stable equilibrium geometry.

---

## III. Model Hessian and Internal Coordinates

### 6. Redundant Internal Coordinates

Cartesian coordinates mix stiff and soft motions, because moving a single atom stretches bonds, bends angles, and twists torsions at the same time. The Hessian is then strongly coupled and its eigenvalues span several orders of magnitude, from about $0.5$ Hartree/bohr² for a bond stretch to below $0.01$ Hartree/bohr² for a hydrogen bond or a torsion, and BFGS needs many iterations to learn the soft directions. Internal coordinates follow the chemical structure, so the Hessian in them is nearly diagonal and a diagonal model of it is already a good guess. With the `coordinates` option set to `internal`, which is the default, the optimization is carried out in a redundant set of primitive internal coordinates $\mathbf{q}$ built once from the starting geometry. Two atoms are bonded when their distance is below $1.3$ times the sum of their Bragg–Slater radii. If the bonds split the molecule into several fragments, the closest pair of atoms in different fragments is bonded, and this is repeated until the molecule is connected, which turns the strongest contact between fragments, such as a hydrogen bond, into a coordinate. Every pair of bonds sharing an atom defines a bond angle, and every chain of three bonds whose two angles are not linear defines a dihedral angle. An atom $b$ with exactly three bonded neighbors $a$, $c$, and $d$ also gets the improper torsion $a$–$b$–$c$–$d$, evaluated with the dihedral formula, because its out-of-plane motion is only of second order in the bond angles near a planar arrangement and would otherwise make the coordinate set nearly singular. A bond angle above $175^\circ$ is replaced by two linear bends, because the angle itself has a singular derivative at $180^\circ$. For a linear triple $a$–$b$–$c$ with unit vectors $\mathbf{u}=(\mathbf{r}_a-\mathbf{r}_b)/|\mathbf{r}_a-\mathbf{r}_b|$ and $\mathbf{v}=(\mathbf{r}_c-\mathbf{r}_b)/|\mathbf{r}_c-\mathbf{r}_b|$, the two linear bends are

$$
q_n=\mathbf{w}_n^{\text{T}}(\mathbf{u}+\mathbf{v})
$$

where $\mathbf{w}_1$ and $\mathbf{w}_2$ are two fixed unit vectors orthogonal to each other and to the starting axis $\mathbf{r}_c-\mathbf{r}_a$, so that $q_n$ vanishes for the linear arrangement and measures the bend in two perpendicular planes.

The derivatives of the primitives with respect to the Cartesian coordinates form the Wilson matrix $B_{ij}=\partial q_i/\partial x_j$. The derivative of a bond length is the unit vector along the bond, the derivative of the angle $\theta$ between $\mathbf{u}$ and $\mathbf{v}$ is $(\mathbf{u}\cos\theta-\mathbf{v})/(|\mathbf{r}_a-\mathbf{r}_b|\sin\theta)$ for the atom $a$, the analogous expression for the atom $c$, and minus their sum for the central atom, and the dihedral derivatives follow Blondel and Karplus. The derivatives of the linear bends follow from $\partial(\mathbf{w}^{\text{T}}\mathbf{u})/\partial\mathbf{r}_a=(\mathbf{w}-(\mathbf{w}^{\text{T}}\mathbf{u})\mathbf{u})/|\mathbf{r}_a-\mathbf{r}_b|$. The fixed vectors $\mathbf{w}_n$ make the linear bends change under a rigid rotation of a molecule that is not exactly linear, so the infinitesimal rigid translations and rotations about the centroid are orthonormalized and projected out of every row of $\mathbf{B}$. All primitives are then invariant to rigid motion, and no step can translate or rotate the molecule. Because the set is redundant, the matrix $\mathbf{G}=\mathbf{B}\mathbf{B}^{\text{T}}$ is singular and is inverted as the pseudoinverse $\mathbf{G}^-$ from its eigendecomposition, discarding eigenvalues below $10^{-8}$. The coordinate set is complete when the rank of $\mathbf{G}$ equals the number of internal degrees of freedom, which is $3N-6$ for a nonlinear molecule, $3N-5$ for a linear molecule, and zero for a single atom. If the rank is lower, the optimization falls back to Cartesian coordinates.

The internal gradient and the step projected onto the nonredundant space are

$$
\mathbf{g}_q=\mathbf{G}^-\mathbf{B}\mathbf{g}_x,\qquad\Delta\mathbf{q}=-\mathbf{B}\mathbf{B}^{\text{T}}\mathbf{G}^-\mathbf{H}\mathbf{g}_q
$$

where $\mathbf{B}\mathbf{B}^{\text{T}}\mathbf{G}^-=\mathbf{G}\mathbf{G}^-$ is the projector onto the space of internal displacements that a Cartesian displacement can actually produce. The BFGS update of Section II is applied unchanged to the internal vectors $\mathbf{s}_k=\mathbf{q}_{k+1}-\mathbf{q}_k$ and $\mathbf{y}_k=\mathbf{g}_{q,k+1}-\mathbf{g}_{q,k}$, where differences of dihedral angles are wrapped into the interval $(-\pi,\pi]$.

### 7. Back-Transformation to Cartesian Coordinates

The internal coordinates are curvilinear functions of the Cartesian coordinates, so the Cartesian geometry that realizes the step $\Delta\mathbf{q}$ is found iteratively. Starting from $\mathbf{x}^{(0)}=\mathbf{x}_k$ with the matrices $\mathbf{B}$ and $\mathbf{G}^-$ of the current geometry, the geometry is updated as

$$
\mathbf{x}^{(n+1)}=\mathbf{x}^{(n)}+\mathbf{B}^{\text{T}}\mathbf{G}^-\left(\mathbf{q}_k+\Delta\mathbf{q}-\mathbf{q}(\mathbf{x}^{(n)})\right)
$$

until the root-mean-square Cartesian change falls below $10^{-7}$ bohr. The first iteration is the linear step, and if the iterations stop converging, which happens for large steps through strongly curved coordinates, the linear step is used instead.

### 8. Lindh Model Hessian

The Lindh model Hessian assigns every primitive a force constant that decays with the distances of the atoms involved. For atoms $i$ and $j$ at the distance $r_{ij}$ it uses the factor

$$
\rho_{ij}=\exp\left(\alpha_{ij}\left(r_{\text{ref},ij}^2-r_{ij}^2\right)\right)
$$

where $\alpha_{ij}$ and $r_{\text{ref},ij}$ depend only on the periodic table rows of the two atoms. The exponent is $\alpha=1.0$ bohr⁻² for two first-row atoms, $0.3949$ bohr⁻² for a first-row atom with a heavier one, and $0.28$ bohr⁻² otherwise, and the reference distance is $r_{\text{ref}}=1.35$, $2.10$, $2.53$, $2.87$, and $3.40$ bohr for the row pairs (1,1), (1,2), (1,3), (2,2), and (2,3) or (3,3), with rows beyond the third treated as the third. The force constants are $k=k_r\rho_{ab}$ for a bond, $k=k_\varphi\rho_{ab}\rho_{bc}$ for an angle or a linear bend, $k=k_\tau\rho_{ab}\rho_{bc}\rho_{cd}$ for a dihedral, and $k=k_\tau\rho_{ab}\rho_{bc}\rho_{bd}$ for an improper torsion, with $k_r=0.45$, $k_\varphi=0.15$, and $k_\tau=0.005$ in atomic units. A covalent bond has $\rho\approx1$, while a hydrogen bond at about $3.6$ bohr has $\rho\approx0.03$, so the model correctly predicts that the intermolecular modes are tens of times softer than the intramolecular ones. Every force constant is floored at $10^{-3}$ to keep the inverse model bounded. In internal coordinates the model Hessian is the diagonal matrix $\mathbf{K}$ of these force constants and the initial inverse Hessian is $\mathbf{H}_0=\mathbf{K}^{-1}$. In Cartesian coordinates the model Hessian is assembled as $\mathbf{B}^{\text{T}}\mathbf{K}\mathbf{B}$ from the same primitives, and its inverse is computed from the eigendecomposition with every eigenvalue floored at $10^{-3}$, which leaves the zero-curvature translations and rotations harmless because the gradient has no component along them.

