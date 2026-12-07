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

To avoid the oscillations of the steepest descent method, we use the Broyden–Fletcher–Goldfarb–Shanno (BFGS) method. BFGS is a quasi-Newton method that uses information about both the slope (gradient) and the curvature of the energy surface. The curvature is represented by the Hessian matrix, which contains the second derivatives of the energy. Instead of calculating the expensive Hessian matrix from scratch at every step, BFGS builds an approximation of it, which we denote as $\mathbf{H}_k$, and models the energy around the current geometry by the quadratic function

$$
E(\mathbf{x}_k+\mathbf{p})\approx E_k+\mathbf{g}_k^{\text{T}}\mathbf{p}+\frac{1}{2}\mathbf{p}^{\text{T}}\mathbf{H}_k\mathbf{p}
$$

whose minimum lies at the Newton step $\mathbf{p}=-\mathbf{H}_k^{-1}\mathbf{g}_k$. The Newton step gives BFGS its superlinear convergence near the minimum, but it points uphill whenever the model has a negative curvature and it becomes very long along soft directions. The step is therefore taken by the rational function optimization (RFO) method of Section II, inside a trust radius that adapts to how well the model predicts the energy.

---

## II. Hessian Update and Step Control

### 3. BFGS Update Formula

At the start of the optimization, we do not know the curvature of the energy surface. By default the first Hessian $\mathbf{H}_0$ is the Lindh model Hessian described in Section III, which already knows the typical stiffness of bonds, angles, and torsions. With the `hessian` option set to `identity`, the very first step instead uses the identity matrix as the approximate Hessian $\mathbf{H}_0$. The identity carries the wrong units and magnitude, since typical Cartesian force constants of bonds and angles are between roughly $0.1$ and $0.7$ Hartree/bohr², so as soon as the first curvature pair is known, and before it is used in the update, the initial matrix is replaced by the self-scaled guess

$$
\mathbf{H}_0=\frac{\mathbf{y}_0^{\text{T}}\mathbf{y}_0}{\mathbf{y}_0^{\text{T}}\mathbf{s}_0}\mathbf{I}
$$

which is the average curvature along the first step (Shanno–Phua scaling) and gives early steps of the right length. This scaling is applied only to the identity guess, because the model Hessian already has the right units and magnitude. As we take steps, we measure the change in our positions and the change in the gradients to learn about the curvature of the landscape. We define the position change vector as $\mathbf{s}_k=\mathbf{x}_{k+1}-\mathbf{x}_k$ and the gradient change vector as $\mathbf{y}_k=\mathbf{g}_{k+1}-\mathbf{g}_k$. The approximate Hessian is updated at each step using the formula

$$
\mathbf{H}_{k+1}=\mathbf{H}_k+\frac{\mathbf{y}_k\mathbf{y}_k^{\text{T}}}{\mathbf{y}_k^{\text{T}}\mathbf{s}_k}-\frac{\mathbf{u}_k\mathbf{u}_k^{\text{T}}}{\mathbf{s}_k^{\text{T}}\mathbf{u}_k}
$$

where $\mathbf{u}_k=\mathbf{H}_k\mathbf{s}_k$. This update formula keeps the approximate Hessian symmetric and positive definite, and it reproduces the measured curvature along the last step, $\mathbf{H}_{k+1}\mathbf{s}_k=\mathbf{y}_k$. To prevent numerical errors, the update is skipped if $\mathbf{y}_k^{\text{T}}\mathbf{s}_k$ is negative or smaller than $10^{-12}$, if the cosine of the angle between $\mathbf{s}_k$ and $\mathbf{y}_k$ is below $0.05$, or if $\mathbf{s}_k^{\text{T}}\mathbf{u}_k$ is not strictly above $10^{-12}$. This ensures that the Hessian does not become corrupted due to numerical noise or tiny steps near the minimum.

### 4. Rational Function Optimization Step

The RFO step replaces the quadratic model by a rational function whose stationary point is found from the lowest eigenvalue $\lambda$ and the corresponding eigenvector of the augmented Hessian

$$
\begin{pmatrix}\mathbf{H}_k&\mathbf{g}_k\\\mathbf{g}_k^{\text{T}}&0\end{pmatrix}\begin{pmatrix}\mathbf{v}\\v_0\end{pmatrix}=\lambda\begin{pmatrix}\mathbf{v}\\v_0\end{pmatrix}
$$

as the step $\mathbf{p}=\mathbf{v}/v_0$. The lowest eigenvalue is never positive, so the step equals $\mathbf{p}=-(\mathbf{H}_k-\lambda\mathbf{I})^{-1}\mathbf{g}_k$, a Newton step with every curvature shifted up by $-\lambda$. Near the minimum the gradient vanishes, $\lambda\to0$, and the RFO step becomes the Newton step, while far from it the shift shortens the steps along soft and negative curvatures most, so that the step always goes downhill. If $v_0$ vanishes, the steepest descent direction $-\mathbf{g}_k$ is used instead. In Cartesian coordinates a rigid translation or rotation of the whole molecule does not change the energy, so the exact gradient has no component along these six directions, five for a linear molecule, and the true Hessian has zero curvature along rigid translations everywhere and along rigid rotations at stationary points (away from stationarity, rotating a nonzero gradient gives rotational curvature of the order of $|\mathbf{g}_k|$). A numerical gradient or a gradient evaluated on a DFT integration grid still carries small rigid components that can corrupt the step or the learned Hessian. The infinitesimal translations and rotations about the centroid are therefore orthonormalized at every geometry and projected out of the Cartesian gradient and out of the RFO step, so that no step moves the molecule rigidly. The vectors $\mathbf{s}_k$ and $\mathbf{y}_k$ are not projected, because away from a stationary point the gradient change contains a genuine rotational component of the order of $|\mathbf{g}_k||\mathbf{s}_k|$ that belongs to the curvature of the energy surface. In internal coordinates the same projection is already contained in the Wilson matrix of Section III.

### 5. Adaptive Trust Radius

The quadratic model is only trustworthy in a region around the current geometry, so the step is scaled down whenever the norm of the Cartesian displacement it produces is longer than the trust radius $\Delta$. The radius starts at the `trust_radius` option, $0.3$ bohr by default, and it never grows beyond this value. The radius is measured in Cartesian coordinates also for internal coordinate steps, because their mixed bohr and radian units do not bound the motion of the atoms, and a step of a given length in $\mathbf{q}$ can move the atoms by up to $1/\sqrt{\lambda_{\text{min}}}$ times as much, where $\lambda_{\text{min}}$ is the smallest nonzero eigenvalue of the matrix $\mathbf{G}$ of Section III. The back-transformation of Section III is curvilinear, so the internal step is rescaled by the ratio of $\Delta$ to the Cartesian norm and transformed again, up to ten times, until the norm exceeds $\Delta$ by at most one percent. Once the energy $E_{k+1}$ of the new geometry is known, the actual energy change is compared with the change $\Delta E_{\text{pred}}=\mathbf{g}_k^{\text{T}}\mathbf{p}+\frac{1}{2}\mathbf{p}^{\text{T}}\mathbf{H}_k\mathbf{p}$ predicted by the model through the ratio

$$
r=\frac{E_{k+1}-E_k}{\Delta E_{\text{pred}}}
$$

and the radius is doubled, up to its starting value, if $r>0.75$ and the full step, not shortened by backtracking, was longer than $0.8\Delta$, because the model is accurate and the step was limited by the radius. If $r<0.25$, the model is poor and the radius is set to a quarter of the step length, but never below the smaller of $10^{-2}$ bohr and the `trust_radius` option. The radius is not changed when the predicted decrease is below $10^{-8}$ Hartree, where the ratio is dominated by the noise of the SCF energies.

If the trial energy rises by more than $10^{-8}$ Hartree, is nonfinite, or an electronic solver fails to converge, BFGS retries from the last accepted geometry with half the trial displacement. A smaller rise is accepted, because near the minimum the energy changes reach the noise of SCF energies converged to the default threshold of $10^{-8}$ Hartree, and rejecting them would backtrack repeatedly without ever testing the convergence of an already converged gradient. The trust radius is reduced to the length of the retried step with a floor at the smaller of $10^{-2}$ bohr and the `trust_radius` option. The approximate Hessian and electronic guesses from the last accepted geometry are retained throughout backtracking. Once a shortened step is accepted, the trust radius can only shrink. If the iteration limit is reached, the last accepted geometry is restored.

### 6. Convergence Criteria

To determine when we have reached the bottom of the valley, we monitor both the forces acting on the atoms and how far the atoms still move. A small gradient alone is not enough, because on a flat part of the energy surface, such as the torsion of a hydrogen bond, the gradient is small while the geometry is still far from the minimum. After every accepted geometry $\mathbf{x}_{k+1}$ we therefore compute the root-mean-square (RMS) and maximum absolute values of the gradient components $\mathbf{g}_{k+1}$ and of the Cartesian displacement $\mathbf{x}_{k+1}-\mathbf{x}_k$ of the last accepted step. The optimization is converged when all of these values are below the limits of the `convergence` option, which are $3\cdot10^{-4}$ Hartree/bohr for the maximum and $10^{-4}$ Hartree/bohr for the RMS gradient (`gradient_max` and `gradient_rms`), and $4\cdot10^{-3}$ bohr for the maximum and $2\cdot10^{-3}$ bohr for the RMS displacement (`step_max` and `step_rms`). The energy change is not tested, because it is approximately the product of the gradient and the step and is therefore already negligible when both are converged. These defaults match the normal convergence criteria of common quantum chemistry programs, and tighter values are advisable before a vibrational frequency analysis. The first geometry has no previous step, so it can only converge through the exception that the optimization also stops when both gradient limits are met with the maximum gradient a hundred times below its limit, which ends the optimization at once for a single atom or an already optimized geometry.

---

## III. Model Hessian and Internal Coordinates

### 7. Redundant Internal Coordinates

Cartesian coordinates mix stiff and soft motions, because moving a single atom stretches bonds, bends angles, and twists torsions at the same time. The Hessian is then strongly coupled and its eigenvalues span several orders of magnitude, from about $0.5$ Hartree/bohr² for a bond stretch to below $0.01$ Hartree/bohr² for a hydrogen bond or a torsion, and BFGS needs many iterations to learn the soft directions. Internal coordinates follow the chemical structure, so the Hessian in them is nearly diagonal and a diagonal model of it is already a good guess. With the `coordinates` option set to `internal`, which is the default, the optimization is carried out in a redundant set of primitive internal coordinates $\mathbf{q}$ built from the starting geometry and rebuilt during the optimization as described in Section 8. Two atoms are bonded when their distance is below $1.3$ times the sum of their Bragg–Slater radii. If the bonds split the molecule into several fragments, the closest pair of atoms in different fragments is bonded, and this is repeated until the molecule is connected, which turns the strongest contact between fragments, such as a hydrogen bond, into a coordinate. Every pair of bonds sharing an atom defines a bond angle, and every chain of three bonds $a$–$b$–$c$–$d$ defines a dihedral angle. When the bond angle at $b$ or $c$ is linear, the dihedral about $b$–$c$ is undefined, so the axis is extended across all consecutive linear angles to the atoms $B$ and $C$ that end the linear chain, and the dihedrals $a$–$B$–$C$–$d$ are taken with the neighbors $a$ of $B$ and $d$ of $C$ outside the chain. This keeps the torsion about linear units such as alkynes or nearly linear hydrogen bonds, which would otherwise be missing from the coordinate set. An atom $b$ with exactly three bonded neighbors $a$, $c$, and $d$ also gets the improper torsion $a$–$b$–$c$–$d$, evaluated with the dihedral formula, because its out-of-plane motion is only of second order in the bond angles near a planar arrangement and would otherwise make the coordinate set nearly singular. A bond angle above $175^\circ$ is replaced by two linear bends, because the angle itself has a singular derivative at $180^\circ$. For a linear triple $a$–$b$–$c$ with unit vectors $\mathbf{u}=(\mathbf{r}_a-\mathbf{r}_b)/|\mathbf{r}_a-\mathbf{r}_b|$ and $\mathbf{v}=(\mathbf{r}_c-\mathbf{r}_b)/|\mathbf{r}_c-\mathbf{r}_b|$, the two linear bends are

$$
q_n=\mathbf{w}_n^{\text{T}}(\mathbf{u}+\mathbf{v})
$$

where $\mathbf{w}_1$ and $\mathbf{w}_2$ are two fixed unit vectors orthogonal to each other and to the starting axis $\mathbf{r}_c-\mathbf{r}_a$, so that $q_n$ vanishes for the linear arrangement and measures the bend in two perpendicular planes.

The derivatives of the primitives with respect to the Cartesian coordinates form the Wilson matrix $B_{ij}=\partial q_i/\partial x_j$. The derivative of a bond length is the unit vector along the bond, the derivative of the angle $\theta$ between $\mathbf{u}$ and $\mathbf{v}$ is $(\mathbf{u}\cos\theta-\mathbf{v})/(|\mathbf{r}_a-\mathbf{r}_b|\sin\theta)$ for the atom $a$, the analogous expression for the atom $c$, and minus their sum for the central atom, and the dihedral derivatives follow Blondel and Karplus. The derivatives of the linear bends follow from $\partial(\mathbf{w}^{\text{T}}\mathbf{u})/\partial\mathbf{r}_a=(\mathbf{w}-(\mathbf{w}^{\text{T}}\mathbf{u})\mathbf{u})/|\mathbf{r}_a-\mathbf{r}_b|$. The fixed vectors $\mathbf{w}_n$ make the linear bends change under a rigid rotation of a molecule that is not exactly linear, so the infinitesimal rigid translations and rotations about the centroid are orthonormalized and projected out of every row of $\mathbf{B}$. All primitives are then invariant to rigid motion, and no step can translate or rotate the molecule. Because the set is redundant, the matrix $\mathbf{G}=\mathbf{B}\mathbf{B}^{\text{T}}$ is singular and is inverted as the pseudoinverse $\mathbf{G}^-$ from its eigendecomposition, discarding eigenvalues below $10^{-8}$. The coordinate set is complete when the rank of $\mathbf{G}$ equals the number of internal degrees of freedom, which is $3N-6$ for a nonlinear molecule, $3N-5$ for a linear molecule, and zero for a single atom. If the rank is lower, the optimization falls back to Cartesian coordinates.

The internal gradient and the Hessian of the RFO step are

$$
\mathbf{g}_q=\mathbf{G}^-\mathbf{B}\mathbf{g}_x,\qquad\tilde{\mathbf{H}}=\mathbf{P}\mathbf{H}\mathbf{P}+1000(\mathbf{I}-\mathbf{P})
$$

where $\mathbf{P}=\mathbf{G}\mathbf{G}^-$ is the projector onto the space of internal displacements that a Cartesian displacement can actually produce. The large curvature assigned to the redundant combinations $\mathbf{I}-\mathbf{P}$ keeps the RFO step of Section II out of them, and the step is projected once more as $\Delta\mathbf{q}=\mathbf{P}\mathbf{p}$ before it is fitted into the Cartesian trust radius. The BFGS update of Section II is applied unchanged to the internal vectors $\mathbf{s}_k=\mathbf{q}_{k+1}-\mathbf{q}_k$ and $\mathbf{y}_k=\mathbf{g}_{q,k+1}-\mathbf{g}_{q,k}$, where differences of dihedral angles are wrapped into the interval $(-\pi,\pi]$.

### 8. Back-Transformation to Cartesian Coordinates

The internal coordinates are curvilinear functions of the Cartesian coordinates, so the Cartesian geometry that realizes the step $\Delta\mathbf{q}$ is found iteratively. Starting from $\mathbf{x}^{(0)}=\mathbf{x}_k$ with the matrices $\mathbf{B}$ and $\mathbf{G}^-$ of the current geometry, the geometry is updated as

$$
\mathbf{x}^{(n+1)}=\mathbf{x}^{(n)}+\mathbf{B}^{\text{T}}\mathbf{G}^-\left(\mathbf{q}_k+\Delta\mathbf{q}-\mathbf{q}(\mathbf{x}^{(n)})\right)
$$

until the root-mean-square Cartesian change falls below $10^{-7}$ bohr. The first iteration is the linear step, and if the Cartesian change grows between two iterations or is still above the threshold after $50$ iterations, which happens for large steps through strongly curved coordinates, the linear step is used instead.

The primitives are rebuilt from the current geometry at the start of the next step when a bond angle has opened beyond $175^\circ$, where its derivative becomes singular, or when the back-transformation fell back to the linear step, which signals that the coordinates are too strongly curved for the step. The rebuilt set replaces such an angle by two linear bends, extends the dihedrals through it to the ends of the linear chain, and takes the bonds from the current geometry. The learned curvature is carried into the new coordinates through the Cartesian Hessian $\mathbf{H}_x=\mathbf{B}^{\text{T}}\mathbf{H}\mathbf{B}$ of the old set, which is transformed back as $\mathbf{H}'=\mathbf{G}'^-\mathbf{B}'\mathbf{H}_x\mathbf{B}'^{\text{T}}\mathbf{G}'^-$ with the matrices of the new set, neglecting the gradient terms of the curvilinear transformations in both directions. The last curvature pair refers to the old coordinates, so the BFGS update of this step is skipped. If the rebuilt primitives are the same as the old ones, nothing is reset, and if the new set is incomplete, the optimization continues in Cartesian coordinates.

### 9. Lindh Model Hessian

The Lindh model Hessian assigns every primitive a force constant that decays with the distances of the atoms involved. For atoms $i$ and $j$ at the distance $r_{ij}$ it uses the factor

$$
\rho_{ij}=\exp\left(\alpha_{ij}\left(r_{\text{ref},ij}^2-r_{ij}^2\right)\right)
$$

where $\alpha_{ij}$ and $r_{\text{ref},ij}$ depend only on the periodic table rows of the two atoms. The exponent is $\alpha=1.0$ bohr⁻² for two first-row atoms, $0.3949$ bohr⁻² for a first-row atom with a heavier one, and $0.28$ bohr⁻² otherwise, and the reference distance is $r_{\text{ref}}=1.35$, $2.10$, $2.53$, $2.87$, and $3.40$ bohr for the row pairs (1,1), (1,2), (1,3), (2,2), and (2,3) or (3,3), with rows beyond the third treated as the third. The force constants are $k=k_r\rho_{ab}$ for a bond, $k=k_\varphi\rho_{ab}\rho_{bc}$ for an angle or a linear bend, $k=k_\tau\rho_{ab}\rho_{bc}\rho_{cd}$ for a dihedral, and $k=k_\tau\rho_{ab}\rho_{bc}\rho_{bd}$ for an improper torsion, with $k_r=0.45$, $k_\varphi=0.15$, and $k_\tau=0.005$ in atomic units. A covalent bond has $\rho\approx1$, while a hydrogen bond at about $3.6$ bohr has $\rho\approx0.03$, so the model correctly predicts that the intermolecular modes are tens of times softer than the intramolecular ones. Every force constant is floored at $10^{-3}$ to keep the softest contacts from producing unbounded steps. In internal coordinates the initial Hessian is the diagonal matrix $\mathbf{K}$ of these force constants, and in Cartesian coordinates it is assembled as $\mathbf{H}_0=\mathbf{B}^{\text{T}}\mathbf{K}\mathbf{B}+10^{-3}\mathbf{I}$ from the same primitives. The shift gives the rigid translations and rotations, along which $\mathbf{B}^{\text{T}}\mathbf{K}\mathbf{B}$ has zero curvature, a small positive curvature, because the RFO step would otherwise turn the numerical noise of the gradient along them into large rotations of the molecule near convergence, where its eigenvalue shift $\lambda$ vanishes.
