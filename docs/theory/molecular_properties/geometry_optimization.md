# Geometry Optimization

## Algorithmic Overview

Geometry optimization searches for a stationary geometry $\mathbf{x}^*$, where the gradient vanishes, $\mathbf{g}(\mathbf{x}^*)=\mathbf{0}$. It starts from Cartesian coordinates, which can be converted to redundant internal coordinates, and from an approximate Hessian. In every iteration, the electronic structure method gives the energy and the gradient. The step is then obtained from a rational function model of the energy, and its length is limited by a trust radius. Internal steps are transformed back to Cartesian coordinates iteratively. The BFGS formula updates the Hessian from the observed change of the gradient. The cycle stops when the gradient and the displacement satisfy the convergence criteria. The result is normally a local minimum of the potential energy surface.

## Theoretical Derivation

### Notation

$\mathbf{x}\in\mathbb{R}^{3N}$ collects the Cartesian coordinates of $N$ atoms, $E(\mathbf{x})$ is the Born–Oppenheimer energy, $\mathbf{g}=\nabla_\mathbf{x}E$ is its gradient, and $\mathbf{H}_k$ is the approximate Hessian at iteration $k$. Internal coordinates are $\mathbf{q}$, and the subscripts $x$ and $q$ distinguish quantities in the two coordinate systems. The step is $\mathbf{s}_k=\mathbf{x}_{k+1}-\mathbf{x}_k$ and the gradient change is $\mathbf{y}_k=\mathbf{g}_{k+1}-\mathbf{g}_k$.

### Steepest Descent

The first-order model $E(\mathbf{x}_k+\mathbf{p})\approx E_k+\mathbf{g}_k^T\mathbf{p}$ decreases fastest along $-\mathbf{g}_k$, which gives

$$
\mathbf{x}_{k+1}=\mathbf{x}_k-\alpha\mathbf{g}_k
$$

with a step length $\alpha>0$. The method decreases the energy for small enough $\alpha$ but converges only linearly, with a rate governed by the condition number of the Hessian.

### Quadratic Model and Newton Step

The second-order model

$$
m_k(\mathbf{p})=E_k+\mathbf{g}_k^T\mathbf{p}+\frac{1}{2}\mathbf{p}^T\mathbf{H}_k\mathbf{p}
$$

is stationary at the Newton step $\mathbf{p}=-\mathbf{H}_k^{-1}\mathbf{g}_k$, which converges quadratically near a minimum when $\mathbf{H}_k$ is the exact Hessian. The Newton step has two problems. If $\mathbf{H}_k$ has a negative eigenvalue, the step moves uphill along the corresponding direction. If an eigenvalue is close to zero, the step becomes arbitrarily long.

### BFGS Update

Quasi-Newton methods replace the exact Hessian by an approximation that is corrected after every step. Requiring that the new model reproduces the observed gradient change gives the secant condition

$$
\mathbf{H}_{k+1}\mathbf{s}_k=\mathbf{y}_k
$$

Among all symmetric rank-two corrections satisfying it, the Broyden–Fletcher–Goldfarb–Shanno (BFGS) update is the one whose inverse is closest to $\mathbf{H}_k^{-1}$ in a weighted Frobenius norm,

$$
\mathbf{H}_{k+1}=\mathbf{H}_k+\frac{\mathbf{y}_k\mathbf{y}_k^T}{\mathbf{y}_k^T\mathbf{s}_k}-\frac{\mathbf{H}_k\mathbf{s}_k\mathbf{s}_k^T\mathbf{H}_k}{\mathbf{s}_k^T\mathbf{H}_k\mathbf{s}_k}
$$

Multiplying by $\mathbf{s}_k$ confirms the secant condition, because the last term returns $-\mathbf{H}_k\mathbf{s}_k$ and cancels the first. If $\mathbf{H}_k$ is positive definite and the curvature condition $\mathbf{y}_k^T\mathbf{s}_k>0$ holds, $\mathbf{H}_{k+1}$ is positive definite as well. Updates are therefore skipped when $\mathbf{y}_k^T\mathbf{s}_k$ is not safely positive or when $\mathbf{y}_k$ is nearly orthogonal to $\mathbf{s}_k$.

The identity as the initial Hessian does not have the magnitude of molecular force constants. It is therefore replaced before the first update by the curvature estimate of the first step,

$$
\mathbf{H}_0=\frac{\mathbf{y}_0^T\mathbf{y}_0}{\mathbf{y}_0^T\mathbf{s}_0}\mathbf{I}
$$

### Rational Function Optimization

Rational function optimization (RFO) replaces the quadratic model of the energy change by the rational function

$$
r_k(\mathbf{p})=\frac{\mathbf{g}_k^T\mathbf{p}+\frac{1}{2}\mathbf{p}^T\mathbf{H}_k\mathbf{p}}{1+\mathbf{p}^T\mathbf{p}}
$$

whose stationarity condition is the eigenvalue problem of the augmented Hessian with the eigenvalue $\lambda=2r_k(\mathbf{p})$,

$$
\begin{pmatrix}\mathbf{H}_k&\mathbf{g}_k\\\mathbf{g}_k^T&0\end{pmatrix}\begin{pmatrix}\mathbf{v}\\v_0\end{pmatrix}=\lambda\begin{pmatrix}\mathbf{v}\\v_0\end{pmatrix},\quad\mathbf{p}=\frac{\mathbf{v}}{v_0}
$$

The upper block gives $(\mathbf{H}_k-\lambda\mathbf{I})\mathbf{p}=-\mathbf{g}_k$. By the interlacing theorem the lowest eigenvalue satisfies $\lambda\le\min(0,h_{\min})$, where $h_{\min}$ is the lowest eigenvalue of $\mathbf{H}_k$, so $\mathbf{H}_k-\lambda\mathbf{I}$ is positive semidefinite. The RFO step is a level-shifted Newton step that always points downhill and that becomes the Newton step as $\mathbf{g}_k\to\mathbf{0}$ and $\lambda\to0$.

### Trust Region

The model is accurate only near $\mathbf{x}_k$, so the step is restricted to $\|\mathbf{p}\|\le\Delta$. The quality of the model is measured by the ratio of the actual to the predicted energy change,

$$
\rho_k=\frac{E(\mathbf{x}_k+\mathbf{p})-E_k}{\mathbf{g}_k^T\mathbf{p}+\frac{1}{2}\mathbf{p}^T\mathbf{H}_k\mathbf{p}}
$$

When $\rho_k$ is close to one and the step was limited by the radius, the radius $\Delta$ is enlarged. When $\rho_k$ is small, it is reduced. A step that raises the energy is rejected and retried with a shorter displacement.

### Rigid-Body Invariance

$E$ is invariant under rigid translations and rotations, so the exact gradient is orthogonal to the six (five for a linear molecule) infinitesimal rigid displacements. For atom $A$ at $\mathbf{r}_A$ relative to the centroid, these displacements are $\mathbf{t}_\alpha=(\mathbf{e}_\alpha,\dots,\mathbf{e}_\alpha)$ and $\mathbf{r}_\alpha=(\mathbf{e}_\alpha\times\mathbf{r}_1,\dots,\mathbf{e}_\alpha\times\mathbf{r}_N)$. After orthonormalization they span the rigid subspace with projector $\mathbf{T}$, and Cartesian gradients and steps are restricted to the complement $\mathbf{I}-\mathbf{T}$.

### Redundant Internal Coordinates

Primitive internal coordinates are the bond lengths, the bond angles between bonds sharing an atom, the dihedral angles of bonded chains $a$–$b$–$c$–$d$, and the improper torsions of atoms with three neighbors. Atoms are bonded when their distance is below $1.3$ times the sum of their Bragg–Slater radii. Disconnected fragments are joined through their closest atom pairs.

An angle close to 180° is not a good coordinate. When the angle of the triple $a$–$b$–$c$ exceeds 175°, it is therefore replaced by two linear bends. With the unit vectors $\mathbf{u}$ and $\mathbf{v}$ from $b$ to $a$ and $c$, they are

$$
q_n=\mathbf{w}_n^T(\mathbf{u}+\mathbf{v}),\quad n=1,2
$$

where $\mathbf{w}_1$ and $\mathbf{w}_2$ are fixed unit vectors orthogonal to each other and to the axis. Dihedrals about a linear chain are taken between the atoms at its ends. The Wilson matrix

$$
B_{ix}=\frac{\partial q_i}{\partial x}
$$

maps Cartesian to internal displacements, $\delta\mathbf{q}=\mathbf{B}\delta\mathbf{x}$, and its rows are projected onto the complement of the rigid subspace. Because the primitives are redundant, $\mathbf{G}=\mathbf{B}\mathbf{B}^T$ is singular. Its generalized inverse $\mathbf{G}^-$ is taken on the nonzero eigenvalues, and $\mathbf{P}=\mathbf{G}\mathbf{G}^-$ projects onto the internal displacements realizable by Cartesian motion. The coordinate set is complete when $\text{rank}\,\mathbf{G}$ equals the number of internal degrees of freedom, $3N-6$ or $3N-5$.

### Internal Gradient, Hessian, and Step

The chain rule $\mathbf{g}_x=\mathbf{B}^T\mathbf{g}_q$ is solved in the least-squares sense on the realizable subspace,

$$
\mathbf{g}_q=\mathbf{G}^-\mathbf{B}\mathbf{g}_x
$$

To exclude the redundant combinations from the step, the internal Hessian is projected and the complement is given a large curvature $\kappa$,

$$
\tilde{\mathbf{H}}_q=\mathbf{P}\mathbf{H}_q\mathbf{P}+\kappa(\mathbf{I}-\mathbf{P})
$$

so that the RFO step $\mathbf{p}$ obtained with $\tilde{\mathbf{H}}_q$ and projected as $\Delta\mathbf{q}=\mathbf{P}\mathbf{p}$ lies in the realizable subspace. The BFGS update applies to $\mathbf{s}_k=\mathbf{q}_{k+1}-\mathbf{q}_k$ and $\mathbf{y}_k=\mathbf{g}_{q,k+1}-\mathbf{g}_{q,k}$, with dihedral differences wrapped into $(-\pi,\pi]$.

### Back-Transformation

Because $\mathbf{q}(\mathbf{x})$ is curvilinear, the Cartesian geometry realizing $\mathbf{q}_k+\Delta\mathbf{q}$ is found by the Newton-type iteration

$$
\mathbf{x}^{(n+1)}=\mathbf{x}^{(n)}+\mathbf{B}^T\mathbf{G}^-\left(\mathbf{q}_k+\Delta\mathbf{q}-\mathbf{q}(\mathbf{x}^{(n)})\right)
$$

starting from $\mathbf{x}^{(0)}=\mathbf{x}_k$ with $\mathbf{B}$ and $\mathbf{G}^-$ of the current geometry. Its first iteration is the linear step $\delta\mathbf{x}=\mathbf{B}^T\mathbf{G}^-\Delta\mathbf{q}$, the minimum-norm Cartesian displacement with $\mathbf{B}\delta\mathbf{x}=\Delta\mathbf{q}$. When the coordinate set is rebuilt, the Hessian is kept by a detour through Cartesian coordinates. It is first converted to $\mathbf{H}_x=\mathbf{B}^T\mathbf{H}_q\mathbf{B}$ and then to the new internal coordinates as $\mathbf{H}_q'=\mathbf{G}'^-\mathbf{B}'\mathbf{H}_x\mathbf{B}'^T\mathbf{G}'^-$. The gradient terms of the curvilinear transformation are neglected.

### Lindh Model Hessian

The Lindh model assigns every primitive a force constant that decays with the interatomic distances. For atoms $i$ and $j$ at distance $r_{ij}$, the decay factor is

$$
\rho_{ij}=\exp\left(\alpha_{ij}\left(r_{\text{ref},ij}^2-r_{ij}^2\right)\right)
$$

where $\alpha_{ij}$ and $r_{\text{ref},ij}$ depend on the rows of the two atoms in the periodic table. The exponent is $\alpha=1.0$ Bohr⁻² for two first-row atoms, $0.3949$ Bohr⁻² for a first-row atom with a heavier one, and $0.28$ Bohr⁻² otherwise. The reference distance $r_{\text{ref}}$ is $1.35$ Bohr for the row pair (1,1), $2.10$ for (1,2), $2.53$ for (1,3), $2.87$ for (2,2), and $3.40$ for (2,3) and (3,3). The force constants are

$$
k_{ab}=k_r\rho_{ab},\quad k_{abc}=k_\varphi\rho_{ab}\rho_{bc},\quad k_{abcd}=k_\tau\rho_{ab}\rho_{bc}\rho_{cd}
$$

for bonds, angles (and linear bends), and dihedrals, with $k_r=0.45$, $k_\varphi=0.15$, and $k_\tau=0.005$ in atomic units. Improper torsions use $k_\tau\rho_{ab}\rho_{bc}\rho_{bd}$. Every constant is bounded from below by $k_{\min}=10^{-3}$. The model Hessian is the diagonal matrix $\mathbf{K}$ of these constants in internal coordinates and $\mathbf{B}^T\mathbf{K}\mathbf{B}+k_{\min}\mathbf{I}$ in Cartesian coordinates, where the shift gives the rigid motions a small positive curvature.

### Convergence

A stationary point requires $\mathbf{g}=\mathbf{0}$. On flat parts of the surface, however, the gradient can be small far from the stationary point. Convergence therefore requires that both the Cartesian gradient and the last accepted Cartesian displacement are small, in their maximum and in their root-mean-square value. A gradient whose maximum component is a hundred times below its limit is accepted regardless of the displacement.
