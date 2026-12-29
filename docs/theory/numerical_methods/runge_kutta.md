# Runge–Kutta Methods

## Algorithmic Overview

Runge–Kutta methods solve ordinary differential equations $\dot{\mathbf{y}}=\mathbf{f}(\mathbf{y})$ step by step. Zinq uses them for the electronic amplitudes along a trajectory. To advance from $\mathbf{y}_n$ to $\mathbf{y}_{n+1}$ over a step $h$, the right-hand side is evaluated at several intermediate states. Each of them is built from the derivatives computed before it. The new state is a weighted combination of all these derivatives. The coefficients, collected in the Butcher tableau, define the method. Two methods are available, the first-order Euler method and the classical fourth-order Runge–Kutta method.

## Theoretical Derivation

### Notation

$\mathbf{y}\in\mathbb{C}^m$ is the state vector, $\mathbf{f}$ the right-hand side, $h$ the step, and $s$ the number of stages. Within one step, $\mathbf{f}$ has no explicit time dependence: in the electronic equations of motion the Hamiltonian and couplings are held at their values for the current nuclear step.

### Explicit Runge–Kutta Schemes

An explicit $s$-stage Runge–Kutta method computes the stage derivatives

$$
\mathbf{k}_i=\mathbf{f}\left(\mathbf{y}_n+h\sum_{j=1}^{i-1}a_{ij}\mathbf{k}_j\right),\quad i=1,\dots,s
$$

and the update

$$
\mathbf{y}_{n+1}=\mathbf{y}_n+h\sum_{i=1}^sb_i\mathbf{k}_i
$$

The coefficients are collected in the Butcher tableau, with $c_i=\sum_ja_{ij}$ and $\mathbf{A}$ strictly lower triangular for an explicit method,

$$
\begin{array}{c|c}\mathbf{c}&\mathbf{A}\\\hline&\mathbf{b}^T\end{array}
$$

### Order Conditions

Expanding the exact solution $\mathbf{y}(t_n+h)=\mathbf{y}_n+h\mathbf{f}+\frac{h^2}{2}\mathbf{f}'\mathbf{f}+\frac{h^3}{6}(\mathbf{f}''(\mathbf{f},\mathbf{f})+\mathbf{f}'\mathbf{f}'\mathbf{f})+\cdots$ and the numerical update in powers of $h$, and matching the elementary differentials term by term, gives the order conditions. Through order four they are

$$
\sum_ib_i=1,\quad\sum_ib_ic_i=\frac{1}{2},\quad\sum_ib_ic_i^2=\frac{1}{3},\quad\sum_{ij}b_ia_{ij}c_j=\frac{1}{6}
$$

$$
\sum_ib_ic_i^3=\frac{1}{4},\quad\sum_{ij}b_ic_ia_{ij}c_j=\frac{1}{8},\quad\sum_{ij}b_ia_{ij}c_j^2=\frac{1}{12},\quad\sum_{ijk}b_ia_{ij}a_{jk}c_k=\frac{1}{24}
$$

A method satisfying all conditions through order $p$ has local error $\mathcal{O}(h^{p+1})$ and global error $\mathcal{O}(h^p)$.

### Euler Method

The single-stage method with $b_1=1$,

$$
\begin{array}{c|c}0&0\\\hline&1\end{array},\quad\mathbf{y}_{n+1}=\mathbf{y}_n+h\mathbf{f}(\mathbf{y}_n)
$$

satisfies only the first condition and is of order one.

### Classical Fourth-Order Method

The tableau

$$
\begin{array}{c|cccc}0&&&&\\\frac{1}{2}&\frac{1}{2}&&&\\\frac{1}{2}&0&\frac{1}{2}&&\\1&0&0&1&\\\hline&\frac{1}{6}&\frac{1}{3}&\frac{1}{3}&\frac{1}{6}\end{array}
$$

satisfies all eight conditions, as direct substitution shows, for example $\sum_ib_ic_i=\frac{1}{3}\cdot\frac{1}{2}+\frac{1}{3}\cdot\frac{1}{2}+\frac{1}{6}=\frac{1}{2}$, and is of order four with four evaluations of $\mathbf{f}$ per step.

### Linear Stability and Norm Conservation

For the linear test equation $\dot{y}=\lambda y$, an explicit method gives $y_{n+1}=R(h\lambda)y_n$ with the stability polynomial

$$
R(z)=1+z+\frac{z^2}{2}+\dots+\frac{z^p}{p!}
$$

for $s=p\le4$, the Taylor polynomial of $e^z$. The electronic equations of motion have purely imaginary eigenvalues $\lambda=-i\omega$, for which the exact propagator is unitary. For the Euler method $|R(-i\omega h)|^2=1+\omega^2h^2>1$, so the norm grows at every step. For the fourth-order method

$$
|R(iy)|^2=1-\frac{y^6}{72}+\frac{y^8}{576},\quad y=\omega h
$$

which is below one for $0<|y|<2\sqrt{2}$, so the norm decays by $\mathcal{O}((\omega h)^6)$ per step and the method is stable on the imaginary axis up to $|\omega h|=2\sqrt{2}$.

Neither method conserves the norm exactly, so the deviation of $\|\mathbf{y}\|^2$ from one measures the integration error. The propagation stops with an error once the deviation exceeds the `norm_tolerance` of the dynamics (0.05 by default). Dividing the nuclear step into more electronic substeps reduces $\omega h$ and with it the error.
