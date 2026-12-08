# Dual Numbers and Automatic Differentiation

## Algorithmic Overview

Every input of a computation that depends on a parameter $x$ is replaced by a dual number that pairs its value with its derivative with respect to $x$. Arithmetic on dual numbers propagates both components by the rules of differentiation, so evaluating the unchanged algorithm in dual arithmetic yields the result and its exact first derivative in a single pass. For vectors, matrices, and tensors, the value and derivative parts are stored as two arrays of the same shape, and linear algebra operations act on them by the product rule. The output is $f(x)$ together with $df/dx$, accurate to floating-point roundoff, without finite-difference truncation error.

## Theoretical Derivation

### Notation

Real numbers are $a,b,c$, dual numbers are $u=a+b\varepsilon$ and $v=c+d\varepsilon$, and $[u]_0=a$ and $[u]_\varepsilon=b$ denote the value and derivative parts. Matrices of dual numbers are written $\tilde{\mathbf{A}}=\mathbf{A}+\varepsilon\mathbf{A}'$.

### Algebra of Dual Numbers

The dual numbers $\mathbb{D}=\mathbb{R}[\varepsilon]/(\varepsilon^2)$ are the real polynomials in a nilpotent unit, $\varepsilon\neq0$ with $\varepsilon^2=0$. Addition and multiplication follow from the distributive law and $\varepsilon^2=0$,

$$
u\pm v=(a\pm c)+(b\pm d)\varepsilon,\quad uv=ac+(ad+bc)\varepsilon
$$

and the derivative part of the product is the product rule. A dual number is invertible if and only if its value part is nonzero, and multiplying numerator and denominator by $c-d\varepsilon$ gives

$$
\frac{u}{v}=\frac{a}{c}+\frac{bc-ad}{c^2}\varepsilon
$$

which is the quotient rule. $\mathbb{D}$ is a commutative ring but not a field, because the elements $b\varepsilon$ have no inverse.

### Extension of Analytic Functions

For a function $f$ analytic at $a$, the Taylor series in the nilpotent increment terminates after the linear term,

$$
f(a+b\varepsilon)=\sum_{n=0}^\infty\frac{f^{(n)}(a)}{n!}(b\varepsilon)^n=f(a)+f'(a)b\varepsilon
$$

which defines every elementary function on $\mathbb{D}$, for example $e^u=e^a+e^ab\varepsilon$ and $\sqrt{u}=\sqrt{a}+\frac{b}{2\sqrt{a}}\varepsilon$. For functions that are not differentiable at isolated points, such as $|u|$, the derivative part is taken from a one-sided derivative, $|u|=|a|+sb\varepsilon$ with $s=1$ for $a\ge0$ and $s=-1$ otherwise.

### Forward-Mode Differentiation

The map $u\mapsto[u]_0$ is a ring homomorphism, and by the extension rule every composition of operations satisfies $f(g(a+\varepsilon))=f(g(a))+f'(g(a))g'(a)\varepsilon$, which is the chain rule. Seeding the independent variable as $x+1\cdot\varepsilon$ and every constant with zero derivative part therefore gives

$$
f(x+\varepsilon)=f(x)+f'(x)\varepsilon,\quad\frac{df}{dx}=\left[f(x+\varepsilon)\right]_\varepsilon
$$

exactly, for every function composed of the extended operations. For $f:\mathbb{R}^n\to\mathbb{R}$, seeding $\mathbf{x}+\varepsilon\mathbf{e}_k$ gives the partial derivative $\partial f/\partial x_k$. More generally, seeding $\mathbf{x}+\varepsilon\mathbf{v}$ gives the directional derivative $\nabla f\cdot\mathbf{v}$, so the full gradient requires $n$ passes, one per direction. This is the natural choice for nuclear gradients, where each pass corresponds to one Cartesian coordinate and every input already carries its known derivative with respect to it.

### Dual Linear Algebra

A matrix of dual numbers is equivalently a pair of real matrices, $\tilde{\mathbf{A}}=\mathbf{A}+\varepsilon\mathbf{A}'$. Matrix products follow the product rule,

$$
\tilde{\mathbf{A}}\tilde{\mathbf{B}}=\mathbf{A}\mathbf{B}+\varepsilon\left(\mathbf{A}'\mathbf{B}+\mathbf{A}\mathbf{B}'\right)
$$

which costs three real products, and tensor contractions extend in the same way. Transformations of integrals such as $\tilde{\mathbf{C}}^T\tilde{\mathbf{h}}\tilde{\mathbf{C}}$ therefore yield the transformed integrals and their total derivatives, including the contribution of the orbital derivative $\mathbf{C}'$, in one dual evaluation.

### Accuracy

The derivative part is computed by the same sequence of floating-point operations as an analytic derivative and carries only roundoff error. A central finite difference with step $h$ has truncation error $\mathcal{O}(h^2)$ and roundoff error $\mathcal{O}(\epsilon_{\text{mach}}|f|/h)$, so its best accuracy is of order $\epsilon_{\text{mach}}^{2/3}$. Dual arithmetic avoids both limitations at a cost of a small constant factor over the value computation.
