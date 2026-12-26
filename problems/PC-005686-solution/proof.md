# Exact friction and a plateau criterion for the conditional Franz–Parisi projection

## Which distribution is projected?

Work first in a periodic box with a smooth pair potential and a finite list of independent real moments. Write $`X`$ for the moving configuration, $`Y`$ for the initial one and $`\pi`$ for the equilibrium density of either. With the initial measure held fixed, the exact conditional density satisfies

```math
\partial_t\rho=L\rho,\quad
Lr=D_0\sum_i\nabla_i\cdot[\pi(X)\nabla_i(r/\pi(X))],\qquad
\rho(X,0|Y)=\delta_Y(X).
```

Take $`n_k(X)=\sum_i e^{-ik\cdot X_i}`$. Collect the real components of $`n_k(X)n_{-k}(Y)/N`$ and, where needed, one-body modes into a column $`A(X,Y)`$, dropping constants and dependencies. Define

```math
{\cal A}r=\int dY\,\pi(Y)\int dX\, A(X,Y)r(X|Y),\qquad a={\cal A}\rho .
```

Thus $`a`$ contains the required $`F`$. Shell averages or individual real modes can be used, with conjugate modes counted only once. Translation and inversion symmetry set the nonzero one-body averages and the imaginary overlap to zero in the homogeneous problem. In particular, for translation-invariant overlaps and an equilibrium template, the one-body fields may be taken constant by joint translation symmetry. Alternatively keep the constraints throughout, set their velocities to zero in the final equation and take its overlap rows. Fixing the marginal density does **not** fix the conditional one.

Write the quasi-equilibrium family in exponential coordinates,

```math
p_a(X|Y)=\pi(X)\exp[\lambda^T A(X,Y)]/Z_Y(\lambda),\quad
\psi(\lambda)=\int\pi(Y)\log Z_Y\,dY,\quad
a=\nabla\psi .
```

The field conjugate to an observable is minus $`\beta`$ times its external energy coefficient in these conventions. For example the energy multiplying $`n_k(X)n_{-k}(Y)`$ carries the extra $`1/N`$ with the above observable. Template normalization precedes averaging. The dimensionless constrained free-energy cost (up to an additive constant) and susceptibility are

```math
\Phi=\lambda^T a-\psi,\qquad \nabla_a\Phi=\lambda,\qquad
C=\nabla_\lambda^2\psi=E_Y\,{\rm Cov}_{p_a(\cdot|Y)}(A,A),\qquad H=\nabla_a^2\Phi=C^{-1}.
```

Indeed this cost is the minimum template-averaged relative entropy to $`\pi`$, by subtracting the relative entropy to $`p_a`$. These are the derivatives of the **same** conditional functional used for the local dynamics. Take an interior chart with $`C`$ invertible for $`t_0\le t\le t_1`$, $`t_0>0`$. Use $`p_t=p_{a(t)}`$. In a finite box with positive heat kernel the moments at positive times are interior for a minimal family. Strict positivity rules out saturation of any nontrivial support plane, and minimization of $`\psi(\lambda)-\lambda^Ta`$ realizes the interior point by convexity and coercivity. For the latter, the recession slope in a unit direction is the template average of the conditional maximum minus the prescribed directional mean, strictly positive and uniformly so by compactness and boundedness of $`A`$.

## Two different vertices

The tangent columns and the Kawasaki–Gunton projector on densities are

```math
T_t=p_t(A-E_{p_t}[A|Y])^T C_t^{-1},\qquad
P_t r=p_t m r+T_t{\cal A}(r-p_t m r),\qquad m r(Y)=\int r(X|Y)dX.
```

We have $`{\cal A}T_t=I`$, $`mT_t=0`$, $`P_t\rho=p_t`$ and $`P_t^2=P_t`$. In particular $`\dot p_t=T_t{\cal A}\dot\rho=P_t\dot\rho`$ so $`\dot P_t\rho=0`$. On perturbations of zero conditional mass, put $`Q_t=I-T_t{\cal A}`$. Its range $`{\cal K}=\ker{\cal A}\cap\ker m`$ is fixed.

The second vertex and the instantaneous mobility are

```math
B_t=-D_0\sum_i\nabla_i\cdot(p_t\nabla_i A^T),\qquad
M_t={\cal A}B_t=D_0 E_{\pi(Y)p_t}\sum_i\nabla_i A\,(\nabla_i A)^T,
\qquad Lp_t=-B_t\lambda_t .
\tag{1}
```

The spatial indices are contracted. The identities follow by integration by parts and differentiating $`p_t/\pi`$. The Dirichlet form is positive definite since a vanishing combination of gradients would be a conditional constant and violate minimality. The local term is thus $`-M_t\nabla\Phi`$, equivalent to the external-force balance of [Szamel](https://arxiv.org/pdf/2203.09543). In complex notation before taking real combinations, an overlap gradient is $`-ik e^{-ikX_i} n_{-k}(Y)/N`$ and the bilinear matrix entry for two overlaps is

```math
-\frac{D_0\,k\cdot l}{N^2}
 E_{\pi(Y)p_t}[n_{k+l}(X)n_{-k}(Y)n_{-l}(Y)] .
```

For a sesquilinear entry reverse the second wavevector. This displays the required time-dependent three-mode averages even for uniform marginal density.

## Exact memory, in force and friction form

Let $`q=\rho-p_t\in{\cal K}`$. Subtraction gives

```math
\dot a=-M_t\lambda_t+{\cal A}Lq,\qquad
\dot q=Q_t Lq-Q_t B_t\lambda_t .
```

For $`J=Q`$ or $`R`$ below, write $`U_J(t,s)`$ for the time-ordered evolution on $`{\cal K}`$ with generator $`J_t L`$ and identity at $`s`$. This is the ordinary forward order for a density. For smooth bounded charts on compact time intervals the extra term over $`L`$ is a bounded finite-rank perturbation, since $`{\cal A}L`$ moves the derivatives onto $`A`$. Equivalently the propagators can be constructed by iteration of the integral equation with the heat semigroup. The direct answer is

```math
\dot a_t=-M_t\lambda_t
-\int_{t_0}^t {\cal A}L U_Q(t,s) Q_s B_s\lambda_s\,ds
+{\cal A}L U_Q(t,t_0)q_0,\qquad q_0=\rho(t_0)-p_{t_0}.
\tag{2}
```

Here and below coefficients at both ends and *inside* the propagator follow the moment history. The slip matters because the delta initial condition can lie on a singular boundary of the chart. The prescription $`\rho(t_0)=e^{Lt_0}\delta_Y`$ fixes it. A limit from positive time can be taken for the combined expression. One cannot simply start with zero slip at an arbitrary matching time.

For arrest the useful equivalent equation follows without iterated convolutions. Define

```math
W_t=B_t M_t^{-1},\qquad R_t=I-W_t{\cal A},\qquad V_t=W_t-T_t.
```

On zero-mass perturbations $`R_t`$ is another projector onto $`{\cal K}`$ and $`V_t`$ takes values there. Substitute $`-B_t\lambda_t=W_t(\dot a-{\cal A}Lq)`$ in $`\dot q=Lq-B_t\lambda_t-T_t\dot a`$. This gives $`\dot q=R_t Lq+V_t\dot a`$. Therefore

```math
\begin{split}
 M_t^{-1}\dot a_t+\int_{t_0}^t\Gamma(t,s)\dot a_s\,ds
 &=-\nabla\Phi(a_t)+b_t,\\
 \Gamma(t,s)&=-M_t^{-1}{\cal A}L U_R(t,s)V_s,\qquad
 b_t=M_t^{-1}{\cal A}L U_R(t,t_0)q_0 .
\end{split}\tag{3}
```

The memory is generated by the mismatch of a dissipative lift with the thermodynamic tangent. If they coincide along the path, the friction history vanishes. A kernel obtained by substituting a static equilibrium force autocorrelation throughout the nonlinear equation would generally miss this mismatch and the two-time evolution. Equations (1)–(3) are exact, but the unresolved propagation may be as expensive as the original problem. Infinite mode sets and singular interactions require a limiting prescription.

## A sign and decay test

Linearize at independent equilibrium, $`p=\pi`$, $`q=0`$. Coefficients in the history can be frozen there to first order. On conditional-zero-mass densities use inner product $`\int\pi(Y)r u/\pi(X)\,dX\,dY`$, and write adjoints as $`\dagger`$. Then $`D=-L`$ is positive self-adjoint, $`{\cal A}^\dagger=\pi(X)(A-E_\pi[A|Y])^T`$, $`B=D{\cal A}^\dagger`$, $`T={\cal A}^\dagger C^{-1}`$, and

```math
 S=RD=D-D{\cal A}^\dagger M^{-1}{\cal A}D,\qquad
 \Gamma(\tau)=V^\dagger e^{-S\tau}V .
\tag{4}
```

Indeed on $`{\cal K}`$ one has $`M^{-1}{\cal A}D=W^\dagger=V^\dagger`$. The form of $`S`$ at $`u\in{\cal K}`$ is the minimum of $`\langle u-{\cal A}^\dagger y,D(u-{\cal A}^\dagger y)\rangle`$ over $`y`$. If $`D`$ has gap $`d>0`$, this minimum is at least $`d\|u\|^2`$ by orthogonality. Thus the equilibrium history is positive in quadratic forms, completely monotone and exponentially bounded in the regular finite box. The same gap also drives the exact finite-size density to independent equilibrium. Moreover the exact finite-size $`\Phi`$ is strictly convex on regular charts. A second ideal arrested minimum already requires an approximation, branch restriction or singular limit.

## What changes near arrest?

1. **Stationary condition in a nonlinear theory.** Suppose $`a_t\to a_*`$, $`\dot a\in L^1`$, $`M_t^{-1}\dot a_t\to0`$, the force is continuous at the limit, $`b_t\to0`$, and the kernel is bounded with $`\Gamma(t,s)\to0`$ for every fixed $`s`$. Then dominated convergence in (3) gives $`\nabla\Phi(a_*)=0`$ in the free directions. Absolute integrability of the lag kernel is unnecessary. The statement also holds with a path-dependent dominating bound integrable against $`|\dot a_s|ds`$. This proves a necessary stationarity condition. Which minimum attracts a specified history is a separate question.

2. **Threshold and timescale on a stationary branch.** Suppose the linearized long-time dynamics has fading stationary friction, with no surviving transient, and a Hessian $`H`$ in the free coordinates. In particular this holds in (4). For a prepared perturbation without slip the Laplace transform has inverse response $`H+zG(z)`$ where $`G=M^{-1}+\widetilde\Gamma(z)`$ and the right hand side is $`G(z)x(0)`$. If $`G(0)`$ is finite and positive and the memory has the positive spectral structure (4), the first loss of linear stability as a positive Hessian softens is at zero Hessian eigenvalue. In fact for $`{\rm Re}\,z\ge0`$ the real part of $`z/(z+r)`$ is nonnegative for every rate $`r>0`$. A positive Hessian hence rules out growing and neutral poles. A negative direction gives a positive-real root by continuity and large-$`z`$ dominance of $`zM^{-1}`$. At a zero eigenvalue a constant perturbation in its nullspace solves the equation. These sufficient conditions identify a static **local** transition, not an equal-free-energy crossing or basin-selection rule.

   For one decoupled soft mode of curvature $`h>0`$ the normalized relaxation transform is $`G(z)/(h+zG(z))`$. Its integral is $`G(0)/h`$ for regular decaying response. A finite, nonsingular effective friction changes the prefactor, and a growing integral of memory can itself change the critical scaling. For example a positive tail $`\Gamma(t)\sim c t^{-\alpha}`$, $`0<\alpha<1`$, gives $`G(z)\sim c\,\Gamma_{\rm Euler}(1-\alpha)z^{\alpha-1}`$ by rescaling the Laplace integral. It moves the low-frequency crossover time to order $`h^{-1/\alpha}`$ if the tail persists on that scale. The integrated time is infinite even for $`h>0`$, yet $`zG(z)\to0`$ and no nonzero plateau follows.

3. **When a plateau can move.** Under the convergence hypotheses of part 1 but with limits $`\Gamma(t,s)\to J(s)`$, $`b_t\to b_\infty`$, the plateau must instead obey
```math
 \nabla\Phi(a_*)=b_\infty-\int_{t_0}^\infty J(s)\dot a_s\,ds .
```
For stationary positive spectral memory, the persistent part is exactly its matrix spectral weight at rate zero, by dominated convergence for finite total weight. In the scalar case with constant kernel $`g>0`$, zero slip and harmonic curvature $`h>0`$, (3) reduces to $`M^{-1}\dot x+(h+g)x=g x(0)`$. It leaves a fraction $`g/(h+g)`$ of the initial displacement despite positive curvature. This is a counterexample to deducing static coincidence from the *form* of the equation. It is not a claim that a particular pair potential produces that kernel. Vanishing mobility, nonfading slip or other singularities likewise require separate analysis. The question supplies neither a bulk spectral measure nor a closure fixing it.

## Independent check

[check.py](check.py) uses two interacting walkers on five sites, equilibrium templates and two density overlaps. It constructs conditional heat kernels by matrix exponential, then independently integrates the two projected unresolved equations and the homogeneous slip equation. For reversible edge conductance $`c_{ij}`$ and $`u=p/\pi`$ the discrete analogue of (1) weights the gradient by $`c_{ij}(u_i-u_j)/(\log u_i-\log u_j)`$ with its continuous extension. This makes the chain rule exact. At time 0.55 the second drift is about $`-0.573`$, with local value $`-0.679`$, slip $`0.084`$ and friction-history contribution $`0.022`$ in drift units. The code checks the full unresolved states as well as these summed contributions and the positive zero-lag spectrum.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
