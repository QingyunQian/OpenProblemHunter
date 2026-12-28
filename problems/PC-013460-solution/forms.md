# Smooth forms for a measured hypersurface lamination

Let $`X`$ be a compact complex manifold of dimension $`k\ge2`$, with a fixed Hermitian metric $`\omega`$. Let $`L`$ be a compact nonsingular lamination in $`X`$ by disjoint complex hypersurface plaques. In its flow boxes the plaques are graphs $`w=f_a(z)`$ over polydisks in $`\mathbb C^{k-1}`$. Suppose $`T`$ is given in these boxes by integration over the plaques against a finite, holonomy-invariant, atomless transverse measure. Its support may be a proper subset of $`L`$. No transverse modulus of continuity is required beyond the graph and flow-box hypotheses.

**Theorem.** Write $`\ell_t=1+|\log t|`$. There are smooth closed real $`(1,1)`$-forms $`\Theta_t`$ in the Bott–Chern class of $`T`$, for all sufficiently small $`t>0`$, with

```math
\Theta_t\longrightarrow T\ \text{weakly},\qquad
\Theta_t\ge -Ct\omega,\qquad
\sup_{x\in L}\big\|\Theta_t(x)|_{T_xL}\big\|_\omega\le Ct\ell_t^2.
\tag{A}
```

Here $`T_xL`$ denotes the complex tangent space of the plaque through $`x`$. In particular the class is nef. For any closed positive current $`R`$ directed by $`L`$ we have $`[T]\smile[R]=0`$ in de Rham cohomology. This includes $`[T]^2=0`$. For a positive $`dd^c`$-closed directed current of bidimension $`(1,1)`$ the pairing with the Bott–Chern class is zero as well.

This gives a second proof of the surface assertion in [the main argument](proof.md). The distinction from the setting of [Kaufmann, Theorem 1.1](https://arxiv.org/abs/1602.07238) is that the argument here is specific to codimension one and removes the transverse Lipschitz assumption in that case. For the construction one needs a smooth version of the cutoff throughout the ambient box.

## 1. Ambient minimum

Use the potentials $`U_i`$ in (1) of the main proof. Work in finitely many boxes meeting the support, each carrying a positive mass $`m_i`$, together with open sets relatively compact in the complement of the support. On those extra sets put $`U_i=0`$. We reserve room to shrink each set twice and still have a cover. The uniform estimates below apply on compact subboxes or compact parts of overlaps. The identifications in Section 4 of the main proof work in several variables because the graph defining coordinate is still scalar.

In one box, omit $`i`$, set $`g_b=w-f_b(z)`$, and put

```math
V_t(z,w)=\min_{c\in\mathbb R}
\left(\frac12\int \log(|g_b|^2+e^{2c})\,d\mu(b)-tc\right).
```

Take $`0<t<m_i/2`$. Set $`u=e^{2c}`$,

```math
p_b=\frac{u}{|g_b|^2+u},\qquad
r_b=p_b(1-p_b),\qquad R_0=\int r_b\,d\mu(b).
```

There is at most one graph through any point, of measure zero. Thus $`\int p_b\,d\mu`$ increases strictly from zero to $`m_i`$ as $`c`$ goes from $`-\infty`$ to $`+\infty`$. Its derivative is $`2R_0>0`$. The minimizer satisfies $`\int p_b\,d\mu=t`$ and is smooth as a function of the ambient point. For this application of the implicit function theorem, all derivatives on compact sets for bounded $`c`$ are justified by the Cauchy bounds on the graphs and the positive term $`e^{2c}`$ in the denominator. The uniform bound $`|g_b|\le M`$ gives

```math
u\le M^2t/(m_i-t).
\tag{B}
```

For small $`t`$ the minimum is at least $`U`$ because the minimizing $`c`$ is negative. Evaluation at $`c=(\log t)/2`$ gives an upper bound converging to $`U`$ in local $`L^1`$. Indeed the regularized logarithms decrease to the integrable logarithmic potential after integration, and $`t\log t\to0`$. Hence $`V_t\to U`$ in local $`L^1`$.

Restrict to a holomorphic disk in the ambient box and use its real gradient and Laplacian at a point. Write $`l_b=\log |g_b|`$ along that disk, omitting the at most one zero label at the point. Differentiating the minimum as in (5) of the main proof yields

```math
\Delta V_t
=2\int r_b|\nabla l_b|^2\,d\mu
-\frac{2}{R_0}\left|\int r_b\nabla l_b\,d\mu\right|^2
=\frac{1}{R_0}\iint r_b r_d|\nabla l_b-\nabla l_d|^2\,d\mu(b)d\mu(d).
\tag{C}
```

To check the formula pointwise, first differentiate the smooth integrand at fixed $`c`$. For $`g_b\ne0`$ its gradient is $`(1-p_b)\nabla l_b`$, its Laplacian is $`2r_b|\nabla l_b|^2`$, and its mixed derivative with $`c`$ is $`-2r_b\nabla l_b`$. These identities hold almost everywhere in the label at the chosen point. The smooth derivatives already have integrable bounds for fixed $`t`$ locally. The varying minimizer contributes the negative square in (C). This proves plurisubharmonicity on the whole box.

## 2. Tangential estimates

Take a disk on a plaque $`a`$ by restricting its base coordinate to any unit complex direction. At interior points the disk radius can be chosen uniformly. The three-graph estimate (2) of the main proof applies to this disk for almost every pair $`b,d`$. It gives

```math
0\le\Delta V_t\le C\int r_b(1+|l_b-c|^2)\,d\mu(b)\le C't\ell_t^2.
\tag{D}
```

For the first inequality after the sign, insert $`|l_b-l_d|\le |l_b-c|+|l_d-c|`$ and cancel the integral of the other weight against $`R_0`$. For the second use $`2(l_b-c)=\log((1-p_b)/p_b)`$. When $`p_b\ge t`$ the integrand is bounded by $`Cp_b\ell_t^2`$ since $`y|\log y|^2`$ is bounded on $`(0,1]`$. For $`p_b<t`$ it is bounded by $`Ct\ell_t^2`$, using monotonicity of $`p(1+|\log p|^2)`$ at small $`p`$. Integrate both estimates. This works also for $`a`$ outside the support of the measure. Polarization bounds the full restriction of $`dd^cV_t`$ to plaque tangent spaces.

## 3. Uniform error on ambient overlaps

Let $`H_{ij}`$ be the smooth pluriharmonic representative of $`U_i-U_j`$, and choose smooth $`\psi_i`$ with $`\psi_i-\psi_j=H_{ij}`$ by the partition of unity in Section 5 of the main proof. Then $`\Theta=dd^c\psi_i`$ is global. Put $`V_{i,t}=-(t/2)\log t`$ in the extra sets off the support. With $`B_{i,t}=V_{i,t}-\psi_i`$ we claim

```math
|B_{i,t}-B_{j,t}|\le Ct
\tag{E}
```

on compact parts of every overlap, including ambient points off $`L`$.

Near a support point choose a common family of plaques of mass $`m>0`$ as in Section 4 of the main proof. For the family the ratio of defining functions is a holomorphic unit with log modulus $`D_b`$ uniformly bounded on a small ambient neighborhood. Other labels stay a fixed positive distance away in their corresponding defining coordinates. Replacing their terms by the ordinary logarithms before minimizing costs at most $`Ct`$, by evaluating at the minimizer for the common family. Indeed (B) with $`m`$ gives $`u=O(t)`$ and the excess of a far logarithm is $`\tfrac12\log(1+u/|g|^2)`$. Between the two common-family minima interpolate the logarithms of the defining functions in modulus by $`l_{j,b}+sD_b`$, $`0\le s\le1`$. This multiplies the squared distance by $`e^{2sD_b}`$ and works across its zeros. The derivative of the minimum is $`\int(1-p_b)D_b\,d\nu`$ with $`\int p_b\,d\nu=t`$, for the common measure $`\nu`$. Integration costs at most $`t\sup|D_b|`$ beyond the integral of $`D_b`$. Together with the difference of the far potentials that integral represents $`H_{ij}`$, proving (E) there.

Near any point off the support, all distances to the supporting graphs in each active box have a common positive lower bound after shrinking. Then $`u`$ is bounded above and below by positive multiples of $`t`$, directly from the mass equation. It follows that $`V_{i,t}-U_i=-(t/2)\log t+O(t)`$, which explains the extra-set constant. Finite subcovers give (E).

There is also a first derivative estimate **along the plaques** on compact parts of the overlaps in $`L`$,

```math
\big|\nabla_{\rm leaf}(B_{i,t}-B_{j,t})\big|\le Ct\ell_t.
\tag{F}
```

Indeed the restriction of the difference to an interior plaque disk has Laplacian bounded in modulus by $`Ct\ell_t^2`$ by (D) and pluriharmonicity of $`H_{ij}`$. Disk derivatives and metric lengths compare uniformly on the smaller boxes by the graph bounds. Use the interior estimate at the disk center

```math
|\nabla h(0)|\le C\left(\rho^{-1}\sup_{D_\rho}|h|+\rho\sup_{D_\rho}|\Delta h|\right)
```

with $`\rho=c_0/\ell_t`$ and (E) on a slightly larger overlap. The estimate follows from the Poisson formula with the disk Green function, whose gradient at the center has integral in absolute value $`O(\rho)`$ in the other variable. All directions are allowed.

## 4. A global regularized maximum

Use nested sets $`W_i\Subset Y_i\Subset X_i`$ with $`X_i`$ the preceding charts and the $`W_i`$ still covering $`X`$. Choose smooth $`0\le\kappa_i\le1`$ on $`Y_i`$ equal to zero on $`W_i`$ and one near $`\partial Y_i`$. On $`Y_i`$ use the candidate $`F_i=B_{i,t}-At\kappa_i`$, with $`A`$ larger by at least 4 than the uniform constant in (E) on the intersections of the closures of the $`Y_i`$.

For the indices active at $`x`$ (those with $`x\in Y_i`$) take

```math
B_t(x)=M_t\big((F_i(x))_i\big),\qquad
M_t(s)=\int \max_i(s_i+ty_i)\prod_i\eta(y_i)\,dy_i,
```

where $`\eta`$ is a nonnegative smooth density supported in $`(-1,1)`$ of integral one. This is the regularized maximum construction of Richberg type, as in [Demailly, Chapter I, Section 5E](https://www.ime.usp.br/~cordaro/wp-content/uploads/2022/03/Jean-Pierre-Demailly-Complex-Analytic-and-Differential-Geometry-1.pdf). A candidate more than $`2t`$ below the largest can be omitted without changing the function. Such is the case near the boundary of its set by comparison with a core $`W_j`$. Thus $`B_t`$ is globally smooth. On each $`Y_i`$ it differs from $`B_{i,t}`$ by $`O(t)`$ by (E), so it converges in $`L^1`$ to the global potential represented by $`U_i-\psi_i`$.

Convolution shows that $`M_t`$ is convex, increasing in each entry in the weak sense, and equivariant under common translations. Its first partials are nonnegative with sum one. Its Hessian is positive semidefinite, kills the all-ones vector, and is bounded in norm by $`C/t`$ by scaling and the Lipschitz bound for the maximum.

Set $`\Theta_t=\Theta+dd^cB_t`$. The chain rule writes this form as the convex combination with weights $`\partial_i M_t`$ of $`dd^c V_{i,t}-At\,dd^c\kappa_i`$, plus the positive term from the Hessian of $`M_t`$ acting on first derivatives. This gives the lower bound in (A). In the Hessian term one can subtract the derivative of any one active $`F_j`$ from all the derivatives, since the row and column sums vanish. On a unit plaque tangent the differences cost $`O(t\ell_t)`$ by (F), including the penalties. Thus that term is at most $`Ct^{-1}(t\ell_t)^2`$. The convex combination obeys the same bound by (D). Weak convergence follows from $`L^1`$ convergence of the potentials. This proves (A).

## 5. Pairings and powers

For clarity, directed means supported on $`L`$ with measure coefficients acting only on the restrictions of test forms to the plaque tangent spaces. This includes integration currents of compact leaves. Since $`R`$ has order zero,

```math
\|\Theta_t\wedge R\|_{\rm TV}\le Ct\ell_t^2\|R\|_{\rm TV}.
```

For closed $`R`$, pairing with any smooth closed complementary test form and using Stokes proves the asserted vanishing in cohomology. For $`dd^c`$-closed $`R`$ of bidimension $`(1,1)`$, the equality $`\int_X\Theta\wedge R=\int_X\Theta_t\wedge R`$ gives the last pairing assertion. Only products with smooth forms occur here.

Suppose now that $`\omega`$ is Kähler and $`T\ne0`$. The class has positive pairing with $`\omega^{k-1}`$. All nonzero diffuse invariant transverse measures on the same $`L`$ give proportional classes. Indeed, after normalizing that pairing to one, the difference of two such classes is primitive and has square zero against $`\omega^{k-2}`$ by the pairings just proved. Negative definiteness on primitive real $`(1,1)`$-classes forces equality by the Hodge index theorem. If $`h^{1,1}(X)=1`$, even a single such measure is impossible.

There is a mass estimate for powers of these particular approximants. For a fixed large $`C`$, the smooth closed forms $`S_t=\Theta_t+Ct\omega`$ are positive. For $`1\le j\le k`$,

```math
\int_X S_t^j\wedge\omega^{k-j}
=(Ct)^j\int_X\omega^k+j(Ct)^{j-1}\int_X T\wedge\omega^{k-1}
```

by $`[T]^2=0`$. Expanding $`(S_t-Ct\omega)^p`$ and using positivity therefore gives $`\|\Theta_t^p\|_{\rm TV}=O(t^{p-1})`$ for $`2\le p\le k`$. The estimate concerns the smooth sequence constructed above. It does not require defining an intrinsic product of singular currents.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
