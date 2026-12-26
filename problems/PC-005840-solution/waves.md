# Plane-wave hierarchy and the analytic moment condition

This is the second construction in [the main solution](proof.md), using its notation and equation numbering. The metric has two transverse directions and the field may have arbitrary curvature coupling. No assumption about lack of focusing beyond a local chart is required.

## 2. Existence theorem and data

Take $`m=0`$, arbitrary real $`\xi`$, gravitational coupling $`\kappa>0`$ and zero renormalized cosmological constant. Use units with $`\hbar=1`$. Choose the flat vacuum normalization, absorbing a finite Einstein-tensor term into the gravitational coupling. The curvature-squared counterterms are allowed. Work near $`u=0`$ with

```math
u=(t-z)/\sqrt2,\qquad v=(t+z)/\sqrt2,\qquad
ds^2=-2du\,dv+h_{AB}(u)dx^A dx^B,\qquad h=a^2 s,\quad\det s=1 .
\tag{4}
```

Capital indices now denote the two transverse directions. The input consists of

* a real analytic positive symmetric unimodular two-by-two matrix $`s(u)`$ and two numbers $`a(0)>0,a'(0)`$,
* a real symmetric infinite matrix $`(d_{ij})_{i,j\ge0}`$ with all finite principal sections positive semidefinite, and constants $`C,\rho>0`$ such that

```math
|d_{ij}|\le C\,i!j!\rho^{-i-j},\qquad 1-\kappa\xi d_{00}\ne0 .
\tag{5}
```


**Theorem.** These data give a convergent solution of the hierarchy and of the semiclassical Einstein equation on a globally hyperbolic neighborhood, with a zero-mean quasifree Hadamard state. The moment solution is unique locally in the analytic sector (4) with a remainder depending analytically just on $`u,u'`$ and the specified singular subtraction. The matrix is prescribed at one null-coordinate value, not on a two-point domain. Its infinitely many entries can be arbitrary subject to (5) and positivity. There is no finite-rank or finite-order cutoff.

In Cauchy terms the two shear functions are free profiles on $`t=0`$, since $`u=-z/\sqrt2`$ there. The area function on that slice obeys a constraint that will be solved below. The normal derivatives of the traveling profiles equal minus their $`z`$ derivatives. These are restricted wave data and do not purport to be open in the unrestricted gravitational data.

## 3. A positive singular germ on the unknown metric

For now take any positive $`a`$ in (4). The one-form $`du`$ is parallel. With primes denoting $`u`$ derivatives where applicable,

```math
\Box=-2\partial_u\partial_v-2(a'/a)\partial_v+h^{AB}\partial_A\partial_B,\quad
R=0,\qquad
R_{uu}=-2a''/a-\tfrac14\operatorname{tr}[(s^{-1}s')^2] .
\tag{6}
```

The trace in (6) means the trace **of the square**. All other Ricci components vanish. For example the nonzero connection types are $`\Gamma^A_{uB}=\tfrac12 (h^{-1}h')^A{}_B`$ and $`\Gamma^v_{AB}=\tfrac12 h'_{AB}`$, and
$`R_{uu}=-\tfrac12\operatorname{tr}[(h^{-1}h')']-\tfrac14\operatorname{tr}[(h^{-1}h')^2]`$.

Write $`\Delta u=u-u'`$, $`r=x_\perp-x_\perp'`$, and define

```math
H_0=\int_0^1 h^{-1}(u'+\theta\Delta u)\,d\theta,\quad
\sigma=-\Delta u\,\Delta v+\tfrac12 r^T H_0^{-1}r,\quad
U=\frac{1}{a(u)a(u')\sqrt{\det H_0}}.
\tag{7}
```

The transverse momentum of a geodesic is constant, giving (7) by integration of its action on the unit affine interval. The mixed Hessian determinant of $`\sigma`$ in absolute value is $`1/\det H_0`$ by expansion in the $`v,v'`$ rows or columns. Dividing by the two volume factors gives $`U^2`$. Thus $`U`$ is the square root of the van Vleck determinant. These formulas are regular at $`\Delta u=0`$. Since $`\Box U=0`$ in either slot, the first logarithmic transport source vanishes and every log coefficient is zero. Plane-wave tail and propagator formulas also appear in [Harte](https://arxiv.org/abs/1309.5020) and [Scalar propagator for planar gravitational waves](https://arxiv.org/abs/2204.12930). Here the Ricci tensor is allowed to be nonzero.

A direct positivity and normalization check is important. Use the following distribution on a small convex neighborhood,

```math
W_0=\frac1{a(u)a(u')}
\int_{0}^{\infty}\int_{\mathbb R^2}
\frac{dk\,d^2p}{(2\pi)^3\,2k}\,
\exp\!\left(-ik\Delta v+ip\cdot r
-\frac{i}{2k}\,p^T\int_{u'}^u h^{-1}(w)\,dw\,p\right).
\tag{8}
```

For each $`k>0,p`$ this is a positive mode product. The factor $`1/a`$ cancels the first-order term in (6) and the phase solves the rest of that equation. For distributional convergence one can insert compact momentum cutoffs and pass to the limit on test functions. After smearing the $`v,x_\perp`$ variables there is rapid decay in $`k,|p|`$. For $`0<k<1`$ and $`|p|^2>k`$, integration by parts in $`u`$ gains arbitrary powers of $`k/|p|^2`$ on a compact chart since $`p^Th^{-1}(u)p`$ is uniformly comparable to $`|p|^2`$. The region $`|p|^2\le k`$ has area $`O(k)`$. These estimates give integrability even with the $`1/k`$ factor and apply to two-point test functions as well.

At fixed endpoints change variables to $`P=H_0^{1/2}p`$, $`R_\perp=H_0^{-1/2}r`$. Now (8) is $`U`$ times the ordinary Minkowski massless vacuum distribution in the differences $`(\Delta u,\Delta v,R_\perp)`$. To see the change at the singular loci, apply the linear change in the relative transverse coordinate to a test function first. Its Fourier transform there is uniformly Schwartz. The new phase is $`-|P|^2\Delta u/(2k)`$ in the oscillatory exponential, and the same integration-by-parts estimate applies, also to smoothly scaled momentum cutoffs. Thus the distributional pullback is valid. In particular with future time $`t`$,

```math
W_0=\frac{U}{8\pi^2\sigma_+},\qquad
\sigma_+=\lim_{\epsilon\downarrow0}\left(\sigma+i\epsilon(t-t')+\epsilon^2/2\right)
\tag{9}
```

where the limit is understood on the reciprocal. This proves both positivity and the local Hadamard prescription without a formal identification of divergent coincidence integrals.

Take a sufficiently small causally convex globally hyperbolic diamond inside a normal convex chart. The antisymmetric part of (9) has the canonical normalization. Indeed the local retarded minus advanced fundamental solution has just the null term with the same $`U`$ and no tail, by the transport equations, and the coefficient agrees with flat space in normal coordinates. Equivalently the antisymmetric part has zero equal-time data and the canonical normal-derivative jump from (9), propagated by (6). Causal convexity makes this the intrinsic commutator on the diamond. Thus (8) is an actual quasifree reference state and supplies the subtraction itself. No boundary data at a plane-wave caustic are involved. The singular part and every jet of its transport coefficients are now determined on the solved geometry.

## 4. Solving the infinite system

Use moment coordinates $`k_{ij}`$ for $`[\partial_u^i\partial_{u'}^j w]`$. In the stated sector the closed equations are

```math
\begin{aligned}
\partial_t k_{ij}&=(k_{i+1,j}+k_{i,j+1})/\sqrt2,\qquad
\partial_z k_{ij}=-\partial_t k_{ij},\qquad \partial_A k_{ij}=0,\\
k_{ij}|_{u=0}&=d_{ij}.
\end{aligned}
\tag{10}
```

They embed in (1) via

```math
M_{ab,\ell e_z}=(-1)^\ell 2^{-(a+b+\ell)/2}k_{a,b+\ell}
```

with zero components for transverse differentiation. In the other direction the diagonal spatial derivative reconstructs additional first-slot derivatives. This is an invariant subsystem of (2). Indeed all derivatives in either argument of the smooth remainder are along $`du`$ or $`du'`$, and (6) annihilates every such scalar function. In Gaussian time the $`c\partial_t`$ and the coefficient of $`\partial_z`$ in $`\Delta_h`$ cancel on these functions, as do the second derivatives in $`t,z`$. The hierarchy contains infinitely many shifts even though its spatial transport is unidirectional.

The solution forced by the matrix at $`u=0`$ is

```math
k_{ij}(t,z)=\sum_{m,n\ge0}\frac{u^{m+n}}{m!n!}d_{i+m,j+n}.
\tag{11}
```

In particular on $`|u|\le r_0<\rho`$ its absolute value is bounded by

```math
\frac{C i!j!}{\rho^{i+j}(1-r_0/\rho)^{i+j+2}} .
```

This follows by two binomial series. It proves convergence, stability under a change of data in the factorially weighted norm on smaller radii, and permits termwise differentiation. Analytic uniqueness follows by iterating (10). Spatial Taylor reconstruction gives the same kernel throughout the common polydisk,

```math
w(u,u')=\sum_{i,j\ge0} d_{ij}\frac{u^i(u')^j}{i!j!}.
\tag{12}
```

For each finite principal truncation the right side is a positive kernel by the quadratic form condition. The uniform limit is positive on compact subintervals, and real symmetry leaves the commutator unchanged. The positivity test is also necessary for a smooth **positive addition** $`w`$, by approximating derivatives of point masses. It need not characterize all possible differences of states. This resolves the moment-realizability issue in this sector and proves that $`W_0+w`$ is Hadamard. In particular an infinite-rank $`d`$ does not require specifying individual mode functions.

## 5. Coupling and backreaction

All independent curvature components have type $`R_{uA uB}`$. The products $`R^2`$, $`R_{ab}R^{ab}`$, $`R_{abcd}R^{abcd}`$ and the rank-two contractions of two curvatures vanish because each contracted lower $`u`$ would require a lower $`v`$. The scalar curvature vanishes and $`\Box R_{ab}=0`$ by parallelness of $`du`$ and (6). Thus the curvature-squared variations vanish too, using the four-dimensional Gauss–Bonnet identity for the Riemann-squared variation. There is no local conservation correction from $`P H`$ in (9). These facts and the normalization in Section 2 remove the last term in (3).

Consequently the **full** renormalized stress tensor is

```math
\langle T_{ab}\rangle=
\left[k_{11}-\xi\, k_{00}''+\xi R_{uu}k_{00}\right ]\,(du)_a(du)_b,\qquad
k_{00}''=k_{20}+2k_{11}+k_{02}.
\tag{13}
```

It is conserved since its amplitude depends only on $`u`$ and the null form is parallel. The point-split metric contraction and the diagonal wave operator both give zero. The improvement term with $`k_{00}''`$ is a derivative of the **diagonal**, which is why the cross entry matters.

The remaining coupled equations reduce exactly to

```math
J(u)=\frac{\kappa[k_{11}-\xi(k_{20}+2k_{11}+k_{02})]}{1-\kappa\xi k_{00}},
\qquad
a''=-\left(\frac18\operatorname{tr}\!\left[(s^{-1}s')^2\right]+\frac J2\right)a.
\tag{14}
```

By (5) the denominator stays away from zero after shrinking the interval. Equation (14) with the two prescribed initial numbers has a unique local analytic solution, still positive on a possibly smaller interval. Substitution into (6) gives $`R_{uu}=J`$. All components of $`G_{ab}=\kappa\langle T_{ab}\rangle`$ hold, including the initial normal and mixed constraints. The system is triangular in the chosen moment variables, with the state determining curvature and the resulting metric determining the full singular covariance (7)–(9). This proves the theorem.

In particular the result does not assume a metric-independent vacuum kernel on a curved spacetime. For discussion of the smooth and singular split see also [the Cauchy-surface treatment](https://arxiv.org/abs/2406.01498). The null source differs from the metric-proportional stress discussed in [the review](https://arxiv.org/abs/2509.02051) and from imposing a vanishing effective source in [quantum stealth constructions](https://arxiv.org/abs/2412.08402).

## 6. A genuinely inhomogeneous example

Set $`\kappa=1,\ \xi=1/6`$, $`a(0)=1,\ a'(0)=0`$,

```math
s=\operatorname{diag}(e^{2b},e^{-2b}),\quad b=u^2/5,\quad
d_{ij}=\delta_{ij}i!/20 .
```

Then

```math
w=e^{uu'}/20,\quad k_{11}=(1+u^2)e^{u^2}/20,\quad
J=\frac{(2+u^2)e^{u^2}}{60-e^{u^2}/2},\qquad
a=1-\frac{u^2}{119}-\frac{551u^4}{35700}+O(u^6).
```

Here the area equation is $`a''+[(b')^2+J/2]a=0`$. The two transverse curvature eigenvalues in the frame normalized by $`ae^{\pm b}`$ have difference $`-2b''-4(a'/a)b'`$, nonzero at zero. There is a Weyl wave as well as null stress.

Even allowing a different foliation this example does not admit locally transitive spacelike homogeneous slices. Where $`J>0`$ there is an invariant function $`I`$ defined as the proportionality factor of the covariant tensors

```math
(\nabla{\rm Ric})^{\otimes2}=I\,{\rm Ric}^{\otimes3},
\qquad I=(J')^2/J^3 .
```

Although polynomial scalar contractions vanish, this ratio is well defined because the tensor on the right before multiplication is nonzero. It has $`I(0)=0`$, $`I''(0)=128881/238`$. Thus on an open subinterval with $`I'\ne0`$ every isometry orbit lies in a null $`u`$-level, which cannot contain a three-dimensional spacelike orbit. This also rules out a timelike Killing field there. The traveling dependence is physical.

## 7. Domain and a smooth limitation

The time interval is local for good reason. Put $`F=1-\kappa\xi k_{00}`$, $`\theta=2a'/a`$. For $`F>0`$, (14) implies

```math
\left(\theta+\frac{F'}F\right)'=
-\frac12\theta^2-\frac14\operatorname{tr}[(s^{-1}s')^2]
-\frac{\kappa k_{11}}F-\left(\frac{F'}F\right)^2
\ \le\ -\frac13\left(\theta+\frac{F'}F\right)^2 .
```

The trace is nonnegative by similarity to a symmetric matrix, and $`k_{11}\ge0`$ by kernel positivity. By comparison in both time directions a nontrivial solution cannot have positive $`a,F`$ in this Rosen chart over the entire line. This is a chart and sector limitation, not a spacetime singularity theorem.

No theorem identifying all smooth local states with their infinite coincident jets is possible without extra conditions. On (4) let $`f`$ be flat at zero, zero on $`u\le0`$, and equal to $`\exp(-1/u^2)`$ for $`u>0`$. Let $`g(u)=f(-u)`$. The two kernels $`(f+g)\otimes(f+g)`$ and $`(f-g)\otimes(f-g)`$ are positive smooth bisolutions with identical jets at **every** diagonal point. Their difference is nonzero arbitrarily close to $`(0,0)`$. Both give the same smooth area equation and can be added to the same $`W_0`$ on its local solution. This is a genuine ambiguity of germ reconstruction, independent of any truncation. It explains the analytic restriction in the uniqueness statement.

[check.py](check.py) computes the Ricci tensor directly for a general transverse matrix, checks the eikonal and transport identities using the integrated inverse metric, tests both spatial jet actions, and computes the example recursively with exact arithmetic. It tests the undivided Einstein equation through degree fourteen. The positivity, convergence, Hadamard property and existence arguments are analytic.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
