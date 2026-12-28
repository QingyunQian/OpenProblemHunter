# Partial result on positive local stress lifts and two special semiclassical families

The additions are a positive stress lift and explicit symmetry-free data with positive states. The plane-wave construction makes no such symmetry claim.

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9977#issuecomment-8115959885) identifies [Juárez-Aubry and Modak, Theorem 7](https://arxiv.org/abs/2110.01719) for local conformally static solutions from constrained data and [Juárez-Aubry, Theorem 1](https://arxiv.org/abs/2412.08402) for ξ = 1/2 without guaranteed positivity.

**Yes, as an existence question.** I give a spatial moment hierarchy and solve it in two classes of four-dimensional spacetimes. The principal result is a class with **no local Killing fields**, nonzero backreaction and compatible positive quasifree Hadamard states. It uses a constructive local inverse of the conformally improved stress tensor. The Cauchy data for the conformal factor can depend on all three spatial coordinates.

The [second construction](waves.md) treats nonzero Weyl curvature, massless scalar fields of arbitrary curvature coupling and freely prescribed infinite positive moment matrices in a plane-wave sector. There one can also see explicitly why all coincidence jets need not reconstruct a smooth state germ.

I address the existence question in [Gottschalk and Siemssen, pp. 32–33](https://arxiv.org/pdf/1809.03812) and [the review, Section 2](https://arxiv.org/abs/2509.02051). Neither result requires FLRW symmetry. Both are local results with specified classes of data. Well-posedness for arbitrary, independently supplied metric and state data is a stronger question.

## 1. A general local hierarchy

Use signature $`-+++`$ and Gaussian coordinates $`g=-dt^2+h_{ij}(t,x)dx^i dx^j`$. Write the scalar operator as

```math
P=-\partial_t^2-c\partial_t+D,\qquad
c=\partial_t\log\sqrt{\det h},\quad
D=\Delta_h-m^2-\xi R=\sum_{|\gamma|\le2}d_\gamma\partial_x^\gamma .
```

Choose the Wightman prescription with a fixed length in the logarithm. Subtract the singular Hadamard germ $`H`$ from the two-point function and write $`w=W-H`$. For finite computations one can equivalently use a Hadamard subtraction of sufficiently high order at each jet. In four dimensions the singular terms are proportional to

```math
U/\sigma_++\sum_{j\ge0}v_j\sigma^j\log(\sigma_+/\ell_0^2)
```

with the distributional boundary value also on the logarithm. Here $`\sigma`$ is half the signed squared geodesic distance. The transport coefficients are determined by the metric and $`P`$. No convergence of the smooth-metric Hadamard expansion is assumed. At a prescribed derivative order $`k`$, choose the truncation so the remainder after subtraction has more than $`k+2`$ derivatives. Higher subtractions change neither those jets nor the required orders of $`f_i=-P_i H`$ since the new terms vanish to growing order at the diagonal. This defines coherent jets satisfying $`P_i w=f_i`$ for the two slots. Fix the smooth subtraction convention throughout. In the solution class below $`H`$ itself is an exact bisolution.

Use the following four sequences of spatial tensor components, multi-indexed by $`\nu\ge0`$:

```math
M_{ab,\nu}(t,x)=
\left[\partial_t^a\partial_{t'}^b\partial_{x'}^\nu w\right],
\qquad a,b\in\{0,1\}.
\tag{1}
```

Square brackets set both points equal **after** differentiating. They are coordinate Taylor coefficients up to factorials. Equivalently the smooth remainder is expanded in the symmetric powers of $`x'-x`$ on the equal-time slice, with the two normal data in each variable. Covariant Taylor coefficients differ by a triangular change of basis. Let $`S_j`$ shift $`\nu`$ to $`\nu+e_j`$. The actions of $`\partial_{x^j}`$ and $`\partial_{x'^j}`$ before restriction are $`\partial_j-S_j`$ and $`S_j`$. Products by a second-slot coefficient $`b`$ act by the matrix

```math
(\mathcal B(b)M)_\nu=\sum_{\eta\le\nu}{\nu\choose\eta}(\partial^\eta b)M_{\nu-\eta}.
```

Thus $`D_1=\sum d_\gamma(\partial-S)^\gamma`$ and $`D_2=\sum\mathcal B(d_\gamma)S^\gamma`$. For first-slot multiplication use the ordinary coefficient. Define the missing two-normal derivatives by

```math
\begin{aligned}
M_{2b}&=-cM_{1b}+D_1 M_{0b}
   -([\partial_{t'}^b\partial_{x'}^\nu f_1])_\nu,\\
M_{a2}&=-\mathcal B(c) M_{a1}+D_2 M_{a0}
   -([\partial_t^a\partial_{x'}^\nu f_2])_\nu.
\end{aligned}
```

The PDE is

```math
\boxed{\partial_t M_{ab}=M_{a+1,b}+M_{a,b+1}\quad (a,b=0,1).}
\tag{2}
```

There is no $`M_{22}`$ on the right. Differentiation of the two identities eliminates higher normal derivatives by induction. This proves closure under repeated application of $`P`$ on the full germ, including the lower-order corrections from the inhomogeneous coefficients. In particular keeping only radial powers would lose the $`S_j`$ actions.

For example, with $`w`$ symmetrized put $`K_0=[w]`$, $`P_{ab}^{\rm mix}=[\nabla_{(a}\nabla_{b')}w]`$ using parallel identification at coincidence. The matter term in the metric equation is

```math
\langle T_{ab}\rangle =
P_{ab}^{\rm mix}-\tfrac12 g_{ab}(g^{cd}P_{cd}^{\rm mix}+m^2 K_0)
+\xi(G_{ab}+g_{ab}\Box-\nabla_a\nabla_b)K_0
+\text{local geometric terms}.
\tag{3}
```

Here $`a,b`$ are spacetime indices. This is the point split classical expression with the conservation correction and finite renormalizations in the last term. The mixed derivatives in it are read off using (1), for example $`(\partial_i-S_i)S_j M_{00}`$ at index zero for the spatial components before symmetrization. The derivatives of $`K_0`$ are diagonal derivatives. Equations (1)–(3) and the metric equation involve only jets. At this generality the geometric forcing in (2) can require arbitrarily high metric jets as the moment order increases. Closure as jet identities does not resolve derivative loss, convergence or state positivity.

For perspective, on a **given** analytic background subtracting a reference bisolution gives a homogeneous version of (2). If the four initial series in the spatial difference converge jointly analytically in the base point and difference, they are analytic Cauchy kernels. Solving the two Klein–Gordon equations successively by Cauchy–Kowalevski gives the corresponding local analytic bisolution. First evolve the two primed Cauchy data in the unprimed slot, then evolve in the primed slot. The first equation persists by commutation and uniqueness with zero data for its residual. Conversely time differentiation of (2) fixes every time Taylor coefficient. These arguments are local, for compatible analytic data, and do not by themselves give a positive state. We next solve the **coupled** problem with positivity.

## 2. A local existence theorem without spatial or time symmetry

**Theorem.** In the conformally flat class, prescribe two sufficiently small real analytic Cauchy functions for the metric exponent in the scheme specified below. There exist compatible analytic moment data and a positive Hadamard state solving all the coupled equations locally. Some such solutions have no local isometries other than the identity. In another scheme with a nonzero fourth order term one can instead take four analytic Cauchy functions. We use a zero renormalized cosmological constant and Newton coupling fixed after any finite Einstein term is absorbed.

Use signature $`(-+++)`$, $`G_{ab}=R_{ab}-Rg_{ab}/2`$, $`\kappa>0`$, and a single real massless conformally coupled scalar in four dimensions. All constructions are local about the origin. We can shrink to a causally convex open double cone at the end.

## 3. A flat-space lifting theorem

Let $`S_{ab}(x)`$ be any real analytic symmetric tensor germ with $`\partial^a S_{ab}=0`$ and $`\eta^{ab} S_{ab}=0`$. There exists a real symmetric analytic **positive semidefinite** kernel $`K(X,Y)`$ solving the wave equation in each variable, with


```math
\mathcal T_{ab}K=[\partial_{X^a}\partial_{Y^b}K]
-\tfrac12\eta_{ab}[\partial_X\cdot\partial_Y K]
+\tfrac16(\eta_{ab}\Box-\partial_a\partial_b)[K]=S_{ab}.
```


Brackets denote the diagonal. The last derivatives act on the diagonal function. It follows that $`W_{\rm M}+K`$ is a centered quasifree Hadamard two-point function on the double cone, with the canonical commutator of the restricted Minkowski vacuum. Positivity here refers to the full kernel on test functions, beyond any finite matrix of moments.

### Lifting the second relative moments

Put $`q=(X+Y)/2`$, $`z=X-Y`$, $`D=\partial_q\cdot\partial_z`$, $`B=z^2\Box_q-(z\cdot\partial_q)^2`$, $`Z=z^az^b S_{ab}(q)`$. Start with


```math
K_0=\sum_{j\ge0} c_j B^j Z,\qquad
c_0=-\tfrac12,\qquad c_j=-\frac{c_{j-1}}{8j(2j+5)}.
```


These are successive symmetric relative Taylor moments of orders $`2j+2`$. We have $`DZ=\Box_z Z=0`$, $`[D,B]=0`$ and


```math
[\Box_z,B]=(6+4z\cdot\partial_z)\Box_q-4(z\cdot\partial_q)D.
```


Thus $`\Box_z B^j Z=2j(2j+5)\Box_q B^{j-1}Z`$ by the commutator sum. This proves both moment equations $`DK_0=0`$ and $`(\Box_z+\tfrac14\Box_q)K_0=0`$, equivalent to the two wave equations. The expansion converges normally in a smaller complex polydisc. With radius loss $`\delta`$ for $`q`$, Cauchy estimates bound $`B^jZ`$ by $`C|z|^2(C'|z|^2/\delta^2)^j(2j)!`$ and $`|c_j|\le1/(2\cdot16^j(j!)^2)`$. Derivatives follow on smaller discs. Since $`[K_0]=0`$ and $`[\partial_{X^a}\partial_{Y^b}K_0]=-2c_0 S_{ab}`$, this lifts $`S`$. A nonzero $`K_0`$ has zero diagonal and cannot itself be positive.

### An absolutely summable dictionary

For some fixed small $`r>0`$ there is an expansion


```math
K_0(X,Y)=\sum_{i,j} C_{ij}p_i(X)p_j(Y),\qquad
p_i(X)=v_i(X)^{n_i},\quad v_i(X)=\ell_i\cdot X/r,
\qquad \sum_{i,j}|C_{ij}|<\infty.
```


Here $`C`$ is real symmetric, $`\ell_i`$ are real null covectors with time component of magnitude one, and $`n_i\ge0`$. To see this, use bidegree in the Taylor series about $`(0,0)`$. Each homogeneous block separately solves both wave equations since each wave operator lowers only its own degree by two. A degree $`n`$ homogeneous wave polynomial in one variable is fixed by its value and time derivative at time zero, of spatial degrees $`n,n-1`$. For degree $`m\ge1`$, write each monomial $`y_1\cdots y_m`$ in spatial coordinates, repetitions allowed, as


```math
\frac{1}{2^m m!}\sum_{\epsilon_i=\pm1}
\Big(\prod_i\epsilon_i\Big)\Big(\sum_i\epsilon_i y_i\Big)^m.
```


Normalizing the spatial linear forms to unit length costs total absolute coefficient sum at most $`m^m/m!\le e^m`$. Constants require just one term. The wave extensions of $`(\nu\cdot\mathbf x)^n`$ with zero velocity and of zero displacement with velocity $`(\nu\cdot\mathbf x)^{n-1}`$ are respectively


```math
\tfrac12\big[(\nu\cdot\mathbf x+t)^n+(\nu\cdot\mathbf x-t)^n\big],\qquad
\tfrac1{2n}\big[(\nu\cdot\mathbf x+t)^n-(\nu\cdot\mathbf x-t)^n\big].
```


Use the second formula only for $`n\ge1`$, with an arbitrary unit $`\nu`$ for constant velocity. Applying these operations in both variables costs at most an exponential in the total degree. The derivative data for a homogeneous block are just its coefficients of temporal power one, so extracting them costs no uncontrolled differentiation factors. The original Taylor series is absolutely convergent on a polydisc. Absorbing the powers $`r^{n_i+n_j}`$ into the coefficients gives the asserted summability after shrinking $`r`$. Symmetrize the coefficients and allow repeated labels.

### A positive completion with exactly zero change in stress

For $`p=v^n`$ with $`n\ge1`$ and $`v`$ a null linear form the stress of $`p\otimes p`$ is


```math
\tfrac13\big(2p'^2-pp''\big)\,dv\otimes dv
=\tfrac13 n(n+1)v^{2n-2}\,dv\otimes dv.
```


For $`n\ge1`$ take $`q_n=1/b_n`$ where


```math
b_n''=-n(n+1)v^{2n-2} b_n^3,\qquad b_n(0)=1,\quad b_n'(0)=0.
```


Then $`2q_n'^2-q_n q_n''=b_n''/b_n^3`$. Hence $`p\otimes p+q_n(v)\otimes q_n(v)`$ is positive, solves both wave equations and has zero stress. For $`n=0`$ set $`q_0=0`$. Uniform holomorphy and boundedness hold on $`|v|<1/8`$. Indeed the twice-integrated equation is a contraction in the sup-norm ball $`\|b-1\|\le1/2`$ about the constant one. Its integral coefficient is bounded by


```math
\frac{n(n+1)(1/8)^{2n}}{(2n)(2n-1)}\le 1/64,
```


to be multiplied by $`(3/2)^3`$ for the displacement and $`3(3/2)^2`$ for the Lipschitz constant.

Write $`\lambda_i=\sum_j|C_{ij}|`$ and $`q_i^*=q_{n_i}(v_i)`$. Now set


```math
K=K_0+\sum_i\lambda_i(p_i\otimes p_i+q_i^*\otimes q_i^*).
```


On a small common complex neighborhood with $`|v_i|<1/8`$ for all $`i`$, the kernels converge normally and the equations hold term by term. The matrix $`C+\mathrm{diag}(\lambda_i)`$ is positive on bounded sequences by $`2|a_i a_j|\le|a_i|^2+|a_j|^2`$ and absolute summability. Smear against any test function to obtain positivity of $`K`$. The compensators leave the prescribed tensor exactly unchanged. This completes the lifting theorem. Its local character and the improvement term at conformal coupling are essential.

## 4. Solving the coupled hierarchy

Set $`g=e^{2w}\eta`$ with $`w`$ real analytic. Take the reference state $`W^0_g=e^{-w(X)-w(Y)}W_{\rm M}`$, and write $`W_g=W^0_g+e^{-w(X)-w(Y)}K`$. The conformal wave operator intertwines these bisolutions since $`P_g(e^{-w}\phi)=e^{-3w}\Box_\eta\phi`$. The conformal causal propagator has the same two weights. Positivity and the Hadamard property follow on the diamond, also see [Juárez-Aubry and Modak, Prop. 5](https://arxiv.org/pdf/2110.01719). The analytic moments used here are those of the rescaled difference from this reference. Ordinary Hadamard moments follow by the product rule and the known smooth correction $`W^0_g-H_g`$. No assumption on convergence of that latter correction's Taylor series is needed.

In the flat-vacuum normalization and scheme without the $`\Box_g R`$ trace term, the reference stress is


```math
\mathcal A_{ab}=-\frac{1}{2880\pi^2}
\left(R_a{}^cR_{cb}-\tfrac23 RR_{ab}
 -\tfrac12g_{ab}R_{cd}R^{cd}+\tfrac14g_{ab}R^2\right).
```


See [Herzog and Huang, Eq. (23) and the scalar Casimir-energy discussion](https://arxiv.org/pdf/1301.5002). This is the conformal image of the Minkowski vacuum. The finite $`R^2`$ freedom permits this scheme. In (23) the real scalar has $`a_4=1/360`$. Here the vacuum is obtained from the flat vacuum by conformal transport. The curvature formula is local with indices contracted using the continued metric. The tensor is conserved on conformally flat metrics, by the contracted Bianchi identity and $`\nabla_a(R_{bc}-Rg_{bc}/6)=\nabla_b(R_{ac}-Rg_{ac}/6)`$, and has trace $`(R_{ab}R^{ab}-R^2/3)/(2880\pi^2)`$. Smooth state differences transform as the improved classical stress by polarization, giving $`\langle T_{ab}\rangle_g=\mathcal A_{ab}+e^{-2w}\mathcal T_{ab}K`$.

First solve the scalar trace equation


```math
-R/\kappa-(R_{ab}R^{ab}-R^2/3)/(2880\pi^2)=0.
```


Indeed $`R=-6e^{-2w}(\Box_\eta w+\partial w\cdot\partial w)`$ and $`R_{ab}=-2w_{,ab}-\eta_{ab}\Box_\eta w+2w_{,a}w_{,b}-2\eta_{ab}\partial w\cdot\partial w`$. The derivative of this equation in $`w_{,tt}`$ at the zero jet is $`-6/\kappa`$. The analytic implicit function theorem and Cauchy–Kovalevskaya give a local solution for any small analytic displacement and velocity data. Now


```math
S_{ab}=e^{2w}\big(G_{ab}/\kappa-\mathcal A_{ab}\big)
```


is real analytic, flat-traceless and flat-conserved. The last statement follows from $`\nabla_g^a E_{ab}=0`$, $`g^{ab}E_{ab}=0`$ implying $`\partial_\eta^a(e^{2w}E_{ab})=0`$ in four dimensions. Apply the positive lift. This solves every component of the Einstein equations, including the constraints. In another finite scheme add $`\gamma(2RR_{ab}-g_{ab}R^2/2+2(g_{ab}\Box_g-\nabla_a\nabla_b)R)`$ to $`\mathcal A`$. The trace equation then has the extra term $`-6\gamma\Box_g R`$, with nonzero principal time coefficient $`36\gamma e^{-4w}`$ when $`\gamma\ne0`$. The same construction works with four analytic initial jets.

This order of construction is useful for the PDE question. The trace equation fixes the jets of the conformal factor from the two (or four) initial functions. Thus every step in the relative moment recursion uses determined coefficients. Its normal convergence and the positivity completion yield an actual state in a common neighborhood. No specification of a putative off-diagonal two-point function on the unknown spacetime was needed. Different completions may give different states with the same stress.

The relative moments just constructed generate equal-time arrays by the substitution $`q=(X+Y)/2,z=X-Y`$ and differentiation. For clarity, let $`m_{ab,\alpha}(t,\mathbf x)=[\partial_{X^0}^a\partial_{Y^0}^b\partial_{\mathbf Y}^\alpha K]`$ with $`a,b=0,1`$. With $`D_1=\nabla_{\mathbf x}-\mathrm{shift}`$ and $`D_2=\mathrm{shift}`$ the closed equations are


```math
\partial_t m_{ab}=
\begin{cases}m_{1b}&a=0\\D_1^2m_{0b}&a=1\end{cases}
+\begin{cases}m_{a1}&b=0\\D_2^2m_{a0}&b=1.\end{cases}
```


Here each square sums over the three spatial directions. Conversely in the analytic class with locally uniform factorial bounds these equations solve the flat bisolution problem. The initial relative spatial series give the four analytic Cauchy kernels, and wave evolution in each argument separately realizes them. All time Taylor coefficients on the diagonal are fixed recursively by the displayed equations. For the coupled problem the lift constructs compatible initial arrays from metric data through a convergent moment recursion and a zero-stress completion. This proves local existence for that constrained family. It does not assert well-posedness for arbitrary independently chosen state and metric data.

## 5. Explicit noncosmological data with no local isometries

Use coordinates $`x_1,x_2,x_3`$, $`h_i=i`$ for $`i=1,2,3`$, and $`h_0=-6`$. Set


```math
w(0,\mathbf x)=\varepsilon\left(\tfrac12\sum_i h_ix_i^2+\tfrac16\sum_i x_i^3\right),\qquad
\partial_t w(0,\mathbf x)=\varepsilon x_1^3/6 .
```


For $`\gamma\ne0`$ also take $`w_{,tt}(0)=\Delta w(0)`$ and $`w_{,ttt}(0)=\Delta w_{,t}(0)`$. In either case the linearized solution $`f=\partial_\varepsilon w|_0`$ is the flat wave extension. The mixed tensor $`M=-\mathrm{Ric}^a{}_b/2`$ equals $`\varepsilon \partial^a\partial_b f+O(\varepsilon^2)`$ to the finite jet orders needed here. At the origin its first-order coefficient is diagonal with entries $`h_0,h_1,h_2,h_3`$. Write $`I_k=\mathrm{tr}(M^k)`$, $`k=2,3,4`$, and $`J=(\nabla_a R_{bc})(\nabla^aR^{bc})`$. At the origin


```math
\partial_i I_k=k\varepsilon^k(h_i^{k-1}-h_0^{k-1})+O(\varepsilon^{k+1}),\qquad
\partial_t I_k=O(\varepsilon^{k+1}),\qquad
\partial_t J=32\varepsilon^2+O(\varepsilon^3).
```


Indeed the only nonzero third derivatives of $`f`$ up to permutation are $`f_{iii}=f_{00i}=1`$. Among fourth derivatives with a time index, $`f_{0111}=f_{0001}=1`$, giving $`8 f^{,abc} f_{,0abc}=8(1+3)`$. The spatial $`3\times3`$ leading block is invertible by the Vandermonde determinant on four distinct $`h`$'s. Since $`\partial_i J=O(\varepsilon^2)`$, the four invariant differentials are independent for small nonzero $`\varepsilon`$ and remain independent on a neighborhood. A Killing field there annihilates all four invariants and hence vanishes. The state stress differs from the conformal vacuum already at first order, as the latter's algebraic anomaly starts quadratically in the scheme $`\gamma=0`$. Thus the construction allows nonzero backreaction without any local Killing symmetry.

Shrinking the neighborhood further, the four invariants give injective coordinates, ruling out even a nonidentity local isometry between open subsets in that chart. The coefficient of $`\varepsilon^{11}`$ in the determinant, with columns $`t,x_1,x_2,x_3`$ and rows $`I_2,I_3,I_4,J`$, is $`-774144`$.

## 6. Independent finite checks

The full command `python3 -IB check.py` includes the tests below. To run just the flat lift and invariant test, use the following command and compare to [its output](liftcheck.txt).

~~~sh
python3 -IB liftcheck.py
~~~

The [check](liftcheck.py) tests both wave equations and the mixed coincidence stress for polynomial sources of degree eight with timelike, spacelike and null arguments. It also checks the reciprocal identity, twenty monomials and the leading invariant determinant from the explicit linearized Cauchy solution. The [conformal check](conformal.py) also tests the conservation and trace of the anomaly at polynomial metric jets, the field intertwining formula and the conformal transformation of the improved stress. Together the programs give [these results](output.txt). The general results follow from the arguments above.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
