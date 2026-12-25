# Critical box crossings for uniform Bargmann–Fock coefficients via a growing-window coupling

The two-sided estimate for the positive left-to-right crossing of the specified rectangle for every sufficiently large real scale.

I prove a uniform coupling to the Gaussian field with error smaller than any fixed inverse power on windows where at least one coordinate is macroscopic. It includes strips touching an axis. A small shift of finitely many Gaussian means then transfers a positive crossing and a transverse negative crossing, giving both bounds.

## 1. The window and why the boundary matters

Write

```math
b_m(x)=e^{-x^2/2}x^m/\sqrt{m!},\qquad
F(x,y)=\sum_{m,n} U_{mn} b_m(x)b_n(y)
```

and call the version with independent standard normal coefficients $`G`$. Its covariance is $`\exp(-|z-z'|^2/2)`$. All coordinates used below are nonnegative.

I prove that for each fixed $`A>0`$ one can couple the two fields, separately at each large real $`R`$, so that

```math
\Pr\left(\sup_{W_R}|F-G|>R^{-A}\right)=o(1),\qquad
W_R=\{(x,y)\in[0,2R]^2:\max(x,y)\ge R/4\}.
```

Matching finitely many moments of the value at one point would be insufficient. Even at large scale, at a point on an axis only one row or column contributes. The proof uses a squared error summable in the distance of a coefficient block from that axis.

## 2. Projecting the coefficient blocks

Take $`L=\lceil\log R\rceil`$, $`h=L^2`$, $`J=\lceil4R\rceil`$. Use blocks $`I_j=\{j^2,\ldots,(j+1)^2-1\}`$, $`0\le j\le J`$. Keep pairs $`(j,k)`$ with $`\max(j,k)\ge R/8`$. On $`I_j`$ take the Euclidean subspace $`E_j`$ of vectors

```math
(b_m(c_j)P(m))_{m\in I_j},\qquad c_j=j+1/2,\quad\deg P\le h,
```

except that for $`j\le100(h+1)^2`$ use the whole coordinate space. Write $`\Pi_j`$ for orthogonal projection. The following three estimates have constants independent of $`R`$:

```math
\dim E_j=O(L^4),\qquad
\max_m(\Pi_j)_{mm}\le C L^4/(1+j),\qquad
\sup_{0\le x\le2R}\|(1-\Pi_j)b_{I_j}(x)\|_2=O_B(R^{-B})
```

for every fixed $`B>0`$.

For the leverage estimate, the squared weights at $`c_j`$ are comparable within an absolute factor. Indeed successive ratios are $`c_j^2/(m+1)=1+O(1/j)`$ across $`2j`$ steps. On $`[j^2,j^2+2j]`$ Markov's polynomial inequality bounds the derivative by $`h^2/j`$ times the interval maximum of $`|P|`$. From a maximizing point there is a one-sided interval of length at least $`j/(2h^2)`$ with $`|P|`$ at least half that maximum. It contains $`\gtrsim j/h^2`$ integers in the nontrivial case. The diagonal projection entry is the supremum of the squared coordinate of a unit vector in $`E_j`$, proving the estimate. For the full-space exception enlarge $`C`$.

For the approximation use $`b_m(x)\le e^{-(x-\sqrt m)^2/2}`$. This follows by comparing the log to its maximum at $`\sqrt m`$ using second derivative at most $`-1`$, and the maximum is at most one by the Poisson formula. The zeroth index and $`x=0`$ follow directly. Thus if $`|x-c_j|>L`$, the norm on this block is superpolynomially small. Otherwise, on a nontrivial block, with $`m_0=j^2+j`$,

```math
b_m(x)=b_m(c_j)\,\exp((c_j^2-x^2)/2+m_0\log(x/c_j))\,
\exp((m-m_0)\log(x/c_j)).
```

The exponent in the last factor has size $`O(L)`$. Replacing that exponential by its Taylor polynomial of degree $`h`$ gives relative error at most $`e^{O(L)}(CL)^{h+1}/(h+1)!`$, smaller than every fixed inverse power. Use $`\sum b_m(x)^2=1`$ to conclude. This argument does not require controlling a poorly conditioned monomial basis.

On each retained pair project to $`E_j\otimes E_k`$. It has dimension $`D=O(L^8)`$. A matrix of orthonormal rows for it has column vectors $`v_i\in\mathbb R^D`$ satisfying

```math
\sum_i v_iv_i^\top=I,\qquad \delta^2=\max_i\|v_i\|^2
\le C L^8/((1+j)(1+k))\le C L^8/R.
```

The columns are indexed by the individual coefficients of the block. Also $`\delta\ge c/R`$ by the trace and block size.

## 3. A small-column density bound with growing dimension

For the frames just specified let $`X=\sum_i v_i U_i`$ with independent uniforms on $`[-\sqrt3,\sqrt3]`$. Define $`H^2`$ to be the integral of the squared difference of square roots of densities. For an absolute fixed exponent $`C_0`$,

```math
H^2(\mathcal L(X),N(0,I_D))\le C L^{C_0}\delta^4+O_B(R^{-B}).
```

Here are details to keep the constants compatible with the growing dimension.

Put $`T=L^6`$, $`M(w)=\mathbb E\exp(w\cdot X)`$ with complex bilinear dot product. Symmetry, variance one and boundedness give the scalar analytic expansion $`\log\mathbb E e^{zU}=z^2/2+O(|z|^4)`$ on a fixed disk. Hence for $`\|x\|,\|s\|\le T`$,

```math
M(x+is)=\exp((x+is)\cdot(x+is)/2+O(\delta^2 T^4)).
```

Indeed the sum of squared moduli of the scalar arguments is at most $`2T^2`$ and their maximum modulus is at most $`2\delta T=o(1)`$. In particular the error in the exponent tends to zero.

For the inversion tail, a real exponential tilt of one uniform by any $`|a|\le1`$ has characteristic function of modulus at most $`(1+c u^2)^{-1/2}`$ at frequency $`u`$, for some absolute $`c>0`$. At zero use the uniform positive lower bound on the tilted variances. On compact annuli use continuity and strict inequality in the triangle inequality for a density on an interval. At infinity integrate the tilted density by parts for a uniform $`O(1/|u|)`$ bound. Combining these estimates by decreasing $`c`$ proves the assertion. Since $`|v_i\cdot x|\le1`$, independence and concavity of $`\log(1+cv)`$ in $`v\ge0`$ give

```math
\left|\frac{M(x+is)}{M(x)}\right|
\le(1+c\delta^2\|s\|^2)^{-1/(2\delta^2)}.
```

For this inequality use the chord from zero to $`\delta^2\|s\|^2`$ and $`\sum_i(v_i\cdot s)^2=\|s\|^2`$.

The integral of the last bound outside radius $`T`$, divided by $`(2\pi)^{D/2}`$, is $`O_B(R^{-B})`$. Up to radius $`1/\delta`$ use $`e^{-c'\|s\|^2}`$, paying at most $`\exp(O(D)-c'T^2/2)`$. Beyond that radius put $`u=\delta\|s\|\ge1`$. The inequality

```math
1+cu^2\ge(1+c)u^{2c/(1+c)}
```

follows by convexity of the log of the left side in $`\log u`$. Radial integration therefore costs at most $`\exp(O(D\log R)-c''/\delta^2)`$, since the exponent of power decay dominates $`D`$. The bounds on $`\delta`$ above justify both estimates.

The tilted law now has an integrable characteristic function. Undoing the tilt at the point $`x`$ gives the density

```math
p(x)=\frac{e^{-\|x\|^2}}{(2\pi)^D}\int e^{-is\cdot x}M(x+is)\,ds.
```

On the inner ball the oscillating phase cancels exactly in the quadratic exponential. The integral error relative to the Gaussian density $`\phi_D(x)`$ is $`O(\delta^2 T^4)`$ plus a superpolynomial tail. For the outer ball the same relative tail bound follows from $`e^{-\|x\|^2/2} M(x)=1+o(1)`$. Thus on $`\|x\|\le T`$ the density ratio is $`1+O(\delta^2 T^4)+O_B(R^{-B})`$ with no exponential prefactor in $`D`$. A fixed half-net of the sphere and Hoeffding's inequality in each direction give probability at most $`\exp(O(D)-cT^2)`$ outside this ball, for both laws. Squaring the square-root difference on the inner ball proves the asserted Hellinger estimate. The absence of the cubic term is important at this step.

## 4. Coupling and uniform errors

Distinct blocks are independent. Squared Hellinger distance of product laws is at most the sum of the individual squared distances, by multiplying the affinities. Up to a polylogarithmic factor that sum is bounded by

```math
\sum_{\max(j,k)\ge R/8}\frac{1}{(1+j)^2(1+k)^2}=O(1/R)
```

plus a negligible error. Total variation tends to zero by Cauchy–Schwarz. Maximally couple the arrays of projected coefficients and then sample the original coefficient vectors conditionally. Thus the projections agree simultaneously with probability $`1-o(1)`$, even though the unprojected arrays need not be close.

For completeness, discarding the other terms costs arbitrarily little uniformly. Indices beyond block $`J`$ have a Gaussian tail in $`\sqrt m-2R`$ by the peak estimate. The sum over all indices of $`\sup_{x\in[0,2R]}b_m(x)`$ is $`O(R^2)`$ and the sum beyond $`J`$ is exponentially small in $`R^2`$. With both block indices below $`R/8`$ at least one factor on $`W_R`$ is exponentially small. Multiplying these bounds by the uniformly bounded expected absolute coefficients proves the corresponding expected supremum estimates for both series by the triangle inequality.

For the retained blocks the norm of the residual kernel in each tensor block is $`O_B(R^{-B})`$ by the one-dimensional estimates and contractivity. There are $`O(R^2)`$ blocks and the expected Euclidean coefficient norm in each is $`O(R)`$ for either law. Taking $`B>A+5`$ and applying Markov's inequality proves the claimed coupling.

## 5. Transferring the crossing

Use the horizontal corridor $`[0,2R]\times[R/4,3R/4]`$ and the vertical corridor $`[R/2,3R/2]\times[0,R]`$. They are both contained in $`W_R`$. By Beffara and Gayet, Theorem 1.1, the Gaussian field has a positive horizontal crossing of the first corridor with probability uniformly bounded below. One may use a smooth quad inside the corridor with straight subarcs on its two ends and rounded corners. By the same theorem and sign symmetry there is a negative vertical crossing of the second corridor with probability uniformly bounded below.

Both conclusions persist with thresholds $`+2R^{-6}`$ and $`-2R^{-6}`$ respectively. Indeed shift every Gaussian coefficient with both indices at most $`\lceil 9R^2\rceil`$ by $`4R^{-6}`$ in the desired direction. This changes the law in total variation by $`O(R^{-4})`$ by the norm of the Gaussian mean shift. The signed change in the field has magnitude at least $`2R^{-6}`$ throughout the square because the coefficients of the kernel are nonnegative and each truncated one-dimensional sum is at least its Euclidean norm, which is $`1-o(1)`$ uniformly by the Poisson tail. Thus a zero-threshold crossing yields a strict margin under the shifted law.

Apply the coupling with $`A=6`$. The positive horizontal crossing implies the event in the question. The negative vertical crossing excludes it by planar intersection of paths joining opposite sides. These two separate lower estimates prove the required $`c\le\Pr(C_R)\le1-c`$ for some $`c>0`$ and all sufficiently large $`R`$.

## Context and sources

Question 6.6 of arXiv 2207.13448 asks about non-Gaussian universality. The Gaussian quad theorem is due to Beffara and Gayet. My contribution is the projection and tilted-density comparison for independent uniform coefficients, including the error sum at the axes, and its application to this particular crossing event.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2969) · [arXiv 2207.13448](https://arxiv.org/abs/2207.13448) · [arXiv 1605.08605](https://arxiv.org/abs/1605.08605)
