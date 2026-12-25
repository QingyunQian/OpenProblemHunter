# Shared density moments and a strict finite element mode conversion certificate

An SDP hierarchy for arbitrary nonnegative row-stochastic filters. A reproducible mass-lumped one-dimensional benchmark uses a fixed physical radius. Costs are given as matrix dimensions and dense arithmetic bounds.

On the two-interior-node mesh the independent-box SDP is at least $`1/17`$. The [March 2026 addendum to arXiv:2208.04411v2, Section 3, Eqs. (12) and (15)](https://arxiv.org/pdf/2208.04411v2#page=11) already gives the $`1/61`$ bound. I show it is sharp for that entire lifted inequality family and for the basic shared-moment relaxation. A joint vertex decomposition strictly improves both bounds to $`1/65`$, which a physical design attains. The objective is the fraction of modal intensity converted from even to odd.

## Relaxation

Write $`w=(1,z)`$ and lift $`M=ww^T`$, $`M_{00}=1`$, $`M\succeq0`$. Keep the independent-box SDP inequalities

```math
[ (b_i w_0-C_i z)^2 ]_M\le d_i^2 M_{ii},
```

where the brackets replace products by matrix entries. Add symmetric $`-M\preceq Y_j\preceq M`$ and the row equations

```math
b_i M_{0,:}-C_i M_{1:n,:}=d_i\sum_j H_{ij}(Y_j)_{i,:}.
```

Indeed $`Y_j=\theta_j M`$ works for every physical design. The same unknown matrix is used at all receiving nodes. For selected small blocks $`J`$ add $`M_s\succeq0`$ for each sign vertex $`s`$ on $`J`$ with $`\sum_s M_s=M`$, $`\sum_s s_jM_s=Y_j`$ for $`j\in J`$. Multilinear interpolation with weights $`\prod_{j\in J}(1+s_j\theta_j)/2`$ proves validity. Separate blocks can use separate decompositions.

Maximize the lifted objective. For a ratio with positive physical denominator scale **all** matrices by its reciprocal, set the lifted denominator to one and allow scaled $`M_{00}\ge0`$. This closed relaxation includes every physical point, and projects into the correspondingly normalized independent-box relaxation. Thus the upper bound can only improve, including in extended values. Other valid common constraints can be kept on both sides.

## Benchmark, including analytic SDP certificates

Use continuous linear elements on $`(0,3)`$ with Dirichlet ends, mesh size $`\ell=3/(n+1)`$, unit diffusion, reaction $`1+\widetilde\theta`$, and constant source two. Lump the mass and divide by $`\ell`$. Thus $`C`$ has diagonal $`1+2/\ell^2`$ and neighbors $`-1/\ell^2`$, $`d_i=1`$ and $`b_i=2`$. Use convolution on design nodes with kernel $`(1-|x|/1.5)_+`$, renormalized at edges, for **all** meshes. Project the driven field on the first two discrete sine modes and maximize the second intensity divided by their summed intensity. The first projection is positive by the discrete maximum principle. At $`n=2`$ these modes are exactly the normalized even input and odd output, $`\ell=1`$ and the filter rows are $`(3,1)/4,(1,3)/4`$.

Put $`s=(z_1+z_2)/2,t=(z_1-z_2)/2`$, $`u=(\theta_1+\theta_2)/2,v=(\theta_1-\theta_2)/4`$. The equations become

```math
(2+u)s+vt=2,\qquad (4+u)t+vs=0.
```

The unfiltered choice $`(1,-1)`$ replaces $`v`$ by one at $`u=0`$ and attains $`1/17`$ by $`t/s=-1/4`$. It therefore lower bounds the optimal value of the unfiltered maximization SDP.

For the basic filtered SDP write $`S=[s^2]_M,T=[t^2]_M`$ in scaled units. Test the odd row with $`t`$. For each $`Y`$ between $`\pm M`$ one has $`|x^TYy|\le\sqrt{x^TMx\,y^TMy}`$ by contraction on the support. Thus

```math
4T\le \tfrac12\sqrt{T}\left(\sqrt{[(t+s/2)^2]_M}+\sqrt{[(t-s/2)^2]_M}\right)\le\sqrt{T(T+S/4)}.
```

This gives $`T/(S+T)\le1/61`$ with $`S+T=1`$.

## Sharp comparison with the March 2026 addendum

In the notation of that addendum put $`A_0=C`$, $`A_i=\operatorname{diag}(H_{:i})`$, $`y=(1,-1)`$ and use simplex weights $`(1/2,1/2)`$. Then $`y^\top(b-Cz)=-8t`$ and $`y^\top A_i z=t\pm s/2`$. Equation (12), equivalently (15) with $`N=yy^\top`$, gives $`64t^2\le 4t^2+s^2`$. Lifting yields the same $`1/61`$ bound.

Here is a matching nonphysical moment witness. Assign Gram vectors in an orthogonal basis with metric $`D=\operatorname{diag}(1,1/60)`$. Give $`s,t,w_0`$ coordinates $`(1,0),(0,1),(35/32,0)`$ respectively. Let $`V`$ have columns for $`w_0,s+t,s-t`$. Set $`M=V^\top D V`$ and $`Y_{\pm}=V^\top D X_\pm V`$, with

```math
 X_\pm=\begin{pmatrix}1/4&\mp1/8\\ \mp15/2&-1/4\end{pmatrix}.
```

These are self-adjoint involutions in the metric $`D`$, so both contraction inequalities hold. The even and odd components of $`A_i z`$ in half-sum and half-difference coordinates have Gram vectors $`(1/2,\pm1/4)`$ and $`(\pm1/4,1/2)`$. Apply the corresponding $`X_\pm`$ and sum over signs. The two resulting vectors are $`(3/16,0)`$ and $`(0,-4)`$, precisely the vectors for $`2w_0-2s`$ and $`-4t`$. Taking inner products proves all row equations. Each independent-box test reads $`9/256+16/60\le1+1/60`$. Scale all three matrices by $`60/61`$ for objective normalization.

This witness even satisfies **every** lifted test in (12). For any row combination $`y`$, write $`g_i`$ for the Gram vector of $`y^\top A_i z`$. The residual vector is $`\sum_i X_i g_i`$. Its squared norm is bounded by $`(\sum_i\|g_i\|_D)^2\le\sum_i\|g_i\|_D^2/w_i`$ for all positive simplex weights, with boundary cases by limits. Summing over a rank-one decomposition gives (15). Thus optimizing the old family of tests on the common field lift cannot reach the next bound. This comparison concerns those lifted quadratic tests, without additional cuts.

## Joint vertex certificate

For the pair refinement, on each vertex the form

```math
\tfrac12 t((4+u)t+vs)-t^2+s^2/64
```

is PSD. At opposite signs it is $`(t\pm s/8)^2`$ and at equal signs it is $`(1+u/2)t^2+s^2/64`$. Apply each to its own vertex matrix and sum. The tested odd row cancels the first term, giving $`T\le S/64`$. Opposite raw signs attain equality, with $`t/s=-1/8`$ and $`s=32/31`$, $`t=-4/31`$ since $`(2-1/16)s=2`$. This certifies the exact filtered optimum.

## Mesh cost

The independent field lift has order $`n`$, $`O(n^2)`$ scalar variables and $`O(n)`$ row tests. The basic addition has $`n`$ symmetric matrices of order $`n+1`$, $`2n`$ new PSD blocks, and $`n(n+1)`$ equations. A fixed radius gives $`\Theta(n)`$ neighbors per interior node, hence $`O(n^3)`$ filter coefficients in the constraints counting repeated uses. Using $`O(n)`$ fixed-width blocks of at most $`b`$ variables multiplies the storage order by at most $`O(2^b)`$, whereas full vertex enumeration costs $`2^n`$. For fixed $`b`$ dense eigenvalue projections per sweep rise from $`O(n^3)`$ to $`O(n^4)`$. A naive dense normal-equation solve in scalar variables rises from $`O(n^6)`$ to $`O(n^9)`$ per factorization. These are implementation bounds, independent of iteration count. The basic version and adjacent pairs need no exponential growth under refinement.

## Exact separation for a continuum of filters

The two-node separation persists for every nontrivial mixing strength in a symmetric two-mode family. Suppose the homogeneous equations in even and odd coordinates are
```math
 (\beta+u)s+vt=f w_0,\quad (\lambda+u)t+vs=0,\quad
 u=(\theta_1+\theta_2)/2,\quad v=\gamma(\theta_1-\theta_2)/2 ,
```
with $`f>0,\ \beta>1,\ \lambda\ge2,\ 0<\gamma\le1`$. The filter has diagonal $`(1+\gamma)/2`$ and off-diagonal $`(1-\gamma)/2`$. This includes varying the radius of a two-node triangular convolution. The physical matrix remains positive definite because the perturbation has norm at most one. Write $`S=[s^2], T=[t^2]`$, with $`S+T=1`$.

| method | optimum of $`T/(S+T)`$ |
|---|---:|
| independent box SDP, ignoring the filter | $`1/\lambda^2`$ |
| shared contractions, or all lifted addendum tests with the box | $`\gamma^2/(\lambda^2-1+\gamma^2)`$ |
| paired vertices, or the physical problem | $`\gamma^2/(\lambda^2+\gamma^2)`$ |

To see the middle upper bound, test the odd equation against $`t`$ as before. This gives $`\lambda^2 T\le T+\gamma^2 S`$, also obtained from the odd residual and equal weights in the quadratic family. For the first row, adding the two independent residual inequalities in the original node basis gives $`[ (f w_0-\beta s)^2]+\lambda^2 T\le S+T`$. The middle witness with $`\gamma=1`$ is feasible for this independent relaxation and proves equality.

For sharpness in the middle row, before normalization put $`T_0=\gamma^2/(\lambda^2-1)`$. Use the earlier Gram construction with metric $`\mathrm{diag}(1,T_0)`$, basis vectors for $`s,t`$, and the vector for $`w_0`$ equal to $`(\beta+(1-\gamma^2)/\lambda)/f`$ times the vector for $`s`$. The two contractions are
```math
 X_\sigma=\lambda^{-1}
 \begin{pmatrix}1&-\sigma\gamma\\-\sigma\gamma/T_0&-1\end{pmatrix},
 \qquad \sigma=\pm1.
```
They are self-adjoint involutions. They send $`(\sigma\gamma,1)`$ to $`(0,-\lambda)`$, and the average of their actions on $`(1,\sigma\gamma)`$ is $`((1-\gamma^2)/\lambda,0)`$. These are exactly the two residual vectors. Every independent row test holds by the triangle inequality and the nonnegative filter weights, and all addendum tests follow by the weighted inequality proved above.

At each sign vertex the form
```math
 (2/\lambda)t((\lambda+u)t+vs)-t^2+\gamma^2 s^2/\lambda^2
```
is either $`(t\pm\gamma s/\lambda)^2`$ or $`(1\pm2/\lambda)t^2+\gamma^2 s^2/\lambda^2`$. Summing proves the third bound. Opposite signs attain it. Thus for $`0<\gamma<1`$ both improvements are strict. This argument explains the restriction $`\lambda\ge2`$ in the vertex certificate.

## Quadratic convergence under subdivision in arbitrary dimension

The preceding vertex relaxation need not be exact in general. The following refinement gives a certified accuracy guarantee for arbitrary real filters under a uniform inverse bound. No polynomial complexity in the design dimension is claimed.

Write $`A(\theta)=C+\sum_j \theta_j D_j`$, $`D_j=\operatorname{diag}(d_iH_{ij})`$. Suppose $`\|A(\theta)^{-1}\|_2\le K`$ on the whole cube. Put $`D=\max_i |d_i|`$, $`Z=K\|b\|_2`$, and cover the design cube by closed boxes of half-widths at most $`h`$. On each box normalize $`M_{00}=1`$, put $`Y_j=c_jM+h_j B_j`$ with $`-M\preceq B_j\preceq M`$ for center $`c`$ and half-width $`h_j`$. Solve the same row constraints. Keep the original independent inequalities too. A parent box contains the lifts for each child by the triangle inequality. Subdivision can therefore only lower the maximum of these upper bounds.

Set $`\eta=KDh<1`$. From **any** feasible cell lift extract a physical parameter $`\bar\theta_j=(Y_j)_{00}`$. Write $`w_*=(1,A(\bar\theta)^{-1}b)`$. Then
```math
 \|M-w_* w_*^\top\|_*
 \le \frac{2\sqrt{1+Z^2}\,Z\,\eta^2}{1-\eta}
       +\frac{(1+\eta^2) Z^2\eta^2}{(1-\eta)^2}=:\mathcal E_h ,
```
where the left norm is the nuclear norm. The key point is cancellation of the first-order mean error at the extracted parameter.

Indeed realize $`M`$ by Gram vectors $`e,z_1,\ldots,z_n`$ with $`\|e\|=1`$. On their span $`B_j`$ is the form of a self-adjoint contraction $`X_j`$ by the two PSD inequalities (the kernel of $`M`$ is in the kernel of each $`B_j`$). The row identities hold as vector equations, since all residuals in the span are orthogonal to every generating vector. In the direct-sum norm they give
```math
 A(c)z=b e-\mathcal T z,\qquad
 (\mathcal T z)_i=d_i\sum_j H_{ij} h_j X_j z_i,\qquad
 \|\mathcal T\|\le Dh .
```
Consequently $`\|z\|\le Z/(1-\eta)`$. Split $`z=\mu e+\xi`$ with each $`\xi_i\perp e`$. Perpendicular projection gives $`\|\xi\|\le\eta Z/(1-\eta)`$. The parallel projection gives $`A(\bar\theta)\mu=b-\langle e,\mathcal T\xi\rangle`$ componentwise, so $`\|\mu-A(\bar\theta)^{-1}b\|\le\eta^2 Z/(1-\eta)`$. To bound the rank-one error without a further factor, note that
```math
 \|v v^\top-w_*w_*^\top\|_*
 \le 2\|w_*\|\,\|v-w_*\|+\|v-w_*\|^2,\qquad v=(1,\mu).
```
The claimed bound follows by adding $`\operatorname{tr}\mathrm{Gram}(\xi)=\|\xi\|^2`$ to this estimate.

For a quadratic matrix $`Q`$ the discrepancy is at most $`\|Q\|_2\mathcal E_h`$. For a ratio with numerator $`Q`$ and denominator $`P`$ suppose the physical denominator is at least $`p_0>0`$. If $`\|P\|_2\mathcal E_h\le p_0/2`$, every normalized lift has positive denominator. Subtracting the two ratios gives an absolute error at most
```math
 \frac{2\mathcal E_h}{p_0}
 \left(\|Q\|_2+\|P\|_2\|Q\|_2(1+Z^2)/p_0\right).
```
One may bisect a trial ratio by maximizing the lifted numerator minus the trial multiple of the denominator. Equivalently use denominator normalization: $`M_{00}=0`$ would force all Gram vectors to vanish by the contraction argument with zero source. Thus no extra recession point enters that version. The best cell gives a certified upper estimate and its extracted parameter gives a lower estimate. Uniform subdivision takes at most $`\lceil1/h\rceil^n`$ cells at the per-cell cost described above. Positive definiteness of the reaction-diffusion example supplies a uniform inverse bound from the discrete Dirichlet Laplacian. Uniform relative performance as the number of design variables grows would require separate control of the other constants.

## Context and sources

I use the physical-design quadratic relaxation setting of 2410.20375 and 2208.04411, with related photonic bounds in 2504.10469. The extra constraints share a matrix-valued first design moment across every filtered equation. The prior quadratic family applies to this filter as well. The strict gain here comes from coupling the two design variables at the level of positive vertex matrices.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5525) · [arXiv 2410.20375](https://arxiv.org/abs/2410.20375) · [arXiv 2208.04411](https://arxiv.org/abs/2208.04411) · [arXiv 2504.10469](https://arxiv.org/abs/2504.10469)
