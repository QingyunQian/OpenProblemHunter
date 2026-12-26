# When can a short chiral pulse violate the soft prediction?

There are two distinct issues with extracting a number from the proposed two-point feature. In pure gravitational Chern–Simons (CS) theory with a smooth, positive-kinetic pulse covering the indicated band, the large kick is impossible. In the larger class allowed in the question I give a construction that has the kick, and compute **all** its helicity components. Equations (8)–(10) below give the shape, its enhanced squeezed term and its true soft limit. They are tree-level results at leading order in slow roll and pulse duration. I use a Bunch–Davies state in the initial free theory. As usual the interacting vacuum uses the tilted early-time contour.

![Soft and active regimes](shape.svg)

Measure all comoving times and distances in units of $`T=|\tau_1|`$, so a momentum argument $`x`$ means physical comoving label times $`T`$. Set $`\tau_1=-1`$, $`a=-1/(H\tau)`$, $`\delta=\Delta\tau/T`$ and $`b=b_0`$. Fourier correlators below use dimensionless spatial coordinates and a prime removes $`(2\pi)^3\delta^3(\sum{\bf p})`$. Restore $`T^3`$ in $`P`$ and $`T^6`$ in $`B'`$ for dimensional Fourier coordinates. Slow-roll corrections and a UV completion above the EFT cutoff are outside the claim.

## 1. A uniform obstruction in CS

In [Tasinato, (2.2)–(2.3)](https://arxiv.org/abs/2604.26513) write $`Z=1-\lambda x\gamma`$, with $`\gamma`$ also in units $`T`$. Returning from $`u`$ to the metric perturbation gives


```math
(a^2 Z h')'=-x^2a^2 Z h . \tag{1}
```


Positivity for **both** helicities up to at least $`x=1`$ implies $`|\gamma|\le1`$. Fix any $`c<1`$. On $`0<x\le c`$ and $`0<\delta<1/2`$, set $`Y=(h,Zh'/(x^2\tau^2))`$. Then


```math
Y'=\begin{pmatrix}0&x^2\tau^2/Z\\ -Z/\tau^2&0\end{pmatrix}Y .
```


The initial positive-frequency solution in units of its late vacuum amplitude is $`g_x=(1+ix\tau)e^{-ix\tau}`$. Initial data for $`Y`$ are bounded. The matrix norm is bounded in terms of $`c`$ alone. The two off-diagonal differences from vacuum are $`O_c(x^3),O(x)`$. The integral equation first gives $`\Delta Y=O_c(\delta x)`$ by variation of constants, then its top row gives $`\Delta h=O_c(\delta x^3)`$. At exit, $`\Delta h'=O_c(\delta x^3)`$ since $`Z=1`$. Propagation to zero multiplies $`h,h'`$ by the bounded numbers $`\sin(x\tau)/(x\tau)`$ and $`\Im g_x(\tau)/(x^3\tau^2)`$ at exit. Thus the late amplitude differs from unity by $`O_c(\delta x^3)`$, uniformly even for arbitrarily rapid internal variation.

This rules out the required large enhancement, for example at $`x=1/2`$. A large second derivative at the start cannot act as an independent integrated impulse in (1). For a smooth compact pulse even the starting second derivative is zero. The uniform argument also handles one-sided nonzero curvature. It does not cover tuning $`Z`$ arbitrarily small **at** the cutoff, which cannot enhance the whole requested band. This is why simply inserting the large-amplification modes (2.29)–(2.30) of the source into a CS interaction Hamiltonian would not solve the stated problem.

## 2. An explicit alternative

Here is a spatially covariant, single-clock EFT. Its purpose is to furnish a calculable existence example. It uses tuned high spatial derivatives. I keep the kinetic normalization (2.3) of the source and deliberately change its gradient term. If (2.2) is imposed as well, the obstruction in Section 1 applies to **every** such alternative. I make no claim of radiative naturalness or relativistic UV completion. Let $`g=e^h`$ be the rescaled spatial metric in the tensor sector, with $`h`$ transverse traceless. Write $`R_{ij},R_{\rm sc},D`$ for its spatial Ricci tensor, scalar and connection, respectively, and


```math
({\cal C}X)_{ij}={\rm sym}_{ij}
 \frac{g_{ia}\epsilon^{a\ell m}}{\sqrt{\det g}}D_\ell X_{mj}.
```


Here $`\epsilon^{123}=1`$ is the symbol, sym denotes the average, and spatial contractions use $`g^{-1}`$. Curl is self-adjoint by parts. Put $`A=M_{\rm Pl}^2/4`$. Through cubic order the pure tensor action is


```math
\frac A2\int d\tau d^3y\,a^2
 \left[\langle g',g'\rangle+4R_{\rm sc}
 -\gamma\langle g',{\cal C}g'\rangle
 +4\langle R,{\cal K}_\tau({\cal C})R\rangle\right]. \tag{2}
```


More precisely, start with Einstein gravity and a canonical slow-roll scalar. In uniform-clock slicing use the last two terms as written with $`g=g_{\rm spatial}/a^2`$, measure additionally multiplied by $`(N_{\rm lapse}/a)\sqrt{\det g}`$, and replace $`g'`$ by $`2K^{\rm TF}_{ij}/a`$ (covariant extrinsic curvature of the physical slice with trace removed). Background functions are prescribed functions of clock time. The new terms have no background or tadpole. Linear lapse and shift responses to TT are zero, so integrating out constraints does not change (2) through cubic order. There is no new time derivative of lapse or shift or extra time pole. Spatial curls kill the linear scalar tensors, including the intrinsic Ricci scalar-sector tensor, and $`\mathcal K(0)=0`$. Thus scalar quadratic dynamics are unchanged. Vectors remain constrained with nonsingular shear coefficient (curl eigenvalues $`\pm x/2`$). Tensor kinetic positivity is checked below. This is the ghost-free condition here. A transient negative potential for one helicity is intentional.

Let $`L=16/\delta^2`$ be the comoving cutoff and $`\rho(u)`$ the unit-integral bump proportional to $`\exp[-1/(u(1-u))]`$ for $`0<u<1`$, zero otherwise. Define


```math
\gamma=\frac{b}{\delta L^2}\rho((1+\tau)/\delta),\qquad
 {\cal K}_\tau(z)= L^2\gamma f_\delta(z)+{\cal K}^{\rm hi}_\tau(z),
 \qquad f_\delta(z)=F_\delta(z)/z^3.
```


I specify the optional high-frequency term in [UV band](uv.md). Use it for a pointwise high-frequency plateau. It vanishes faster than any power on all fixed external legs and in their cubic vertices as $`\delta\to0`$. Without it the plateau is a bin average. The main filter is


```math
F_\delta(z)=[1-(1-z^2/L^2)^N]^2
 [c+(1-c)(1-(z/L)^{12})^M]\,(1-(z/L)^4)^J,
```


where $`c=1/\sqrt2`$, $`N=\lceil b^2 L^2\rceil`$, $`M=\lceil(L/4)^{12}\rceil`$, $`U=\delta^{-1/3}`$ and $`J=\lceil(L/U)^4\rceil`$. The quotient is an **odd polynomial** starting at order $`z`$. There are no spatial inverse derivatives. For fixed momentum, with convergence also of derivatives, its numerator tends to


```math
F(x)=(1-e^{-b^2x^2})^2[c+(1-c)e^{-(x/4)^{12}}]. \tag{3}
```


The quadratic bracket for helicity $`\lambda=\pm1`$ is


```math
(1-\lambda x\gamma)|h'|^2-
 (x^2-\lambda x L^2\gamma F_\delta-x^4{\cal K}^{\rm hi}_\tau(\lambda x))|h|^2 .
```


Indeed $`R^{(1)}=x^2 h/2`$ and $`\mathcal C_0 h=\lambda x h`$. The normalization is exactly that in the question, up to the constant from $`A`$. We have $`x|\gamma|\le b\delta\max\rho/16<1`$ for sufficiently small $`\delta`$. The dimensionless integrated strength in this action is $`\int L^2\gamma\,d\tau=b`$. This replaces the formal initial-curvature prescription in the source. It is the spatial term driven by the pulse that produces the large velocity kick. The last filter suppresses the main kick well before $`L`$, so even the exponent estimated from its transient negative frequency squared is at most of order $`\sqrt{b\delta U}`$ (use $`xF_\delta\le x e^{-(x/U)^4}`$). For nonzero small slow roll (so the clock is regular) and any fixed finite $`b,\delta`$ one can take $`H/M_{\rm Pl}`$ sufficiently small to suppress interactions and backreaction, including at the regulator. This is a tree-level limit at fixed regulator before the short-duration asymptotics. It does not assert a uniform strong-coupling scale at fixed $`H/M_{\rm Pl}`$ as $`L`$ tends to infinity.

## 3. Modes

First take $`\delta\to0`$ at fixed $`x,b`$. In the variable $`(\tau+1)/\delta`$ the off-diagonal map from the momentum $`Z h'/\tau^2`$ to $`h`$ is $`O(\delta)`$ and the reverse coefficient has bounded integral. Thus $`h`$ is continuous and $`h'`$ jumps by $`\lambda bx F(x)h`$. The error is $`O_{x,b}(\delta)`$ by the integral equation. This really excites the second solution. For example with $`x\ll1`$ the velocity impulse gives an additional $`\lambda bx F(x)g_x(-1)(1+\tau^3)/3`$ at leading order after the pulse.

Use $`G_x=g_x(-1)=(1-ix)e^{ix}`$, $`j(x)=j_1(x)=(\sin x-x\cos x)/x^2`$, $`m=\lambda bF(x)`$. The unit-amplitude solution $`u_x`$ is $`g_x`$ until $`-1`$ and $`\alpha g_x+\beta\bar g_x`$ afterward. From $`g_x \bar g'_x-g'_x\bar g_x=2ix^3\tau^2`$,


```math
\alpha=1+\frac{im(1+x^2)}{2x^2},\qquad
 \beta=-\frac{imG_x^2}{2x^2},\qquad
 D_x=u_x(0)=1+m j(x) G_x . \tag{4}
```


Use helicity tensors of norm one. For the free initial normalization $`P_0(x)=H^2/(2Ax^3)`$ the final power and unpolarized gain are


```math
P_\lambda(x)=P_0(x)|D_x|^2,\qquad
 \Pi(x)=1+b^2 F(x)^2(1+x^2)j(x)^2. \tag{5}
```


On $`3/b\le x\le1`$, $`1-F<0.00025`$. The gain is increasing there. For instance $`j(x)=\int_0^1 t\sin(xt)\,dt`$ gives $`x j'/j\ge\cos(1)`$, while the decreasing factor in (3) has logarithmic slope of magnitude below $`10^{-6}`$ on the band.

Setting $`F=1`$ in (4)–(5) gives exactly the source's (2.29)–(2.31). One must distinguish the UV limits. That formal impulse spectrum has gain $`1+b^2\cos^2 x+O_b(1/x)`$ at large $`x`$, so the value $`1+b^2/4`$ quoted from (2.25) cannot be its pointwise high-$`x`$ limit. Our (3) gives $`1+b^2/4`$ on averaging many periods for $`1\ll x\ll U`$ in the impulse regime. For a literal, phase-resolved $`1+b^2/4+o(1)`$ on a separate range of parametrically short wavelengths below the cutoff, use the high-band piece of (2). Neither computation assumes an exactly flat power for every $`x`$ above the first rise.

## 4. All vertices

Choose the plane of the triangle to be $`xy`$, $`\mathbf z`$ its unit normal and


```math
e_a=\tfrac12(\mathbf z\times\hat{\mathbf p}_a+i\lambda_a\mathbf z)^{\otimes2},
 \qquad x_a=|\mathbf p_a|,\quad r_a=\lambda_a x_a.
```


Thus $`e(-\mathbf p)=\bar e(\mathbf p)`$. Use the coefficient of three distinct plane waves $`e_a`$ in the bracket of (2), summing the six ordered assignments. Colons below are bilinear. Reflection through the plane together with conjugation gives real scalar vertices (one curl or odd curl polynomial has both the derivative and the orientation sign). This also makes simultaneous reversal of momenta at contractions harmless.

For Einstein gravity $`g'`$ has no cubic contribution to the contracted kinetic term after the metric factors are included. Expanding the spatial curvature up to spatial divergences, equivalently using [Maldacena's tensor vertex](https://arxiv.org/abs/astro-ph/0210603), gives $`2(h_{ik}h_{jl}-h_{ij}h_{kl}/2)\partial_k\partial_l h_{ij}`$. Hence


```math
V=\sum_{a,j,c}
 [(e_a:e_c)\mathbf p_c^T e_j\mathbf p_c
 -2(e_a\mathbf p_c)^T e_c(e_j\mathbf p_c)] . \tag{6}
```


Write $`R_a=x_a^2 e_a/2`$, $`R_{aj}`$ for the **ordered** quadratic Ricci term and $`C_j`$ for variation of curl in $`e_j`$. For $`f(z)=F(z)/z^3`$ and $`f_{ac}^{[1]}=(f(r_a)-f(r_c))/(r_a-r_c)`$ (use the derivative on the diagonal), the sharp parity vertex, stripping $`b`$, is


```math
\begin{aligned}
 O=4\sum_{a,j,c}\big[&
 f(r_c) R_{aj}:R_c+ f(r_a) R_a:R_{jc}\\
 &-f(r_c)R_a:\{e_j,R_c\}
 + f^{[1]}_{ac} R_a:C_j R_c\big]. \tag{7}
 \end{aligned}
```


The braces denote the anticommutator. These terms vary the two Ricci tensors, both inverse metrics, and **the operator itself**. For a monomial of degree $`n`$, varying the operator gives the sum of $`r_a^i r_c^{n-1-i}`$ for $`0\le i<n`$ between the two flat-space eigenvectors, which proves the divided-difference rule including degeneracies.

For explicit components let $`\Gamma(p,E)^m_{il}=i(p_i E_{ml}+p_l E_{mi}-p_m E_{il})/2`$, $`\Gamma_a=\Gamma(\mathbf p_a,e_a)`$ and $`P=\mathbf p_a+\mathbf p_j`$. The following ordered formulas are understood within the permutation sum.


```math
R_{aj,il}=i P_m[\Gamma(P,e_a e_j/2)^m_{il}
 - e_a^{mn}\Gamma_j^n{}_{il}]
 -\Gamma_a^m{}_{id}\Gamma_j^d{}_{lm},
```



```math
(C_j X_c)_{il}={\rm sym}_{il}\big[
 (e_j)_{ia}\epsilon^{adm} i(p_c)_d (X_c)_{ml}
 -\epsilon^{idm}\Gamma_j^a{}_{dl}(X_c)_{ma}\big] .
```


Here $`\det g=1`$ eliminates the trace connection and the volume variation. In the kinetic curl term both occurrences of $`\{h,h'\}/2`$ cancel the two inverse metric variations after integration by parts. Its remaining cubic is $`-\gamma h':(\delta\mathcal C) h'`$. This integrates to zero in the short limit since $`h'`$ stays bounded at fixed $`x,b`$ and $`\int\gamma=b/L^2`$. It is included in the finite-duration check. In contrast (7) survives, since $`L^2\gamma`$ has finite area.

## 5. The bispectrum as a function of soft momentum

Take $`\mathbf p_0=\mathbf q`$, $`\mathbf p_1=\mathbf k-\mathbf q/2`$ and $`\mathbf p_2=-\mathbf k-\mathbf q/2`$, $`\hat{\mathbf q}\cdot\hat{\mathbf k}=\mu`$. Use $`D_a,G_a,u_a`$ at the three legs, $`W_a=D_a\bar G_a`$. In the following expression the normalization is **helicity resolved**. No average over the long mode is taken.


```math
\boxed{\displaystyle
 \frac{B'_{\lambda_0\lambda_1\lambda_2}}{P_{\lambda_0}(q)P_{\lambda_1}(x_1)}
 =
 -\frac{ V\,\Im[(\prod_a D_a) I]+b O\,\Im\prod_a W_a}
 {2 x_2^3 |D_0 D_1|^2}}
 \ ,\qquad
 I={\rm FP}\int_{-\infty(1-i0)}^0
 \frac{\prod_a\bar u_a(\tau)}{\tau^2}\,d\tau . \tag{8}
```


This follows by the first commutator in the in-in expansion. At cubic order the interaction Hamiltonian is minus the interaction Lagrangian with the quadratic velocities. The expectation with the three late legs to the left gives $`-2\Im`$ times the Lagrangian contraction integral. Its coefficient $`A/(2H^2)`$ times the remaining vacuum power gives $`1/(4x_2^3)`$ before that factor. The divergent upper-end term is proportional to $`\prod\bar D_a`$, real after multiplying by $`\prod D_a`$, so FP just discards it.

There are only nine elementary terms. Before the pulse use frequencies $`w_a=x_a`$ and weight 1. After it choose each $`w_a=x_a,-x_a`$ with respective factors $`\bar\alpha_a,\bar\beta_a`$, multiplying the choices. Put $`\zeta=i\sum w_a`$, $`E=\sum_{i<j} w_i w_j`$ and $`Q=\prod w_a`$. Evaluate at the bounds $`(-\infty,-1)`$ or $`(-1,0)`$ the primitive


```math
e^{\zeta\tau}\left[-1/\tau-E/\zeta+iQ(\tau/\zeta-1/\zeta^2)\right].
```


Take differences by continuity at zero total frequency. For better conditioning in the late integral, write $`D_a\bar u_a=Y_a-i\tau^2 J_a`$, $`J_a=x_a^2 j(-x_a\tau)`$, which follows from $`|\alpha|^2-|\beta|^2=1`$. Then the imaginary integrand with the external factors is $`\tau^4 J_0 J_1 J_2-\sum_{\rm cyc}J_aY_jY_c`$. This is the representation used in `complete` in [check.py](check.py).

Equation (8) includes the full dependence on $`q=-q_{\rm com}\tau_{1,\rm dim}`$, even at the band edges. If both hard legs have $`x_i\lesssim1`$, only the lower part of the specified interval can be parametrically squeezed. There is no squeezed triangle with $`q\simeq1`$ and $`x_i\le1`$. The formula also works there as a finite-triangle result.

## 6. The active squeezed regime

An informative asymptotic fixes $`k\in(0,1]`$, lets $`b\to\infty`$ with $`y=bq\gtrsim3`$ fixed, and stays away from $`1+\lambda_0 y F(q)/3=0`$. For **equal** hard helicities $`h`$ I obtain


```math
\frac{B'}{P_{\lambda_0}P_h}
 =\frac{\lambda_0 h\,(1-\mu^2) k}{2q}
 \frac{F(q)}{F(k)[1+\lambda_0 bq F(q)/3]}+O(1).
 \tag{9}
```


There is no term of this order for opposite hard helicities. In particular the tensor tilt alone would miss the enhanced response. The filter dependence in (9) also illustrates why one cannot extrapolate a cubic prediction from the two-point gain alone.

Here are details of the singular coefficient. Write $`S=e_0`$, $`\mathbf n=\hat{\mathbf k}`$, $`B,C`$ for the limiting hard tensors and $`d=B:C=\delta_{\lambda_1\lambda_2}`$. Then $`S_{nn}=(1-\mu^2)/2`$ and $`\{B,C\}=d(1-\mathbf n\mathbf n^T)`$. Extract the $`f(r_0)`$ terms in (7), since $`q^2 f(r_0)=\lambda_0 F(q)/q`$. In the remaining factors take the soft momentum to zero. The summed quadratic Ricci tensor from $`B,C`$ is

```math
R_{BC}+R_{CB}=\tfrac12 k^2(\{B,C\}-d\,\mathbf n\mathbf n^T).
```

Thus in units $`q^2 f(r_0) k^2 d S_{nn}`$ the two Ricci variations give $`-4`$, and the inverse metrics give $`+2`$.

For the remaining term each soft-hard divided difference has leading part $`-f(r_0)/r_C`$ for hard leg $`C`$. Contracting the connection above gives

```math
C:C_B S=-r_C d S_{nn}/4,\qquad
 S:C_B C-C:C_B S=r_C S:\{B,C\} .
```

In this display $`C_B`$ means the variation of curl in $`B`$. For the first identity the term with the derivative on $`S`$ vanishes. Contract the remaining connection with $`C`$ using its transverse traceless property and the helicity eigenvalue. The second identity also follows by varying self-adjointness. The two orders and the interchange of the hard legs therefore add $`+3`$ in the same units. The whole leading term is

```math
O=\lambda_0 F(q) k^2 d S_{nn}/q+O(1).
```


Now $`W_0=1+\lambda_0 y F(q)/3+O(q^2)`$ with imaginary part $`-q^2j(q)`$. For equal hard helicities $`\Im(W_1 W_2)/|D_1|^2=-2 k^2/(h b F(k))+O(b^{-2})`$, directly from (4). The pre-pulse ratio is bounded. In the post-pulse formula $`Y_{\rm hard}=O(b^2)`$, $`Y_0=O(1)`$, $`J_0=O(q^3)`$, so after normalization the post-pulse ratio is $`O(1+b^2q^3)`$. This proves (9). For opposite helicities the same bounds and $`O=O(1)`$ suffice. At the destructive dip of the negative long helicity use (8) itself. Its normalizing power can be extremely small but cannot vanish, by the Wronskian. The figure uses $`P_0(q)`$ on the right to avoid exaggerating this dip.

## 7. The adiabatic limit

For $`q\to0`$ at fixed $`b`$, $`F(q)\sim b^4 q^4`$ and $`D_0\to1`$. The soft wave in the interaction region becomes constant. The early integral has positive total frequency bounded away from zero, so this substitution also holds in (8) on its tilted contour. The previously singular piece of the vertex is now $`O_k(b^4 q^3)`$. The answer is


```math
\lim_{q\to0}\frac{B'}{P_{\lambda_0}(q) P_{\lambda_1}(x_1)}
 =\frac{(1-\mu^2)d}{4}\left(3-\frac{d\log|D_{k,\lambda_1}|^2}{d\log k}\right).
 \tag{10}
```


To see all contact terms, an infinitesimal constant metric perturbation $`S`$ is removed by the shear $`\mathbf y\mapsto e^{S/2}\mathbf y`$, taking the hard wave number to $`k(1-S_{nn}/2)`$. It has unit determinant. The exponential definition of $`h`$ removes the mixed order in $`\log(e^{S/2}e^h e^{S/2})`$. The induced variation of transverse polarization is longitudinal or a rotation of basis with phases cancelling in the diagonal two-point function. Equivalently one can evaluate (6)–(7) with constant $`S`$. They reduce to $`2k^2 S_{nn}d`$ and $`-\lambda_1 k(F+k F') S_{nn}d`$, twice the shear variations of the quadratic coefficients $`-k^2`$ and $`\lambda_1 k F(k)`$. A quadratic variation in the in-in integral differentiates the hard power with respect to this constant shear, including the initial vacuum selected by the contour. Thus the answer is $`-d S_{nn}\partial_{\log k}\log P_{\lambda_1}/2`$. This is the tensor consistency relation for the stated conventions.

The parity vertex by itself generally gives a nonzero term even here. For example its limit from (8) is

```math
\frac{b\lambda_1 (F+kF')S_{nn}d}{2k^2 |D_k|^2}
 \Im[(D_k\bar G_k)^2].
```

It is needed for (10). There is **no additional violation** in the strict soft limit. The recovery is not uniform in large $`b`$. For example with $`q=c_* b^{-4/3}`$, $`c_*>0`$ fixed and equal hard helicities, the difference from (10) tends to $`\lambda_0 h S_{nn} k c_*^3/F_\infty(k)`$, where $`F_\infty(k)=\lim_{b\to\infty}F(k)`$. Indeed the $`q^2 f(r_0)`$ term now has a finite limit. The other terms of (7) converge to their constant-shear values since the hard arguments stay away from zero. In (8) the change in $`D_0`$ vanishes, the real soft post factor tends uniformly to one and $`b^2 q^3\to0`$. Hard factors divided by $`b`$ have bounded derivatives in $`k`$ on a neighborhood of the chosen hard leg. These estimates leave precisely this extra term. A small ratio $`bq/3`$ alone need not give an accurate finite-$`b`$ approximation.

## 8. Reproduction and scope

[The transcript](output.txt) includes $`b=100`$, $`k=0.75`$, $`\mu=0.25`$. At $`q=0.05`$ the $`+++`$ and $`-++`$ ratios are 3.21023 and 8.19592. Both approach 0.138684 in the strict soft limit. At $`q=0.03`$ the negative soft power is close to its minimum, so rounding (4) can badly distort ratios. Use the unnormalized result or the right-hand plot there. Rebuild with `python3 -IB figure.py`.

The code evaluates both the signed-frequency primitive and an independent retarded quadrature, tests (9), checks (10) at 72 settings, and resolves a smooth pulse at four decreasing widths in four helicity channels. The last calculation evolves $`h,Zh'/\tau^2`$ and the complex cubic integral together, then uses the exit data for the free tail. It uses (2) without the optional high-band term, whose fixed-leg correction is beyond all orders. At $`\delta=5\times10^{-6}`$ the largest absolute ratio difference in these four tests is below $`2\times10^{-5}`$. The check of the UV phase sum uses the ideal impulses. The analytic finite-width estimate is in [uv.md](uv.md).

The non-attractor backgrounds of [Özsoy et al.](https://arxiv.org/abs/1902.04976) motivate testing a growing long mode. Their bispectrum cannot simply be carried over to a compact feature with a preceding attractor. More generally even agreement on all quadratic kernels would leave freedom, e.g. to add a clock-dependent $`R_i{}^j R_j{}^k(\mathcal C R)_k{}^i`$ on the slices. It starts at cubic order and changes finite triangles. The conclusions (8)–(10) are a prediction for the action specified here. The no-go for (1) is independent of that choice.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
