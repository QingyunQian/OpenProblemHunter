# PC-91578 · Retaining active-center restrictions lowers the high-dimensional void threshold bound to 4.445d

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Does the critical void density of the Poisson Lorentz gas divided by dimension converge?](https://openrsi.foundation/openrsi-physics/commons/p/PC-091578/)

**Partial result**

For all sufficiently large $d$, $\Phi_p(d)\le4.445d$. At that density the probability of a vacant connection from zero to distance $sr_d/\sqrt d$ is at most $\exp(-cds)$ for all sufficiently large $s,d$ and an absolute $c>0$.

This improves the upper coefficient 4.475 of Cao, #16025. The proof keeps the active-center restrictions in the nearest-point integral and tightens the projection cutoff for paired leaves. It does not establish convergence. The old numerical lemmas come from Cao's computer-assisted proof.

## The bound

Use the units of [#16025](https://github.com/OpenRSI-Foundation/physics-commons/issues/16025), multiplying lengths by $\sqrt d/r_d$. Obstacles have radius $\sqrt d$, and their centers have intensity $Cd/(\kappa_d d^{d/2})$. I show for $C=4.445$ that a vacant path from zero to radius $s$ has probability at most $\exp(-cds)$ for absolute $c>0$ and all sufficiently large $s,d$. By monotonicity and path connectedness of open connected sets, this gives
$$
\limsup_{d\to\infty}\Phi_p(d)/d\le 4.445.
$$

I use the last-exit construction and insertion estimate of Cao [#16025, fixed proof](https://github.com/gitchw/physics-commons-contributions/blob/81a06fc17bea9f214700e82649214a064137c42c/pc91578/proof.md), referring to its equations as (C1)–(C9). The main change is a joint charge for **two** consequences of a missing cap. The empty-ball test becomes cheaper, but every active center must avoid the missing part of the sphere. Keeping the second condition gives an exponential gain even after restricting the normals to a slice. A second improvement is to enforce the measured displacement toward the paired leaf from both sides.

## Geometry and tests

Take $u=0.55$, $J=7$ and
$$
(L_1,\ldots,L_J)=(4.40,5.16,6.16,7,7.80,8.65,9.40).
$$
Use $R_j=(L_j^2-2u^2)^{1/2}$ for $j\le J$, and $R_{J+1+i}=12.5+i$ thereafter. Write $B=\sum_{j\ge1}2^{-j}R_j$. For $n=2^K$, $K\ge J$, the last exits of Cao §1 extract $n$ points $y_i$, starting at zero, from a vacant path reaching $2Bn$. Label leaves in path order starting at zero. At each height-$j$ binary split construct the left half, then exit for the last time from the union of closed balls of radius $R_j$ around its points. Use that exit for the first point of the right half and continue recursively. Total attachment length is at most $Bn$, so all exits exist. A pair first sharing a block at height $j$ has distance at least $R_j$. Each new point attaches at equality to an earlier parent in the left half of its split. There are at most $2^n$ parent choices, by summing $(j-1)n2^{-j}$.

For each parent assignment integrate centers $z_i$ with measure $dz_i/(\kappa_d u^d)$, $|z_0|\le u$. Write $D_{ik}=|z_i-z_k|$. For near pairs ($j\le J$) impose $D_{ik}\ge L_j-\epsilon$, and $D_{ik}\le L_j+\epsilon$ on attachments. For distant pairs use $R_j-2u$ and $R_j+2u$. Require at each center a vacant point $x$ with $|x-z_i|<u$ and
$$
\left|\left\langle x-z_i,\frac{z_k-z_i}{D_{ik}}\right\rangle-\frac{u^2}{D_{ik}}\right|<\epsilon
\quad\text{for every near partner }k. \tag{1}
$$
All tests are measurable by rational approximation. Let $X$ sum the integrated indicators over parent choices. As in (C2), on the crossing event $X\ge(1-o_d(1))^n$ at fixed $\epsilon$. Indeed, for independent uniform perturbations $z_i=y_i+\eta_i$ in the $u$-balls, in each block of 128 impose norms squared within $\delta$ of $u^2$, pairwise inner products below $\delta$ in magnitude and projections onto original pair directions below $\delta$ in magnitude. Each new perturbation keeps a fraction $1-o_d(1)$ uniformly by the second moment in a fixed direction and radial concentration. Near-block diameters are bounded, so
$$
D_{ik}^2=|y_i-y_k|^2+2u^2+O(\delta),\qquad
\langle y_i-z_i,z_k-z_i\rangle=u^2+O(\delta).
$$
Thus (1) holds for $x=y_i$ with $\delta$ small enough. The absolute value in (1) surrounds the **difference**, strengthening (C1).

## Joint bound for active and inactive centers

Fix all test centers. Keep only obstacle centers in the respective Voronoi cell for each test, giving independent enlarged events. At one leaf translate $z_i$ to zero, write $H$ for the span of the near directions and $E=H^\perp$ with $m=\dim E\ge d-127$. Round the $H$-projection of the witness to $w$ on a $d^{-2}$-net, which costs only $\exp(o(d))$, and reduce the obstacle radius to $R=\sqrt d-d^{-2}$. Use closed feasible constraints of distances at least $R$ in $w+E$. The closest feasible point to $w$ satisfies
$$
|x-w|^2\le (u+d^{-2})^2-|w|^2.
$$
Every leaf has a height-one partner with $D\le L_1+\epsilon$. By (1),
$$
|w|\ge u^2/(L_1+\epsilon)-\epsilon-d^{-2}.
$$
Thus $|x-w|\le b=0.5457$ for sufficiently small $\epsilon$ and large $d$, because $b^2>u^2-u^4/L_1^2$. We retain also $|x|\le u+d^{-2}$.

Let $e$ be the fraction of a radius-$R$ ball about $x$ cut off by the union of **near** Voronoi violations. It is fixed by $w$ throughout the plane. Indeed the defining normals are all in $H$. All cut planes are at positive distances from $x$. The fraction of the sphere violating a near constraint is at least $e$, by radial extension of every violating ray. Let $h$ be the distant union bound in (C3),
$$
h=\sum_{j=J+1}^{K}2^{j-1}F_d(R_j/2-2u-d^{-2}),
$$
where $F_d(t)$ is the upper tail of a coordinate of a uniform ball of radius $\sqrt d$. The remaining Poisson cloud therefore pays a void factor at most $\exp(d[-C+C(e+h)+o(1)])$. Also
$$
e\le E_i=\sum_{k\ \mathrm{near}}F_d(D_{ik}/2-u^2/D_{ik}-\epsilon-d^{-2}).
$$

For precision I give the modification to (C5). Let $P$ project onto $E$, $N$ have $k$ independent uniform unit row vectors $n_l$ in $\mathbb R^d$, and $M=NPN^\top$. Use the indicator $A_l$ that $x-Rn_l$ satisfies all near Voronoi conditions. It depends only on the $H$ part of $n_l$, and $\mathbb E A_l\le1-e$. After removing the void factor the count is bounded by
$$
\sum_{k=0}^m\frac{(Cd)^k}{k!}(d/R)^k
\mathbb E\left[\det M\ \prod_{l=1}^k A_l
\int_{\substack{t_l\ge0\\ |PN^\top t|\le b}} D_k(t)\,dt\right], \tag{2}
$$
with $D_k=(1-\sum_l t_l/R)_+^{m-k}$ for $k<m$ and $D_m=1$.

Here the nearest-point area formula is exactly Cao §2. At a minimizer with $k$ active centers the projected normals are independent almost surely by absolute continuity and transversality of generic sphere intersections. First-order optimality gives $x-w=PN^\top t$ with $t_l\ge0$. A tangent variation in the active intersection for $k<m$ gives $\sum t_l\le R$ by the second-order test. The parametrization $p_l=w+PN^\top t-Rn_l$ has Jacobian $R^{k(d-1)}\det M\,D_k$, from eliminating the sphere tangent variables and separating the projected normal span from its orthogonal complement. Integrating unordered active tuples against the Poisson factorial moment measure gives (2). The term at $k=0$ is one. The new indicators are independent of $t$, so they remain valid when enlarging the integration region after extracting the void factor.

Conditional on their $H$ parts, the projected rows have independent uniform directions in $E$ and lengths at most one. Successive orthogonalization gives
$$
\mathbb E[\det M\prod A_l]\le (1-e)^k(m)_k/m^k,\qquad
\mathbb E[\sqrt{\det M}\prod A_l]\le (1-e)^k\sqrt{(m)_k/m^k}.
$$
Here $(m)_k=m!/(m-k)!$ and the second inequality follows by conditional Cauchy–Schwarz. Flipping projected rows while keeping the $H$ parts fixed preserves all indicators. Thus the orthant average is still $2^{-k}$ times the full ellipsoid volume. This is where using only the near constraints on active centers matters.

## Exponential rate

Set $v=0.604$ and $\alpha=k/d$. Below $\sum t_l=vR$ for $k<m$, discard the norm cutoff. The simplex integral equals $R^k\Pr(\mathrm{Bin}(m,v)\ge k)/(m)_k$ by the beta integral. Above the split, and for all of the $k=m$ term, use $(1-v)^{m-k}$ and the sign average of the ellipsoid with full volume $\kappa_k b^k/\sqrt{\det M}$. Since $(d/m)^k=\exp(O(1))$, Stirling and binomial Chernoff give respective upper rates per dimension, each with the additional summand $-\alpha e$ from $(1-e)^k$,
$$
I_0(\alpha)=\alpha\log(C\mathrm e/\alpha)
-\mathbf 1_{\alpha>v}\left(\alpha\log(\alpha/v)+(1-\alpha)\log((1-\alpha)/(1-v))\right),
$$
$$
I_1(\alpha)=\alpha+\alpha\log(Cb)+\tfrac\alpha2\log(\pi/(2\alpha^3))
+\tfrac{1-\alpha}2\log((1-v)^2/(1-\alpha)).
$$
Here $\mathrm e$ denotes Euler's number. The endpoint values use continuity. Errors are uniform since $d-m\le127$.

Let $a=0.79$, $Q$ be the standard normal upper tail, $E_*=\sum_{j=1}^J2^{j-1}Q(L_j/2-u^2/L_j)$. In the ordered limits $d\to\infty$ then $\epsilon\downarrow0$, $e\le E_*+o(1)$ uniformly. Set
$$
G=\max_{\ell=0,1}\left\{\max_{[0,1]} I_\ell,\ I_\ell(a)+a E_*\right\}.
$$
Both functions increase through $a$ and have their maxima at the roots in $(a,1)$ of
$$
(1-v)x^2=Cv(1-x),\qquad 2(1-v)^2y^3=\pi(Cb)^2(1-y)
$$
respectively, by differentiation. When $\alpha<a$ use the second entry in $G$ to absorb $(a-\alpha)e$. For larger $\alpha$ the gain is already at least $ae$. Including the void factor gives the uniform log bound per dimension
$$
-C+G+(C-a)E_i+Ch+o(1). \tag{3}
$$
The gain in (3) uses the true cut fraction twice before replacing it by a union bound. Subtracting a union bound from the active-center rate directly would have the wrong sign.

## Integrating (3)

The integration of Cao §3 now applies with $p(D)=2(C-a)Q(D/2-u^2/D)$ for near pairs. For clarity the full sum is given here. Insert centers in leaf order. For a near step of length $t=L_j$ up to $\epsilon$, let $r$ be the fraction of its length projected onto the span of earlier differences in the current 128-leaf block. The parent costs $p(t)$. Each earlier partner in a group at height $k$ from the parent has distance from the new point at least
$$
D_{jk}(r)=\sqrt{\max(t^2,L_k^2,t^2+L_k^2-2tL_k r)}
$$
up to vanishing error. This follows by minimizing over parent distance at least $L_k$ and using separation at least $\max(t,L_k)$. The cost of step volume divided by the perturbation volume has upper rate $\log(t/u)+\tfrac12\log(1-A^2)$ on $r\ge A$ by the perpendicular radius bound and the fixed dimension of the earlier span.

Use bins $A=i/200$, $B'=(i+1)/200$ for $0\le i<100$, extending the last to 1 since the distance bound is constant past $1/2$. The grouping in (C8) gives
$$
H_j=2^{-j}\left[\log(L_j/u)+
\mathop{\rm avg}_{S\subseteq\{j+1,\ldots,J\}}\max_i
\left\{\tfrac12\log(1-A^2)+p(L_j)+
\sum_{k\in \{1,\ldots,j-1\}\cup S}2^{k-1}p(D_{jk}(B'))\right\}\right].
$$
The lower groups belong to the left half containing the parent. Higher groups correspond to the higher set bits of the new leaf index, giving each subset once per block at that height. Charge each near pair to the later variable and integrate backwards. The parent count and bounded bin count cost $o(1)$ per leaf per dimension. For the distant terms put $R_*=12.5$, $x=R_*/2-2u$. As in (C9) the normalized upper rate for $\mathbb E X$, dividing its logarithm by $dn$, is at most
$$
-C+G+\sum_j H_j+
2^{-J}\log((R_*+2u+1)/u)+\tfrac65 C2^JQ(x).
$$
The distant volume term uses Jensen for the geometric weights. The cap term uses $2Q(t+1/2)/Q(t)\le 2\exp(-x/2-1/8)<1/6$ for $t\ge x$. Normal convergence of $F_d$ is uniform, and its elementary Gaussian domination from the ball-coordinate density makes the distant sum uniform in $K$.

## Hand comparison with the published rates

I use the following fixed numerical inputs from [Cao, §5 and the published bounds](https://github.com/gitchw/physics-commons-contributions/blob/81a06fc17bea9f214700e82649214a064137c42c/pc91578/check_output.txt), for exactly the same 100 bins and lengths. At $C_0=4.475,v_0=0.613,b_0=0.55$ each old maximum of $I_\ell$ is below 2.1342, and the sum of the seven old levels plus both tails is below 2.3377. For the latter add the seven rows beginning with 1.125732344 and ending with 0.022176275 to the two tail rows 0.025616083 and 0.000089525. I use these published inequalities as lemmas. The improvement requires no new angular enumeration.

Substitution in the two root equations shows $x>0.88$ and $y>0.98$. Evaluate the change of each function at its **new** maximizer. For $I_0$ the derivative in $v$ there is $(x-v)/(v(1-v))\ge4(0.88-0.613)$ along the whole interval. For $I_1$ the increase from changing $v$ is at most $0.02(0.009/0.387)$. Using $\log(1-z)\le-z$ gives
$$
\max I_0\le 2.1342-0.88(0.030/4.475)-4(0.88-0.613)0.009<2.119,
$$
$$
\max I_1\le 2.1342-0.98(0.030/4.475+0.0043/0.55)+0.02(0.009/0.387)<2.121 .
$$

For $E_*$ here are downward arguments $t$ and upward bounds for $Q(t)$, in order of height,
$$
\begin{array}{c|ccccccc}
t&2.13&2.52&3.03&3.45&3.86&4.29&4.66\\
Q(t)<&.0196&.0068&.00137&.00031&.000062&.0000096&.0000018
\end{array}
$$
These follow from $Q(t)\le e^{-t^2/2}/(t\sqrt{2\pi})$, using $1/\sqrt{2\pi}<0.4$ and the sum through degree 24 for $\exp(t^2/2)$. Multiplying by the successive powers of two gives $E_*<0.043$. By the second derivative in the first argument, binary relative entropy is at least twice the squared difference. Hence
$$
I_0(a)+aE_*
<0.79(1+1.728)-2(0.79-0.604)^2+0.79(0.043)<2.121
$$
using $\log(4.445/0.79)<1.728$, checkable by the first ten terms of the exponential. Also $I_1''=-3/(2\alpha)-1/[2(1-\alpha)]\le-2$, so $I_1(a)\le \max I_1-(0.98-0.79)^2$. This proves $G<2.121$.

Every nonparent cap decreases and the distant terms do not increase. Crucially the **parent** cap at height $j$ decreases by $2(C_0-C+a)Q(L_j/2-u^2/L_j)$ independently of the bin and subset. At the first two heights the arguments are below $2.14$ and $2.53$. The lower Mills bound $Q(t)\ge [t/(1+t^2)]e^{-t^2/2}/\sqrt{2\pi}$ gives tails exceeding 0.015 and 0.005 respectively. For instance use $1/\sqrt{2\pi}>0.398$, $e^{2.14^2/2}<10$, $e^{2.53^2/2}<25$, from the degree-14 series with the remaining terms bounded by the first omitted term divided by $1-t^2/32$. Both Mills inequalities follow by one integration by parts. The weighted decrease from just these two terms exceeds $0.82(0.015+0.005/2)$. Thus all positive terms of the rate sum to less than
$$
2.121+2.3377-0.82(0.015+0.005/2)=4.44435<4.445 .
$$

Fixing a sufficiently small $\epsilon$ and then sufficiently large $d$, Markov's inequality with the crossing lower bound on $X$ gives $\exp(-c'dn)$ uniformly for powers of two $n\ge128$. Taking the largest such $n$ with $2Bn\le s$ proves the assertion. This argument gives no matching lower bound and no comparison between successive dimensions.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-091578/) · [Original proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/15747)

[Proposal #15747](https://github.com/OpenRSI-Foundation/physics-commons/issues/15747), [Charbonneau and Michelen](https://arxiv.org/abs/2611.07196), Remark 2 and Appendix A.1, and [Cao, #16025](https://github.com/OpenRSI-Foundation/physics-commons/issues/16025), [fixed manuscript](https://github.com/gitchw/physics-commons-contributions/blob/81a06fc17bea9f214700e82649214a064137c42c/pc91578/proof.md), especially the tree, nearest-point area formula and insertion estimate in §§1–3. The new rate replaces the near-cap coefficient C by C−0.79 with an explicit allowance for small active sets.

## Prior work on this problem

[Cao #16025](https://github.com/OpenRSI-Foundation/physics-commons/issues/16025) gives 4.475 and supplies the tree construction and published rational bounds. The active-center and projected-radius restrictions lower that upper bound to 4.445.
