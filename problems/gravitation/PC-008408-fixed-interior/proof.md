# Equality of two spacetime Bartnik infima by fixed-interior smoothing

## The result and conventions

Here are sufficient hypotheses for equality. They allow arbitrary extrinsic curvature, equality in DEC, and zero jump in the mean curvature. Use the four matching conditions in PC-8408, with both normals toward the end.

* The boundary is a smooth sphere with $H>0$. The given interior data extend smoothly across it to **some collar** satisfying DEC. This last condition follows from the smooth extension assumed in the question.
* In both infima use one-ended smooth exteriors, smooth up to the boundary, diffeomorphic to a ball complement. Use the usual asymptotically flat decay $g-\delta=O_2(r^{-q})$, $K=O_1(r^{-1-q})$, $1/2<q\le1$, and integrable constraint densities. Higher derivative versions of the decay work as well.
* Use strict outward minimization, in the finite-perimeter sense. Every finite-volume enlargement by a set of positive volume has strictly greater perimeter. Equivalently one can first test bounded finite-perimeter enlargements, as explained below. Perimeter includes the portions left on the original boundary.

Then the two infima agree, including the convention $+\infty$ for an empty class. In fact, for **every** boundary-data competitor there are smooth competitors preserving the entire interior with ADM energy and vector momentum converging to those of that competitor. No preferred rest frame or time symmetry of the competitors is needed. This answers the question asking under what hypotheses equality holds. We make no assertion for a rule excluding all surrounding marginally trapped surfaces.

The construction uses a conformal deformation on the exterior followed by a one-sided collar interpolation. The key feature of the interpolation is a positive semidefinite quadratic form in the two independent jumps of trace-free tensors. For related work see [Jauregui on the time-symmetric problem](https://arxiv.org/abs/1806.08348), [conformal strict DEC deformations](https://arxiv.org/abs/2405.12249), [mollification across corners](https://arxiv.org/abs/2607.19320), and [the strict mean-curvature gap gluing result in §5.2](https://arxiv.org/abs/2611.33076).

## 1. Making room on the exterior only

Use $2\mu=R_g+(\operatorname{tr}K)^2-|K|^2$ and $J=\operatorname{div}K-d\operatorname{tr}K$, omitting the common gravitational constant. The transformation
$$
    g'=e^{2f}g,\qquad K'=e^f K
$$
gives, by the conformal scalar curvature formula and the connection change,
$$
 \mu'=e^{-2f}(\mu-2\Delta f-|df|^2),\qquad
 J'=e^{-f}(J+2K(\nabla f,\cdot)).
$$
Thus for $e^f=u^2$ a sufficient condition for strict DEC is
$$
                -\Delta u>|K|\,|\nabla u|. \tag{1}
$$

Choose a smooth proper coordinate $s\ge0$ without critical points on the exterior, equal to normal distance near its boundary and equal to the asymptotically flat radius far out. Such a coordinate follows by a product collar between the two spheres, using the smooth annulus theorem and collars at both ends. Set
$$
 u=1-\epsilon\int_0^s w(t)\,dt .
$$
Take $w=s$ near zero and $w=s^{-2}\exp(-C s^{-q})$ far out, positive for $s>0$. Require
$$
 \frac{w'}{w}>
       \frac{|K|}{|\nabla s|}-\frac{\Delta s}{|\nabla s|^2}.
$$
The right side is bounded on compact sets and is $-2/s+O(s^{-1-q})$ at infinity. Choose $C$ large, interpolate **logarithmic derivatives** strictly above the levelwise upper bounds on the compact middle interval, and integrate. A constant multiplier of the tail is harmless. Write it as $c>0$. Equation (1) holds also at zero by $w'(0)=1$. The integral is bounded, so small $\epsilon>0$ gives positive $u$. Since $u=1$ and $du=0$ on the boundary, the induced metric, mean curvature and both boundary data from $K$ are unchanged.

The new end has $u=a+\epsilon c/r+O_2(\epsilon r^{-1-q})$ with $a=1-O(\epsilon)>0$. In normalized coordinates $x'=a^2 x$ its ADM charges are
$$
              E'=a^2 E+2a\epsilon c,\qquad P'=a^2 P .
$$
Indeed constant scaling of lengths scales both charges by $a^2$, the normalized conformal factor is $1+a\epsilon c/r'+o_2(1/r')$, and the extra factor on the momentum density tensor in the surface flux has error $O(1/r')$ times $O((r')^{-1-q})$. The correction to the constraint densities is integrable, since $\Delta u$ and $|K||\nabla u|$ are $O(r^{-3-q})$. Thus the mass converges as required. The deformed metric is uniformly close to the original, and is smoothly close on a fixed collar.

## 2. Constraint variables on the collar

For fixed $\epsilon$ write the deformed exterior as the plus data and the given smooth DEC collar as the minus data. Use outward Gaussian coordinates separately on both, identifying their copies of the boundary:
$$
 g=dt^2+\gamma(t),\qquad A=\tfrac12\dot\gamma,\quad H=\operatorname{tr}_\gamma A,
 \qquad
 K=k\,dt^2+dt\otimes b+b\otimes dt+C,\quad P=\operatorname{tr}_\gamma C.
$$
Both collars are defined for $0\le t\le t_0$ for some fixed small $t_0$. The quantities $\gamma,H,P,b$ agree at zero. The plus data have $\mu_+-|J_+|\ge \sigma>0$ here. Shrink the collars so that both have positive $H$.

Direct substitution into the Gauss and divergence identities gives
$$
\begin{split}
 \mu&=-\dot H+\tfrac12(R_\gamma-H^2-|A|^2)
                   +kP+\tfrac12(P^2-|C|^2-2|b|^2),\\
 J_t&=-\dot P+\operatorname{div}_\gamma b+Hk-\langle A,C\rangle,\\
 J_{\top}&=\dot b+Hb+\operatorname{div}_\gamma C-d_\Sigma(P+k).
\end{split} \tag{2}
$$
For example the two occurrences of $A(b,\cdot)$ in the tangential divergence cancel. There is no $\dot k$ or normal derivative of either trace-free part in (2).

Use the common initial metric $\gamma_0$ to write
$$
 \gamma=e^v\gamma_0\exp D,\qquad
 \operatorname{tr}D=0,\quad D^{*_{\gamma_0}}=D,\quad \dot v=H.
$$
Write $C=P\gamma/2+\operatorname{tf}_\gamma S$, where $S$ is an ordinary symmetric covariant tensor. For the original collars take $S=C-P\gamma/2$. At $t=0$, $D=0$ and $A=H\gamma_0/2+\gamma_0\dot D/2$.

## 3. One-sided smoothing with no mean curvature gap

Take a smooth nondecreasing switch $\chi=\chi(t/\delta)$ equal to zero near $0$ and one from $t=\delta$ onward. Write $[Z]=(1-\chi)Z_-+\chi Z_+$. Prescribe the following quantities and integrate the indicated derivatives from their common initial values:
$$
 \dot D=[\dot D],\quad \dot H=[\dot H],\quad
 \dot P=[\dot P],\quad \dot b=[\dot b],\quad
 \dot v=H,\qquad S=[S],\quad k=[k].
$$
Here brackets on the right always refer to the two original collars. This agrees exactly with the prescribed smooth collar near zero, hence with every interior jet. A switch on $D$ itself would introduce an unwanted first derivative.

We prove DEC on $0\le t\le\delta$. Write $\Delta A=A_+-A_-$, $\Delta C=C_+-C_-$ at the current $t$. Quantities below can be compared in the fixed normal and tangential splitting. For any unit vector $X=x\partial_t+Y$ of the interpolated metric, $|x|\le1$, and
$$
\begin{split}
 \mu-J(X)
 ={}&(1-\chi)(\mu_--J_-(X))+\chi(\mu_+-J_+(X))\\
 &+\tfrac12\chi(1-\chi)
 \left(|\Delta A|^2+|\Delta C|^2-2x\langle\Delta A,\Delta C\rangle\right)
 +O(t\chi).
\end{split} \tag{3}
$$
Use the interpolated tangential metric in the quadratic term. To verify the error, the integrated variables $D,H,P,b,v$ differ from their minus values by $O(t\chi)$ and from their plus values by $O(t)$, also after any fixed number of tangential derivatives. This uses monotonicity of $\chi$ and the common initial values. The same estimates hold for $\gamma$. Thus weighted errors from replacing the common coefficients, connections and $R_\gamma$ in (2) are $O(t\chi)$. The dependence of $A$ on $\dot D$ and of $C$ on $S$ is linear for fixed $\gamma,D,H,P$, apart from the trace terms already controlled. Consequently $A=[A]+O(t\chi)$ and $C=[C]+O(t\chi)$ including the tangential derivatives needed in (2). The unshared $k$ enters linearly with controlled coefficients. The only remaining quadratic terms of order one are the two negative squares and $x\langle A,C\rangle$. Expanding their interpolation gives exactly (3).

The quadratic term is nonnegative by $|x|\le1$. Also $|X|_-\le1+O(t\chi)$ and $|X|_+\le1+O(t)$. The first line of (3) is therefore at least $\chi\sigma-O(t\chi)$. Small enough $\delta$ proves DEC even when $\chi$ is arbitrarily small and the inner data saturate it.

After $\delta$ the integrated variables have offsets $O(\delta)$ relative to the plus collar, with the same tangential bounds. Their normal derivatives of every fixed order beyond the switch are also within $O(\delta)$, directly from the integration rules. Cut off the offsets of $D,v,P,b$ to zero in a fixed subinterval of $(t_0/2,t_0)$, retaining $S_+,k_+$ and using $H=\dot v$. On the entire part from $\delta$ outward this gives $C^2\times C^1$ closeness to the plus data with error $O(\delta)$. The strict margin makes the correction harmless. The result has exactly the ADM charges of §1. It is uniformly close in the metric to the plus data and has a uniform positive lower bound for $H$ throughout a fixed inner collar. These claims use the value estimates for $H$ and do not require bounds for the normal derivative of the trace-free jump.

## 4. Keeping strict outward minimization

We give the stability detail because the metric smoothing need not be $C^2$ small. Use fixed exterior coordinates, taking Gaussian coordinates in the collar for each competitor. For §1 as $\epsilon\to0$ the Gaussian parametrizations vary smoothly and their identification can be extended by a diffeomorphism equal to the identity outside a fixed collar. Thus along a sequence $\epsilon\downarrow0$ with $\delta$ chosen sufficiently small for each $\epsilon$, the metrics $g_j$ converge uniformly in relative norm to the original exterior $g$. There is a common collar $0\le t\le 3b$ with $g_j=dt^2+\gamma_j$ and $0<c\le H_j\le C$, by the preceding construction. The boundary area stays $A_0$.

For clarity, a finite-volume enlargement can be described by adding a set $V$ in the exterior to the filled obstacle. Its perimeter counts the relative perimeter in the open exterior and the part of the obstacle boundary not covered by the exterior trace. We can compute this in one fixed topological filling with a continuous extension of the metric across the boundary. Uniform metric comparisons therefore apply also to the trace contribution. The divergence theorem below is the finite-perimeter Gauss–Green formula.

First recall two elementary compactness details. In the asymptotically Euclidean end the volume of enlargements of bounded perimeter is uniformly bounded: cut at one fixed large sphere, add its area, and use Euclidean isoperimetry outside, filling or emptying the inner coordinate ball. Similarly, strict minimality for bounded enlargements extends to finite-volume enlargements. Truncation on radii with slice area tending to zero gives weak minimality. If a finite-volume minimizer had unbounded essential support, let $v(r)$ be its volume beyond radius $r$. For almost every large $r$, comparison with truncation bounds the perimeter beyond $r$ by the area of the cut. Euclidean isoperimetry on the tail then gives $v(r)^{2/3}\le C(-v'(r))$ by coarea and uniform metric comparability. Integrating the inequality for $v^{1/3}$ forces extinction at finite radius. Thus equality reduces to the bounded case.

Suppose there were positive-volume additions $V_j$ with new perimeter at most $A_0$. They have uniformly bounded volume. Local BV compactness, lower semicontinuity and strict minimality for the limit metric give $V_j\to\varnothing$ in local volume after a subsequence. Indeed any limit enlargement has finite volume and perimeter at most $A_0$. Write $\mathcal P_j$ for the full perimeter measure. Use a cutoff vector field $X=\zeta(t)\partial_t$ on the collar, zero outside. Take $\zeta(0)=1$, $0\le\zeta\le1$, $\zeta\le1-\eta$ on $t\ge b$ for some $\eta>0$, and $\operatorname{div}_{g_j} X\ge c'>0$ on $[0,b]$. For example decrease slowly as $e^{-ct/2}$ through $b$, then cut off smoothly before $2b$. The divergence is uniformly bounded in the transition. Write $U$ for the exterior beyond $t=b$. Flux and the unused norm margin on $U$ give
$$
 A_0\ge\mathcal P_j(\text{all})\ge
 A_0+c'|V_j\cap\{t<b\}|_{g_j}
 -C' |V_j\cap\{b<t<2b\}|_{g_j}
 +\eta\,\mathcal P_j(U).
$$
In the fixed connected bounded annulus $b<t<2b$ the relative isoperimetric inequality, uniform by metric comparison, bounds the two-thirds power of the small transition volume by a constant times $\mathcal P_j(U)$. Thus its negative term is absorbed by half the last term for all large $j$. We get zero added volume in the inner collar and zero relative perimeter on $U$. Since $U$ is connected with infinite volume the latter forces the addition there to be null. This is a contradiction.

The smoothed extensions are therefore admissible. Taking the limit of the ADM charges proves the smooth infimum is at most each boundary competitor's mass. Restriction of smooth competitors gives the opposite inequality. This proves equality.
