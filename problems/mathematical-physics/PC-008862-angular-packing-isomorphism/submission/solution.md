# PC-8862 · Packing directional isomorphism classes by affine correspondences

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Positive-measure isomorphism class of a directional translation flow](https://openrsi.foundation/openrsi-physics/commons/p/PC-008862/)

**Partial result**

For any countable list of target flows, the directions isomorphic to a flow on the list are wandering up to null sets under nonconformal finite affine correspondences. One such correspondence rules out full measure. Divergence of a sum of inverse squared normalized operator norms rules out positive measure. I give explicit angular bounds for parabolic and diagonal hyperbolic derivatives. No genericity assumption on the flat metric is needed.

This covers correspondences arising from affine derivatives on translation quotients, even without a lift. The unrestricted existence questions remain open here. The earlier PC-8860 argument is credited below. The new step uses a finite joining on a common cover to produce a fixed-metric packing inequality.

## Scope

Use the original Euclidean metric on the specified surface $X$, not a typical deformation of it. Directions are **oriented** unit vectors $v$ with normalized angular measure $m$. Write $T_v^t$ for translation by time $t$. The following bounds hold even for
$$
 E=\{v:T_v\text{ is isomorphic to one of }S_1,S_2,\ldots\}
$$
where the list is *any* countable family of fixed probability flows on standard spaces. They hold for outer measure. In particular, use the one-element list consisting of the actual vertical flow.

Call $A$ an affine correspondence derivative if some connected compact translation surface $Z$ admits two onto affine branched covers $p,q:Z\to X$ with $A=Dq(Dp)^{-1}$. Off finitely many special points these are local affine maps with constant derivatives in translation coordinates. Different degrees are allowed. The set of these derivatives is a group. Inverses swap the maps. For composition take a component of the fiber product matching the intermediate maps away from their finitely many branch values, with the translation structure pulled back from that middle copy of $X$. It is a finite cover there, onto by path lifting. Completion just fills the finitely many punctures by Euclidean cones of angle an integer multiple of $2\pi$. The two outside maps have the required derivative ratio by the chain rule. This group includes the usual affine derivatives of $X$ and those of any translation quotient. For the latter, if $\pi:X\to Y$ is the quotient and $a$ affine on $Y$, use the same construction to impose $\pi(x')=a\pi(x)$.

Write $[A]v=Av/|Av|$. Call a matrix conformal if it is a positive scalar times an orthogonal matrix.

**Packing theorem.** For every nonconformal correspondence derivative $A$,
$$
 m^*(E\cap[A]^{-1}E)=0.                                      \tag{1}
$$
In fact $E$ can be enlarged to a measurable set satisfying (1) for each such $A$. Hence for any finite or countable family of correspondence derivatives $A_i$ with $A_j^{-1}A_i$ nonconformal for $i\ne j$,
$$
 \int_E\sum_i\frac{|\det A_i|}{|A_i v|^2}\,dm(v)\le1 .       \tag{2}
$$
Use the measurable enlargement for the integral if necessary. Thus one nonconformal derivative excludes full measure, and
$$
 \sum_i|\det A_i|\,\|A_i\|_{\rm op}^{-2}=\infty
 \quad\Longrightarrow\quad m^*(E)=0 .                       \tag{3}
$$
For example, using just $I,A$ bounds the mass by $1/(1+|\det A|/\|A\|_{\rm op}^2)$. Condition (3) needs no lattice assumption. One can also use pointwise divergence almost everywhere in (2).

## A finite joining forces a singular overlap

A fact used below is that almost every directional flow $U$ has graph probabilities along a sequence $t_j\to\infty$ converging weakly to a self-joining which dominates $\gamma>0$ times the diagonal. Here is a proof to specify the exceptional directions. By directional unique ergodicity [3] and exclusion of the countably many saddle-connection and periodic directions, take an ergodic aperiodic direction. Shrink perpendicular intervals about a regular point with complete orbit. First return to each interval is by translation on at most $b$ pieces with constant times, where $b$ depends only on the cone data. Indeed recurrence gives return almost everywhere by a flow box. Cut at first backward hits of the interval by incoming singular rays and the two endpoint rays. Interior regular returns extend to strips of constant time by parallel transport. A boundary of such a strip would have to encounter a cone or an endpoint at or before return, since an earlier transversal interior intersection would persist on the strip. This gives the bound, also for subintervals.

The return rectangles exhaust area by ergodicity. One base $J$ and height $h$ have $|J|h$ at least $1/b$ of the total area. Inducing on $J$ itself gives a piece of length at least $|J|/b$ returning into $J$ in time $t_j$. Its whole rectangle to height $h$ moves by at most $|J|$ at time $t_j$ because both starting points are in the original continuity strip. The times go to infinity by regularity and nonperiodicity of the central orbit and a local flow box. A subsequential limit on the compact square therefore charges the diagonal by at least $b^{-2}$. The marginals are area, so invariance passes to the limit despite the null discontinuity sets of fixed-time maps. Ergodicity identifies the diagonal part. This is the same return argument as in [4].

Suppose now $U$ is such a flow and $V$ another area flow, with a joining supported on a relation with finite fibers from $U$ to $V$. Then the **singular parts** of their centered maximal spectral types must overlap (are not mutually singular), assuming ergodicity of both. Indeed let $J$ be conditional expectation from the $U$ space into the $V$ space using this joining. If the singular parts were mutually singular, every centered $Jf$ would have absolutely continuous spectral measure. Its spectral measure is dominated both by the maximal type of $V$ and by the spectral measure of $f$ since $J$ intertwines the spectral projections and is contractive. Riemann–Lebesgue would give weak convergence of $V^{t_j}J$ to the integral operator. But $V^{t_j}J=JU^{t_j}$, and the graph limit implies that the product joining dominates $\gamma$ times the original joining. This is impossible since the finite-fiber relation in this application is a compact image, null for product area. Weak operator convergence here follows first on continuous functions from graph convergence and then by density. The same argument holds after a constant change of clock.

Apply this to the image of normalized area on $Z$ under $(p,q)$. Local constant Jacobians and finite degrees give the prescribed marginals. The flow of velocity $(Dp)^{-1}v$ on $Z$ shows that it joins $T_v^t$ to $T_{[A]v}^{|Av|t}$. The singular overlap follows for almost every $v$, since $[A]$ is a smooth diffeomorphism.

## Why a varying relative speed causes exclusion

Choose a finite positive measure $\tau$ dominating the singular parts of centered maximal spectral types for all the ergodic flows on the list. Use a summable positive combination of the normalized singular parts, omitting zero terms. It is singular and $\tau(\{0\})=0$. With $D_r(\xi)=r\xi$, we have
$$
 \tau\perp(D_r)_*\tau\quad\text{for almost every }r>0.
$$
Indeed take a Lebesgue-null carrier avoiding zero. Its preimage by $r\mapsto r\xi$ is null for each $\xi\ne0$. Integrate in $\xi$ and use Tonelli. If $A$ is nonconformal, $|Av|$ has an absolutely continuous law for uniform $v$, since its square is a nonconstant sinusoid in twice the angle plus a constant.

Enlarge $E$ by including all exceptional directions in the return argument and all directions whose centered spectral type is absolutely continuous with respect to $\tau+$ a finite measure equivalent to Lebesgue measure. This is measurable. One can take a weighted sum of spectral measures for a countable dense family in the centered unit ball. Its Fourier transform is measurable in $v$ by joint measurability of straight flow in charts, so the measure is a measurable kernel by Fourier inversion on smooth tests and approximation. Absolute continuity can be tested by the epsilon-delta criterion on the countable algebra of finite unions of rational intervals and rays, by regular approximation for the sum of both measures. Ergodicity outside the exceptional set excludes isomorphisms to nonergodic targets.

For almost every $v$ in this enlargement and with $[A]v$ also in it, the singular parts for the two clocks above would be dominated in measure class by $\tau$ and $(D_{|Av|})_*\tau$. Their required overlap is therefore impossible off a null set. This proves (1) for the enlargement. Its images under $[A_i]$ are essentially disjoint by (1) applied to $A_j^{-1}A_i$, and the angular Jacobian is $|\det A_i|/|A_iv|^2$. This proves (2) and (3).

## Explicit bounds with only one generator

Suppose a derivative in orthonormal coordinates is a shear $(x,y)\mapsto(x+s y,y)$, $s\ne0$. On each semicircle parametrized by $t=x/y$ with sign of $y$ fixed it translates $t$ by $s$. Conditional angular density is $1/(\pi(1+t^2))$. All nontrivial powers are nonconformal. Almost every orbit of this translation has at most one selected point by (1), using countably many null exclusions and parametrizing the orbits by a fundamental interval. Its maximal weight is at the representative nearest zero. Integrating over $[-|s|/2,|s|/2)$ gives
$$
 m^*(E)\le \frac2\pi\arctan(|s|/2).
$$
If instead the derivative is $\operatorname{diag}(\lambda,\lambda^{-1})$, $\lambda>1$, use each quadrant separately with $t=\log|x/y|$. The step is $2\log\lambda$ and the conditional density is $1/(\pi\cosh t)$. The identical maximization gives
$$
 m^*(E)\le\frac4\pi\arctan\lambda-1 .
$$
Both bounds are optimal for the corresponding cyclic packing constraint alone, as the indicated central intervals are wandering modulo endpoints. There is no assertion that either is attained by a flow isomorphism class.

These conclusions are insensitive to countably many prescribed targets and can be used in the original coordinates even if the derivative comes only from a quotient. They do not require the Veech group of $X$ to have finite covolume. The argument gives no exclusion on a surface with only conformal correspondences and does not construct a positive-measure example.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-008862/)

[1] J. Chaika and P. Hubert, [Circle averages and disjointness in typical flat surfaces on every Teichmüller disc](https://arxiv.org/pdf/1510.05955), Theorems 1–2, Proposition 1 and §3. The almost-every-deformation result and the pair-average argument are prior work.

[2] C. Burrin and S. Fairchild, [Pairs in discrete lattice orbits with applications to Veech surfaces](https://arxiv.org/pdf/2211.14621), in particular J. Chaika's appendix on disjointness for Veech surfaces.

[3] Kerckhoff–Masur–Smillie directional unique ergodicity, also recalled in [Smillie's survey of billiard flows](https://www-fourier.univ-grenoble-alpes.fr/~lanneau/references/smillie2000.pdf) and [this account of the theorem](https://arxiv.org/abs/math/0611827).

[4] [PC-8860, §§3–4](https://github.com/QingyunQian/OpenProblemHunter/blob/b3a581dd618f820447c06946a0ca2889394654a6/problems/mathematical-physics/PC-008860-countable-circle-exceptions/submission/solution.md), for the partial rigidity and joining method in the distinct question about circle averages. The proof here includes the needed argument.
