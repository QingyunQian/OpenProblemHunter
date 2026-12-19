# No globally unique quadruple under the explicit Killing-field definition

**Theorem.** In [PC-11056](https://openrsi.foundation/openrsi-physics/#commons/p/PC-11056), take the stated existence of a timelike Killing vector field in its differential sense, $\mathcal L_X G=0$, with the stated normalization at spatial infinity. Take the product requirement to be a diffeomorphism as written. Then the requested set of quadruples is empty. Every realizable quadruple admits continuum many mutually nonisometric extensions, even with identical initial data on the entire exterior slice.

The distinction is essential. A global Killing vector field need not generate an action of the entire real line. If the intended definition requires a **complete** stationary flow, a maximal development, or equivalence at the level of stationary initial data, this conclusion does not apply. We do not resolve the stronger stationary extension conjecture with such a requirement.

## 1. From one realization to stationary coefficients

Start from any extension in the question, with induced metric $g$ on $M$. Write its normalized future timelike Killing field on the slice as $Nn+Y$, where $n$ is the future unit normal. Then $N>|Y|_g$. The unit time translation asymptotics in the asymptotically flat frame give bounded lapse and shift on the end (in the rest frame $N\to1$, $Y\to0$). Smoothness on the compact remainder gives

$$ C=\sup_M(N+|Y|_g)<\infty. $$

Form the metric on the full coordinate product $\mathbb R\times M$

$$ G=-N^2dt^2+g_{ij}(dx^i+Y^i dt)(dx^j+Y^j dt), $$

with the coefficients extended independently of $t$. This construction needs no completeness in the input. At each interior point the local flow of the original Killing field from a small slice patch gives precisely this metric near time zero by transversality and local isometry. Consequently the Ricci tensor vanishes there, and the first and second fundamental forms at zero are the original ones. Time independence extends the vacuum identity to every $t$ and smoothness extends it and the initial-data identities to the boundary. The cylinder boundary is timelike since it contains $\partial_t$. The induced spatial normal, two-metric, mean curvature and both prescribed components of the second fundamental form agree with the seed at the boundary of the zero slice.

## 2. Many product domains with the same spatial infinity

Choose smooth $h\ge0$ on $M$ zero near $\partial M$, proper and tending to infinity on the end, with $|dh|_g\le1/(2C)$. For instance cut off the asymptotic radial coordinate to zero on a compact core and multiply by a sufficiently small positive constant. For any $a>0$ set

$$ w_a=a+h,\qquad U_a=\{(t,x): |t|< w_a(x)\}. $$

The maps $(s,x)\mapsto(w_a(x)\tanh(s/w_a(x)),x)$ are smooth product diffeomorphisms from $\mathbb R\times M$ onto $U_a$ preserving time zero. On each domain the original coordinate vector $\partial_t$ is globally defined, timelike, Killing, tangent to the spatial boundary and normalized at infinity. Every finite interval of Killing time lies in the domain outside a compact spatial set with the unchanged stationary metric. There is even a product chart equal to the original chart near spatial infinity on each bounded time interval. Replace $\tanh$ by a smooth increasing diffeomorphism from $\mathbb R$ to $(-1,1)$ equal to the identity near zero, obtained by integrating a positive even smooth function equal to one near zero with integral one on the positive half-line.

## 3. Global hyperbolicity with timelike boundary

Work with causal curves allowed to run on the timelike boundary. The covector $dt$ is temporal. Any future causal curve parametrized by $t$ satisfies

$$ |dx/dt+Y|_g\le N,\qquad |dx/dt|_g\le C. $$

Along it both $t-w_a(x)$ and $t+w_a(x)$ increase with derivative at least $1/2$ almost everywhere. Thus the domains are causally convex in the full product. A curve in the positive-time half followed toward the past cannot meet the upper cut, and the lower cut stays at negative time. If its past endpoint time were finite and nonnegative, its spatial projection would have a limit by the speed bound and completeness of the asymptotically flat spatial metric with its compact boundary included. At that limit the upper inequality is still strict by monotonicity and the lower one by $w_a\ge a$. The curve could then be continued along a timelike coordinate line, including at a boundary point. The time-reversed argument applies to negative times. Each inextendible causal curve therefore crosses $t=0$ exactly once.

Equivalently, causal diamonds are compact. Between two fixed endpoints the curves stay in a bounded time interval and a compact closed spatial ball, with a positive margin to both cuts by monotonicity. Equi-Lipschitz spatial projections have uniformly convergent subsequences, with causal limits by the closed convex velocity balls $|v+Y|_g\le N$ (integrate each local linear support inequality and pass to the limit). This gives closed diamonds in those compact sets. The temporal function ensures strong causality.

## 4. Distinguishing the domains intrinsically

Let $D_a$ be the supremum of proper lengths of future timelike curves lying entirely in the spacetime boundary. That boundary is $(-a,a)\times\partial M$. At a fixed point $x_0$ there, put $b=\sqrt{N^2-|Y|_g^2}(x_0)>0$ and let $B=\max_{\partial M} N$. The coordinate line and the lapse bound give

$$ 2ab\le D_a\le 2aB. $$

In fact $D_{a'}\ge D_a+2(a'-a)\min_{\partial M}\sqrt{N^2-|Y|_g^2}$ for $a'>a$. Extend a near-maximizing curve at both ends using the endpoint spatial coordinates out toward times $\pm a'$. Piecewise timelike curves suffice, or round the corners with arbitrarily small length loss. The strict increase distinguishes every pair, even if time reversal is allowed. A spacetime isometry maps manifold boundary to manifold boundary. Requiring more boundary identifications cannot restore uniqueness.

For example, the flat exterior of the unit sphere gives $(\gamma_{\rm round},2,0,0)$ with $D_a=2a$. The construction above applies equally to every seed. Nonrealizable quadruples have zero extensions. This proves the classification under the stated definition.

## Interpretation and sources

[Anderson, §5, p. 12](https://arxiv.org/pdf/1903.03822#page=12) discusses the stationary extension question at the level of time-independent data. [An, Eq. (1.6)](https://arxiv.org/pdf/1807.00372#page=2) uses stationary lapse and shift. [Ellithy, Definitions 2.1 and 2.4](https://arxiv.org/pdf/2509.03478#page=9) specifies asymptotic decay and a full stationary product in the quotient description. Our restrictions have the same coefficient data and differ as global spacetimes. In a full product with $\partial_t$ the generator for all real $t$, the cuts would be inadmissible. [Chruściel](https://arxiv.org/abs/gr-qc/9304029) discusses completeness in the maximal globally hyperbolic setting. Maximality is absent from the card.
