# PC-12222 · A directed length and a stable least-action principle for coalescing Burgers maps

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## Statement

For potential inviscid Burgers in every dimension, with $C^{1,1}$ initial potential on the flat torus, we construct a directed geodesic principle on the semigroup of Lipschitz self-maps with a clock. This covers arbitrary multiplicities and degenerate mergers. The metric cost depends on the initial potential through an explicit scalar envelope. No post-shock trajectories, particle velocities or shock partition are inputs. The construction gives

- free $L^2$ kinetic action on smooth intervals, up to a time-only constant,
- a unique global minimizer for the initial-value principle and minimizing segments between its endpoints,
- the smallest-enclosing-ball law at **every** forward time, a composition law even for collapsed initial maps, and a coercive error estimate,
- stability under smoothing of the shock correction from above, despite the correction being supported on a spatial null set.

This is directed, data-dependent geometry. A fixed Riemannian metric on bare maps and an entropy law for rotational shocks in several dimensions are outside the claim.

## The functional

Use periodic lifts to $\mathbb R^d$ and normalized label measure $da$. With initial potential $u_0$, let
$$
 u(t,x)=\min_y\left[u_0(y)+\frac{|x-y|^2}{2t}\right],\qquad
 P(t,x)=\{(x-y)/t:\ y\text{ minimizes}\}.
$$
At zero take $P=\{\nabla u_0\}$. This is the Hopf–Lax solution. Indeed “min over intermediate positions” composes the two squared-distance costs by completing the square. The smooth equation $u_t+|\nabla u|^2/2=0$ follows by differentiation at a unique minimizer, and the gradient satisfies Burgers wherever smooth. Each incoming momentum is $\nabla u_0(y)$ by stationarity. Thus $P$ is compact, bounded by $B=\|\nabla u_0\|_\infty$ and upper semicontinuous, including at zero by $|x-y|\le tB$. Write $R$ for its enclosing radius. This scalar is upper semicontinuous since any enclosing ball enlarged slightly still works nearby.

For a label map path $X$ set
$$
 A_{s,t}(X)=\int_s^t\!\int \left(\tfrac12|\dot X_\tau(a)|^2-\tfrac12R(\tau,X_\tau(a))^2\right)\,da\,d\tau,\qquad
 U_t(X)=\int u(t,X(a))\,da.
$$
Take continuous paths of Lipschitz self-maps (uniform topology), absolutely continuous along almost every label with square-integrable velocities. Coalescence is allowed, never required in the competitor class. Given $X_s=F$, minimize the **single** functional
$$
 J=A_{s,t}(X)+U_s(F)-U_t(X_t).
$$
The endpoint term calibrates the initial-value problem. For prescribed endpoints it is constant. The spatial correction vanishes wherever the incoming momentum is unique.

For a directed length take a clock $\tau$ with positive speed and integrate
$$
 \int\left[\frac{\|X'\|_{L^2}^2}{2\tau'}+
 \left(C-\tfrac12\int R(\tau,X(a))^2 da\right)\tau'\right]d\lambda,
 \qquad C>B^2/2.
$$
This positive homogeneous convex function of the velocities is invariant under increasing regular reparametrization after integration. In physical time it is $A+C(t-s)$. Its infimum defines a directed distance for increasing times (infinite for unreachable pairs, zero at the same event), with triangle inequality by concatenation, bounded below by
$(C-B^2/2)(t-s)+\|d(X_s,X_t)\|_2^2/(2(t-s))$ by Cauchy–Schwarz. Here $d$ is torus distance. We establish attainment along the Burgers trajectories.

## A calibration and the existence of saturating paths

Let $c$ be the center of the smallest ball for $P$. It lies in the convex hull of the farthest points. Otherwise strict separation gives a direction decreasing all active squared distances, hence their maximum by compactness. Conversely this convex hull condition implies
$$
 M(v):=\max_{p\in P}|v-p|^2/2\ \ge\ R^2/2+|v-c|^2/2
$$
by averaging the active squared distances with barycenter $c$. This proves uniqueness. The center is Borel, for instance by taking the first rational vector within $1/n$ of minimizing the Borel function $M$, then passing to the limit.

For an absolutely continuous particle path $x$, at almost every time,
$$
 \frac d{dt}u(t,x(t))=\min_{p\in P}\big(p\cdot\dot x-|p|^2/2\big).
$$
The right directional derivative of the minimum is the minimum of the active derivatives. This follows by testing old minimizers for the upper bound and taking limit points of new minimizers for the lower bound, with uniformly smooth costs away from time zero. The envelope is Lipschitz, also at zero by dynamic programming and the bound on its spatial Lipschitz constant. Thus the scalar chain rule holds at differentiability times. Integration gives the exact map identity
$$
 J=\int_s^t\int (M(\dot X)-R^2/2)\,da\,d\tau
 \ \ge\ \tfrac12\int_s^t\int|\dot X-c(\tau,X)|^2\,da\,d\tau. \tag{1}
$$

To show attainment without assuming an ODE for a discontinuous center, first solve $\dot x\in\operatorname{conv}P(\tau,x)$. Euler polygons with arbitrary incoming velocities at left mesh points are $B$-Lipschitz. A uniformly convergent subsequence solves the inclusion. Indeed near each point of its graph the polygon slopes eventually lie in any small convex enlargement of the convex velocity set there by upper semicontinuity. Passing to averaged slopes and then differentiating proves the claim. Write $L=\operatorname{Lip}(\nabla u_0)$. Every incoming $p$ gives a global upper support
$$
 u(\tau,x+h)\le u(\tau,x)+p\cdot h+L|h|^2/2
$$
by shifting its minimizer by $h$. This holds for convex combinations too. Adding opposite supports yields $(p-q)\cdot(x-y)\le L|x-y|^2$ for velocities at two locations. Gronwall gives uniqueness and an $e^{L(t-s)}$ Lipschitz flow $\Phi_{s,t}$, with distances computed by lifting initially closest representatives.

We verify the circle law at each fixed time $\tau>0$. Abbreviate $x=x(\tau)$, $c=c(\tau,x)$, and $v_h=(x(\tau+h)-x)/h$ in a local lift. Along any subsequence with $v_h\to v$, incoming momenta at the new points have limit points only among the maximizers of $|v-p|^2$ at the old point. Indeed first-order comparison of the new minimizer against any old one gives $p\cdot v-|p|^2/2$ minimal, since the new minimizer has nonnegative value gap at the old point. Consequently limit points $q$ of the new inclusion velocities (at differentiability times) lie in the convex hull of those maximizers. For any such $q$,
$$
 (v-c)\cdot(q-c)\le0.
$$
To see this, expand $|v-p|^2\ge R^2+|v-c|^2$ for each maximizer and use $|p-c|\le R$. Compactness now gives
$\frac12\frac{d}{dh}|x(\tau+h)-x-hc|^2\le h\,o(1)$
at almost every small $h>0$, with a uniform vanishing upper error. Integrating proves $v_h\to c$. At zero the inclusion sets converge to the initial singleton. Thus $X_\tau=\Phi_{s,\tau}\circ F$ attains zero in (1). Every minimizer solves the inclusion almost everywhere along almost every label, so uniqueness and continuity give equality at all times and labels.

The maps obey $\Phi_{r,t}=\Phi_{s,t}\circ\Phi_{r,s}$, and merged particles cannot separate. Equivalently $(s,x)\mapsto(s+h,\Phi_{s,s+h}x)$ is a semigroup on clocked positions. The proof applies after precomposition by *any* label map, without changing the reference measure or inverting the map. Every segment minimizes the directed length between its endpoints by (1). On a smooth interval velocities are constant along trajectories by Burgers. The same free kinetic action, with fixed-endpoint variations, also gives the smooth nonpotential equation before shocks.

## Quantitative stability and recovery by continuous costs

For the same initial map, apply the one-sided support estimate to a competitor and the exact trajectory $Y$, treating $\dot X-c(\tau,X)$ as a forcing. Integration and (1) give
$$
 \int\sup_{\tau\in[s,t]}d(X_\tau(a),Y_\tau(a))^2\,da
 \le 2(t-s)e^{2L(t-s)}J.
$$
The potential term requires special care. Ordinary spatial mollification of a shock-supported correction would erase it. On a compact time slab put $V=R^2/2$ and
$V_j(z)=\sup_w(V(w)-j\,d_{\rm spacetime}(z,w))$.
These Lipschitz functions decrease to $V$ by upper semicontinuity. They may further be uniformly smoothed to within $1/j$ by convolution after extension. Replace $V$ by $V_j$ in the action. Then **any** sequence with initial map $F$ and value within $o(1)$ of the new infimum converges to $Y$ in the displayed mean-square path distance.

Here are the details, which avoid compactness assumptions on the spatial derivatives of the label maps. Omit smoothing errors of size at most $(t-s)/j$. For individual particles with varying starts in the compact torus, bounded-above action with endpoint terms bounds kinetic energy uniformly. Thus subsequences converge uniformly with weakly converging velocities in lifts. For paths $x_j\to x$, first compare $V_j$ to fixed $V_k$ for $j\ge k$, then take $k\to\infty$. This yields the lower limit inequality for the corrected action by weak lower semicontinuity of kinetic energy. Its limiting value is nonnegative by (1). It follows by contradiction that particle costs are uniformly bounded below by $-o(1)$, and for each fixed path distance $\eta>0$ from the exact flow of the same start, bounded below by a strictly positive constant for large $j$ (use continuity of the exact flow in the start and uniqueness of zero cost). The exact map has approximate cost at most zero before smoothing. Integrating the two bounds gives vanishing label measure at distance $\ge\eta$, hence the asserted convergence by bounded diameter.

The benchmark is thus achieved by a time-directed map action computable from the free envelope. The method suggests replacing the kinetic defect by a convex Hamiltonian defect for other models. The one-sided inequality ensuring a unique semigroup would require a separate argument there.
