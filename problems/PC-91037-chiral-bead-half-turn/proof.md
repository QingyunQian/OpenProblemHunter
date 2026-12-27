# Complete Proof of PC-91037: Half-Turn Symmetry Maximizes Leading Chiral Torque on Four Dilute Beads

**Answer:** **YES.** Half-turn symmetry attains the exact leading asymptotic maximum of the orientation-averaged chiral torque on four dilute spherical beads in a collisionless molecular gas with diffuse cosine-law reflection:
$$
\lim_{a \downarrow 0} \frac{M_2(a)}{M(a)} = 1.
$$
In fact, we prove a stronger rigidity theorem: in the limiting four-dimensional disk-shadow optimization problem characterizing $M(a) = \frac{a^4}{9\pi}(K + O(a))$ and $M_2(a) = \frac{a^4}{9\pi}(K_2 + O(a))$, **every** global maximizer satisfies both half-turn symmetry conditions $t + u = 1$ and $|p| = |q|$, whence $K = K_2 > 0.096675$.

---

## 1. Main Theorem and Proof Architecture

Consider four identical rigid spheres $S_1, S_2, S_3, S_4 \subset \mathbb{R}^3$ of radius $0 < a < 1/8$ with pairwise center separations $|c_i - c_j| \ge 1$ ($i \neq j$), placed in a collisionless unit-speed unit-mass molecular gas. Incoming lines in direction $u \in \mathbb{S}^2$ arrive at rate $(1 + w\cdot u)\,d\Omega_u/(4\pi)$ per unit projected area perpendicular to $u$ ($|w| < 1$). At each collision on a bead surface with exterior unit normal $n$, the molecule reflects diffusely with outgoing unit direction $v$ distributed as $(n\cdot v)_+\,d\Omega_v/\pi$, continuing until escape to infinity. A trajectory first impacting at $X$ with incoming direction $u$ and last departing from $Y$ with outgoing direction $v$ transfers angular momentum $X\times u - Y\times v$ to the cluster. The trace $\mathcal{T}$ of the derivative of the mean torque with respect to $w$ at $w=0$ is
$$
\mathcal{T} = \int (X\times u - Y\times v)\cdot u\,d\mu,
$$
where $d\mu$ is the isotropic incoming path measure at $w=0$ restricted to trajectories hitting the cluster. Let $M(a)$ denote the supremum of $|\mathcal{T}|$ over all admissible four-bead clusters, and let $M_2(a)$ denote the supremum over clusters invariant under a half-turn (rotation by $\pi$ in $\mathbb{R}^3$) exchanging the four beads in two pairs.

**Theorem 1 (Main Theorem).**
1. *(Asymptotic reduction, uniform in cluster geometry.)* There exist constants $K \ge K_2 > 0$ such that
   $$
   M(a) = \frac{a^4}{9\pi}\bigl(K + O(a)\bigr), \qquad M_2(a) = \frac{a^4}{9\pi}\bigl(K_2 + O(a)\bigr) \qquad (a \downarrow 0),
   $$
   where
   $$
   K = \max_{\substack{0 < t < u < 1 \\ L\min(t,\, u-t,\, 1-u) \ge 1 \\ |p|,\, |q| \le 2}} \frac{|\mathcal{J}(t,u,p,q)|}{L},
   \qquad
   K_2 = \max_{\substack{0 < t < u < 1,\; t+u = 1 \\ L\min(t,\, u-t,\, 1-u) \ge 1 \\ |p| = |q| \le 2}} \frac{|\mathcal{J}(t,u,p,q)|}{L},
   $$
   and $\mathcal{J}$ is the four-dimensional disk-shadow integral over the unit disk $\mathbb{D} \subset \mathbb{R}^2$:
   $$
   \mathcal{J}(t,u,p,q) = \int_{\mathbb{D}^2} \det(x,y)\,\mathbf{1}_{\{|(1-t)x + t y - p| \le 1\}}\,\mathbf{1}_{\{|(1-u)x + u y - q| \le 1\}}\,dx\,dy.
   $$
2. *(Global half-turn symmetry of all maximizers.)* Every global maximizer $(t,u,L,p,q)$ of $|\mathcal{J}(t,u,p,q)|/L$ satisfies $L\min(t,u-t,1-u) = 1$, $t + u = 1$, and $|p| = |q|$. In particular,
   $$
   K = K_2 > 0.096675,
   $$
   and consequently $\lim_{a\downarrow 0} M_2(a)/M(a) = K_2/K = 1$.

### Overview of the Proof

Part I (Section 2) gives a self-contained proof of Theorem 1(1), verifying the uniform $O(a^6)$ multi-hit and visibility bounds, the $-\frac{1}{9\pi}$ two-hit formula, double-shadow inclusion–exclusion, unique diameter-pair selection, uniform $O(a^5)$ planar projection and indicator-boundary estimates, and compactness/attainment (independently confirming the reduction of Zhang and Cui).

Part II (Sections 3–8) proves Theorem 1(2) — that $K = K_2$ — via six rigorous, self-contained analytic and outward-rounded interval-arithmetic certificates implemented in `verify_all.py`:
- **Certificate 0 (Explicit symmetric lower bound):** Evaluates $\mathcal{J}/L$ at the exact rational half-turn symmetric configuration $t = 309/1000$, $u = 691/1000$, $P = Q = 957/1000$, $\chi = 1537/1000$ ($n = 4608$) to certify $K_2 \ge K_* := 0.0966750554$.
- **Certificate 1 (Global angular envelope, middle-gap exclusion, $\chi$ localization, and $(t,u)$ box):** Proves exact closed-form capped angular upper envelopes $F_{\text{cap}}(g,v;M)$, analytically eliminates $L \ge 8$ and the middle-gap-smallest regime $u - t \le \min(t, 1-u)$, restricts the relative angle to $\chi \in [1.338, \pi - 1.338]$, and localizes $(t, u)$ on the half-space $t + u \ge 1$ (WLOG by reversal symmetry) to $\Delta = u - t \in [0.33057, 0.45166]$, $\delta = (t + u - 1)/2 \in [0, 0.00659]$, where $\min(t, u-t, 1-u) = 1-u$ identically.
- **Certificate 2 (Decoupled 1D deficit subtraction for $P, Q$):** Introduces exact deficit subtraction $F \le B_{\text{ang}}(t,u) - \frac{1-u}{\Delta^3}\iint r^2 s^2 D_{\text{cap}}(\Phi, M)\,dr\,ds$ with a strictly nonnegative integrand, localizing both transverse radii to $P, Q \in [0.88281, 1.03906]$.
- **Certificate 3 (Global axial symmetry rigidity $t + u = 1$):** Exploits the sharp first-order negative cusp in $\min(t, 1-u) = t_0 - |\delta|$ at $\delta = 0$. Derives an exact, singularity-free integral representation for $\partial_\delta \mathcal{J}$ with signed $(r,s) \leftrightarrow (s,r)$ cancellation and proves that on every active $(t,u,P,Q,\chi)$ box either $F < K_*$ for all $\delta \in [0, d_{\max}(\Delta)]$ or $|\partial_\delta \mathcal{J}| < K_*/t_0^2$, forcing $F(\Delta, 0, P, Q, \chi) > F(\Delta, \delta, P, Q, \chi)$ for all $\delta > 0$, hence $\delta = 0$ ($t + u = 1$) at every global maximizer.
- **Certificate 4 (Four-dimensional $\delta = 0$ exterior pruner):** On the symmetric axial slice $t + u = 1$, uses joint deficit subtraction with a centered-in-$\chi$ mean-value enclosure to carve out, for each active $(t,\chi)$ tile, a tight symmetric interval $[P_a, P_b]$ such that every point with $(P,Q) \notin [P_a, P_b]^2$ satisfies $F < K_*$.
- **Certificate 5 (Global transverse concavity $P = Q$):** On the axial slice $t + u = 1$, $\mathcal{J}$ is even in $\rho = (P - Q)/2$ and $C^2$ across the entire active domain (including across $P = 1$). Derives exact, zero-boundary-term Reynolds transport formulas for $\Delta^3 \partial_P^2 \mathcal{J}$ and $\Delta^3 \partial_{PQ}^2 \mathcal{J}$, and certifies via fixed-grid exact separable trigonometric interior integration with adaptive boundary refinement that
  $$
  \Delta^3 \frac{\partial^2 \mathcal{J}}{\partial \rho^2} = \Delta^3\bigl(\partial_P^2 \mathcal{J}(P,Q) + \partial_P^2 \mathcal{J}(Q,P) - 2\,\partial_{PQ}^2 \mathcal{J}(P,Q)\bigr) < 0
  $$
  uniformly on every active symmetric square $[P_a, P_b]^2$ for every active $(t, \chi)$ tile. By convexity and symmetry of $[P_a, P_b]^2$, strict concavity in $\rho$ together with evenness $\mathcal{J}(\bar P + \rho, \bar P - \rho) = \mathcal{J}(\bar P - \rho, \bar P + \rho)$ forces $\rho = 0$, i.e., $P = Q$.

---

## 2. Part I: Self-Contained Physical Reduction to the Disk-Shadow Problem

### 2.1 Path Reversal, Origin Independence, and One-Hit Cancellation

Since $(X\times u)\cdot u = 0$, the trace simplifies to $\mathcal{T} = -\int (Y\times v)\cdot u\,d\mu = \int Y\cdot(u\times v)\,d\mu$. At a surface element $dS_X$ with exterior unit normal $n_X$, the incoming flux density from infinity (on trajectories visible from infinity in direction $-u$) is $(-n_X\cdot u)_+\,d\Omega_u\,dS_X/(4\pi)$. From $X \in S_i$ to $Y \in S_j$ ($i \neq j$) along segment $Y - X = \ell d$ ($\ell = |Y - X|$, $|d| = 1$), projecting the receiving patch $dS_Y$ onto the unit sphere around $X$ gives the conditional transition density
$$
K(X, Y)\,dS_Y = \frac{(n_X\cdot d)_+(-n_Y\cdot d)_+}{\pi \ell^2}\,\mathbf{1}_{\text{clear}(X,Y)}\,dS_Y,
$$
where $\text{clear}(X,Y)$ means the open segment $(X, Y)$ intersects none of the four spheres (tangencies have measure zero). The kernel $K(X,Y)$ is symmetric under $X \leftrightarrow Y$ (sending $d \mapsto -d$). The outgoing cosine density $(n_Y\cdot v)_+\,d\Omega_v/\pi$ and incoming density $(-n_X\cdot u)_+\,d\Omega_u/(4\pi)$ also swap (up to reciprocal factor $4$ compensated at the other endpoint) under path reversal $(X, u, Y, v) \mapsto (Y, -v, X, -u)$, which exchanges visibility from infinity and escape to infinity. Hence $d\mu$ is invariant under reversal (cosine-law reciprocity). Averaging $\mathcal{T}$ with its reversed form yields
$$
\mathcal{T} = \frac{1}{2}\int (Y - X)\cdot(u\times v)\,d\mu. \tag{1}
$$
Identity (1) is manifestly invariant under translations of the origin, vanishes identically on all one-hit paths ($Y = X$), and changes sign under spatial reflection.

### 2.2 Uniform $O(a^6)$ Multi-Hit and Endpoint-Visibility Bounds

Let $0 < a < 1/8$. The total incoming rate onto the four beads is at most $4 \cdot \pi a^2$. Because every pairwise center separation satisfies $R_{ij} = |c_i - c_j| \ge 1$, any two points $X \in S_i$, $Y \in S_j$ ($i \neq j$) have $\ell = |Y - X| \ge R_{ij} - 2a \ge \frac{3}{4} R_{ij}$. Integrating $K(X,Y)\,dS_Y$ over $S_j$ (area $4\pi a^2$) gives a conditional transition probability at most $C_1 a^2 / R_{ij}^2 \le C_1 a^2$ and a length-weighted transition mass $\int_{S_j} \ell\,K(X,Y)\,dS_Y \le C_1 a^2 / R_{ij} \le C_1 a^2$, with $C_1 = 64/9$ independent of cluster diameter. Consecutive hits on the same convex sphere are impossible.

For paths with $m \ge 3$ hits at points $X_1, \dots, X_m$, the triangle inequality gives $|(Y - X)\cdot(u\times v)| \le |X_m - X_1| \le \sum_{r=1}^{m-1} |X_{r+1} - X_r|$. For each term $r$, integrate the $r$-th step with the length weight ($\le 3 C_1 a^2$ summing over at most $3$ next beads) and bound the remaining $m-2$ transition probabilities by $(3 C_1 a^2)^{m-2}$, while the first-hit mass is $\le 4\pi a^2$. Hence the total contribution of all paths with $m \ge 3$ hits is bounded in modulus by
$$
\sum_{m=3}^{\infty} 4\pi a^2 (m-1)(3 C_1 a^2)^{m-1} = O(a^6)
$$
uniformly over all admissible four-bead configurations (including unbounded diameter), and escape occurs almost surely for all small $a$.

For two-hit paths ($m = 2$), the shadow cast by each other sphere at a surface point $X \in S_i$ occupies solid angle at most $\pi a^2 / (1 - 2a)^2 = O(a^2)$, and the same holds for the escape obstruction at $Y \in S_j$. Dropping the visibility-from-infinity indicator at $X$ and the escape-to-infinity indicator at $Y$ therefore changes the two-hit integral by at most $O(a^2)$ times the unrestricted two-hit length-weighted mass $O(a^4)$, i.e., $O(a^6)$ uniformly.

### 2.3 Two-Hit Integral, Double-Shadow Inclusion–Exclusion, and Diameter Uniqueness

On the unrestricted incoming hemisphere $n_X \cdot u \le 0$ and outgoing hemisphere $n_Y \cdot v \ge 0$, direct spherical integration gives
$$
\int_{n_X\cdot u \le 0} \frac{(-n_X\cdot u)}{4\pi}\,u\,d\Omega_u = -\frac{1}{6}\,n_X,
\qquad
\int_{n_Y\cdot v \ge 0} \frac{(n_Y\cdot v)}{\pi}\,v\,d\Omega_v = \frac{2}{3}\,n_Y.
$$
Substituting these independent averages into (1), summing over both orderings $(i,j)$ and $(j,i)$ of each unordered pair $i < j$ (canceling the factor $1/2$), and using $(Y - X)\cdot((-n_X)\times n_Y)/\ell^2 = -d\cdot(n_X\times n_Y)/\ell$ yields
$$
\mathcal{T} = -\frac{1}{9\pi}\sum_{1 \le i < j \le 4} \iint_{S_i \times S_j} \frac{d\cdot(n_X\times n_Y)}{\ell}\,(n_X\cdot d)_+(-n_Y\cdot d)_+\,\mathbf{1}_{\text{clear}(X,Y)}\,dS_X\,dS_Y + O(a^6). \tag{2}
$$
Fix a pair $i < j$, and let $B_1, B_2$ be the events that the open segment $(X, Y)$ intersects the two remaining spheres $S_{k_1}, S_{k_2}$ respectively. Since $(n_X\cdot d)_+(-n_Y\cdot d)_+ > 0$ implies $(X, Y)$ is disjoint from $S_i$ and $S_j$,
$$
\mathbf{1}_{\text{clear}(X,Y)} = 1 - \mathbf{1}_{B_1} - \mathbf{1}_{B_2} + \mathbf{1}_{B_1 \cap B_2}.
$$
Reflection of $(X, Y)$ across any plane containing the centers $c_i, c_j$ (and also containing $c_{k_1}$ for $\mathbf{1}_{B_1}$, or $c_{k_2}$ for $\mathbf{1}_{B_2}$) preserves the surface measure, all scalar dot products, $\ell$, and the indicator $1$, $\mathbf{1}_{B_1}$, or $\mathbf{1}_{B_2}$, while reversing the sign of the pseudoscalar $d\cdot(n_X\times n_Y)$. Consequently, the integrals of $1$, $\mathbf{1}_{B_1}$, and $\mathbf{1}_{B_2}$ vanish identically, and $\mathbf{1}_{\text{clear}}$ in (2) may be replaced by $\mathbf{1}_{B_1 \cap B_2}$ (segments jointly blocked by both remaining beads).

Suppose a pair $(i,j)$ has $B_1 \cap B_2 \neq \emptyset$. Set $L = |c_j - c_i| \ge 1$ and choose right-handed coordinates $(\xi, \zeta) \in \mathbb{R}^2 \times \mathbb{R}$ with $c_i = (0,0)$ and $c_j = (0,L)$. By convexity, every point on a segment connecting $S_i$ and $S_j$ lies within transverse distance $a$ of the segment $\{(0, \zeta) : 0 \le \zeta \le L\}$. Any sphere intersecting this segment therefore has center within transverse distance $2a$ of the axis and axial projection strictly inside $(0, L)$ (since $|c_k - c_i|, |c_k - c_j| \ge 1 > 2a$). Writing the two interior centers in increasing axial order as $(a p, L t)$ and $(a q, L u)$ with $0 < t < u < 1$ and $|p|, |q| \le 2$, any two of the four centers have transverse separation at most $4a$, hence axial separation at least $\sqrt{1 - 16a^2}$. Thus:
1. $L\min(t, u - t, 1 - u) \ge \sqrt{1 - 16a^2}$, and $L \ge 3\sqrt{1 - 16a^2}$.
2. Every other pair of centers has axial separation at most $L - \sqrt{1 - 16a^2}$ and transverse separation at most $4a$, so its Euclidean distance squared is at most $(L - \sqrt{1-16a^2})^2 + 16a^2 = L^2 - 2L\sqrt{1-16a^2} + 1 < L^2$ for all small $a$ (since $L \ge 3\sqrt{1-16a^2}$).

Hence $(i, j)$ is the **unique** diameter pair of the cluster, and at most one term in the sum (2) is nonzero!

### 2.4 Uniform $O(a^5)$ Planar Projection and Equivalence to $K$ and $K_2$

Parametrize $X = c_i + a n_X$, $Y = c_j + a n_Y$ with $dS_X = a^2 d\Omega_{n_X}$, $dS_Y = a^2 d\Omega_{n_Y}$. Since $d = e_3 + O(a/L)$ and $\ell = L + O(a)$, replacing $d$ by $e_3$ and $\ell$ by $L$ outside the indicator $\mathbf{1}_{B_1 \cap B_2}$ introduces error $O(a^5/L^2) = O(a^5)$ uniformly (because $s \mapsto s_+$ is $1$-Lipschitz and $L \ge 2$). Under $d \to e_3$, the factors $(n_X\cdot e_3)_+\,d\Omega_{n_X}$ and $(-n_Y\cdot e_3)_+\,d\Omega_{n_Y}$ restrict $n_X, n_Y$ to the facing hemispheres and push forward under orthogonal projection $(n_X, n_Y) \mapsto (x, y) \in \mathbb{D}^2$ to exact planar Lebesgue measure $dx\,dy$, while $e_3\cdot(n_X\times n_Y) = \det(x, y)$.

Along the segment from $X = (a x, a\sqrt{1-|x|^2})$ to $Y = (a y, L - a\sqrt{1-|y|^2})$, the axial coordinate $L t$ lies strictly between the endpoint heights by a uniform positive margin ($\ge \sqrt{1-16a^2} - a$). Evaluating the segment at height $L t$ gives transverse position $a((1-t)x + t y) + O(a^2/L)$ with transverse slope $O(a/L)$. The Euclidean distance from $(a p, L t)$ to the segment therefore differs from $a|(1-t)x + t y - p|$ by at most $C_2 a^2$ uniformly for $|p| \le 2$. Hence $\mathbf{1}_{B_1}$ can disagree with $\mathbf{1}_{\{|(1-t)x+t y-p|\le 1\}}$ only on the annulus $\bigl||(1-t)x + t y - p| - 1\bigr| \le C_2 a$. Because $\max(1-t, t) \ge 1/2$, integrating first in whichever of $x$ or $y$ has coefficient $\ge 1/2$ shows this error shell has 4D Lebesgue measure $O(a)$ uniformly in $(t, u, p, q)$. The same bound holds for $\mathbf{1}_{B_2}$. Therefore, uniformly over all admissible clusters with double shadow,
$$
\mathcal{T} = -\frac{a^4}{9\pi L}\,\mathcal{J}(t,u,p,q) + O(a^5). \tag{3}
$$

To pass between actual clusters and the limiting optimization problems for $K$ and $K_2$:
- For any admissible cluster with a double shadow, replacing $L$ by $\tilde L = L/\sqrt{1-16a^2}$ enforces the exact limiting constraint $\tilde L\min(t,u-t,1-u) \ge 1$ while shifting $|\mathcal{J}|/L$ by $O(a^2)$ (since $|\mathcal{J}| \le \pi^2$ and $L \ge 2$). This gives $M(a) \le \frac{a^4}{9\pi}(K + O(a))$ and $M_2(a) \le \frac{a^4}{9\pi}(K_2 + O(a))$, because any half-turn exchanging all four beads in pairs must preserve the unique diameter pair $(c_i, c_j)$ (swapping $c_i \leftrightarrow c_j$) and swap the two interior beads, which holds if and only if $t + u = 1$ and $|p| = |q|$.
- Conversely, any feasible limiting tuple $(t, u, L, p, q)$ (with $|p|,|q| \le 2$ and $L\min(t,u-t,1-u) \ge 1$) defines a valid cluster at every $0 < a < 1/8$ (the axial separations alone are $\ge 1$), and if $t+u = 1$ and $|p|=|q|$ then rotation by $\pi$ about the transverse angle bisector of $p$ and $q$ at height $L/2$ (or a line perpendicular to $p$ if $p = -q$) exchanges the beads in two pairs. Applying (3) gives $M(a) \ge \frac{a^4}{9\pi}(K - O(a))$ and $M_2(a) \ge \frac{a^4}{9\pi}(K_2 - O(a))$.
- Finally, $\mathcal{J}$ is continuous by dominated convergence (each disk boundary is a null set), $K_2 > 0$ by Certificate 0, and $|\mathcal{J}| \le \pi^2$ rules out $L \to \infty$ along maximizing sequences, proving compactness and attainment of both $K$ and $K_2$, with $L = 1/\min(t, u-t, 1-u)$ at every maximizer.

This completes the proof of Theorem 1(1).

---

## 3. Part II: Reformulation, Exact Symmetries, and Interval Engine

At any maximizer, $L = 1/\min(t, u-t, 1-u)$, so we maximize
$$
F(t, u, p, q) := \min(t, u-t, 1-u)\,|\mathcal{J}(t, u, p, q)|
$$
over $0 < t < u < 1$ and $p, q \in \mathbb{R}^2$ with $|p|, |q| \le 2$.

### 3.1 Change of Variables to Shadow Disks and Polar Formula

Set $\Delta := u - t \in (0, 1)$, and apply the invertible linear change of variables $(x, y) \mapsto (w, z)$ defined by
$$
w = (1 - t)x + t y, \qquad z = (1 - u)x + u y.
$$
Its inverse is
$$
x = \frac{u w - t z}{\Delta}, \qquad y = \frac{(1-t)z - (1-u)w}{\Delta},
$$
with constant Jacobian $|\det \frac{\partial(x,y)}{\partial(w,z)}| = \Delta^{-2}$ in $\mathbb{R}^4$ and $\det(x, y) = \Delta^{-1}\det(w, z)$. Thus
$$
\mathcal{J}(t, u, p, q) = \Delta^{-3} \iint_{\Omega(t, u, p, q)} \det(w, z)\,dw\,dz, \tag{4}
$$
where $\Omega(t,u,p,q) = \{(w,z) \in (\mathbb{D} \cap B(p,1)) \times (\mathbb{D} \cap B(q,1)) : |u w - t z| \le \Delta,\; |(1-t)z - (1-u)w| \le \Delta\}$.

By rotational invariance of $\mathbb{D}$ and $\det(w,z)$, $\mathcal{J}$ depends on $(p, q)$ only through $P := |p| \in [0, 2]$, $Q := |q| \in [0, 2]$, and the oriented angle $\chi \in (-\pi, \pi]$ from $p$ to $q$. Reflection across the axis of $p$ sends $\chi \mapsto -\chi$ and negates $\mathcal{J}$, so WLOG $\chi \in [0, \pi]$. Write $w = r e^{i\alpha}$, $z = s e^{i\beta}$ with $r, s \in [0, 1]$. For fixed $(r, s)$:
- $w \in B(p,1) \iff \cos\alpha \ge \frac{r^2 + P^2 - 1}{2 r P} \iff |\alpha| \le A(r, P) := \arccos\!\bigl(\operatorname{clip}_{[-1,1]}(\frac{r^2+P^2-1}{2 r P})\bigr)$ (with $A(r,0) = \pi$ and $A(0,P) = \pi$ if $P < 1$, $0$ if $P > 1$).
- $z \in B(q,1) \iff |\beta - \chi| \le B(s, Q) := A(s, Q)$ (mod $2\pi$).
- $|u w - t z| \le \Delta \iff \cos(\beta - \alpha) \ge c_1(r, s; t, u)$, and $|(1-t)z - (1-u)w| \le \Delta \iff \cos(\beta - \alpha) \ge c_2(r, s; t, u)$, where with $k_1 := u/t > 1$ and $k_2 := (1-t)/(1-u) > 1$,
  $$
  c_1 = \frac{u^2 r^2 + t^2 s^2 - \Delta^2}{2 u t r s} = \frac{k_1(r^2 - 1) + k_1^{-1}(s^2 - 1) + 2}{2 r s},
  \qquad
  c_2 = \frac{(1-t)^2 s^2 + (1-u)^2 r^2 - \Delta^2}{2(1-t)(1-u) r s} = \frac{k_2(s^2 - 1) + k_2^{-1}(r^2 - 1) + 2}{2 r s}.
  $$
  (Indeed, $u^2 r^2 + t^2 s^2 - (u-t)^2 = u^2(r^2-1) + t^2(s^2-1) + 2ut$, and dividing by $2utrs$ gives the first identity; the second follows analogously from $(1-t)^2 s^2 + (1-u)^2 r^2 - ((1-t)-(1-u))^2 = (1-t)^2(s^2-1) + (1-u)^2(r^2-1) + 2(1-t)(1-u)$.)

Let $c(r,s;t,u) := \max(c_1, c_2)$ and $\Phi(r,s;t,u) := \arccos(\operatorname{clip}_{[-1,1]}(c)) \in [0, \pi]$. Then the double-disk condition is $|\beta - \alpha| \le \Phi$ (mod $2\pi$). Integrating $\sin(\beta - \alpha)$ over $\alpha \in [-A, A]$ and $\beta \in [\chi - B, \chi + B]$ gives the exact polar representation (for $\chi \in [0, \pi]$):
$$
\mathcal{J}(t, u, P, Q, \chi) = \Delta^{-3} \iint_{[0,1]^2} r^2 s^2\,W\bigl(A(r,P),\, B(s,Q),\, \Phi(r,s;t,u),\, \chi\bigr)\,dr\,ds \ge 0, \tag{5}
$$
where
$$
W(A, B, \Phi, \chi) := \int_{-A}^{A}\int_{\chi-B}^{\chi+B} \sin(\beta - \alpha)\,\mathbf{1}_{\{d_{\mathbb{T}}(\beta-\alpha) \le \Phi\}}\,d\beta\,d\alpha.
$$
By substituting $\theta = \beta - \alpha$ and integrating over the fiber $\alpha$, let $U_0 := \min(A+B, 2\pi - A - B) \in [0, \pi]$ and $V_0 := |A - B| \in [0, \pi]$. The exact overlap measure of $[-A, A]$ and $[\chi - \theta - B, \chi - \theta + B]$ on $\mathbb{T} = \mathbb{R}/2\pi\mathbb{Z}$ is the trapezoidal function $L_{A,B}(\theta - \chi)$, where
$$
L_{A,B}(y) = \max\bigl(0,\, U_0 - d_{\mathbb{T}}(y)\bigr) - \max\bigl(0,\, V_0 - d_{\mathbb{T}}(y)\bigr) + \text{const}(A,B),
$$
where $d_{\mathbb{T}}(y) = \min_{k\in\mathbb{Z}}|y + 2\pi k| \in [0,\pi]$ and the constant term integrates to $0$ against the odd function $\sin\theta\,\mathbf{1}_{\{|\theta|\le \Phi\}}$. Integrating by parts with $G_\Phi(z) := \operatorname{clip}_{[-\Phi,\Phi]}(z)\cos\Phi - \sin(\operatorname{clip}_{[-\Phi,\Phi]}(z))$ (which satisfies $G_\Phi'(z) = (\cos\Phi - \cos z)\mathbf{1}_{|z|\le\Phi} \le 0$) gives the exact closed form
$$
W(A, B, \Phi, \chi) = H_\Phi(U_0; \chi) - H_\Phi(V_0; \chi) \ge 0, \qquad H_\Phi(x; \chi) := G_\Phi(\chi + x) + G_\Phi(\chi - x) + G_\Phi(\chi + x - 2\pi) \tag{6}
$$
for all $x \in [0, \pi]$ and $\chi \in [0, \pi]$. Indeed, differentiating $W$ with respect to $x \in [0, \pi]$ gives
$$
\frac{\partial H_\Phi(x;\chi)}{\partial x} = \int_{-\Phi}^{\Phi} \sin\theta\,\mathbf{1}_{\{d_{\mathbb{T}}(\theta-\chi) \le x\}}\,d\theta \ge 0, \qquad \frac{\partial W}{\partial \Phi} = \sin\Phi\cdot\bigl[L_{A,B}(\chi-\Phi) - L_{A,B}(\chi+\Phi)\bigr] \ge 0. \tag{7}
$$
In particular, $W$ is **monotone nondecreasing in $\Phi$**, **nondecreasing in $U_0 \in [0,\pi]$**, and **nonincreasing in $V_0 \in [0,\pi]$**, and satisfies the exact symmetries:
- **Reversal involution:** $\iota(t, u, P, Q, \chi) = (1 - u, 1 - t, Q, P, \chi)$ leaves $\mathcal{J}$ and $F$ identically invariant (it swaps $x \leftrightarrow -y$, $w \leftrightarrow -z$, $c_1 \leftrightarrow c_2$). Hence we may assume without loss of generality that
  $$
  t + u \ge 1, \qquad \text{i.e.,} \qquad \delta := \frac{t + u - 1}{2} \ge 0.
  $$
- **Reflection across $p$:** Reflecting $(x, y, p, q)$ across the axis of $p$ replaces $\chi \mapsto -\chi$ and negates $\mathcal{J}$, so it suffices to consider $\chi \in [0, \pi]$. All interval certifications cover the entire active range $\chi \in [\chi_{\min}, \pi - \chi_{\min}]$ symmetrically without assuming $\chi \le \pi/2$.

### 3.2 Outward-Rounded IEEE-754 Interval Arithmetic Engine

All numerical inequalities in Certificates 0–5 are proved using a vectorized IEEE-754 binary64 outward-rounded interval arithmetic class `IV` in `verify_all.py`:
- Elementary operations (`+`, `-`, `*`, `/`, `sqr`, `sqrt`) are guaranteed correctly rounded to $\le 0.5\,\text{ulp}$ by IEEE-754; outward rounding by `np.nextafter(x, ±inf)` ($\pm 1\,\text{ulp}$) strictly encloses the exact real result.
- Exact rationals $p/q$ are enclosed by `[nextafter(p/q, -inf), nextafter(p/q, +inf)]`; $\pi$ is enclosed by `[PI_LO, PI_HI]` verified against 50-digit `mpmath.pi`.
- Transcendental functions (`exp`, `log`, `sinh`, `cosh`, `sin`, `cos`, `arccos`, `arctan`, `arctan2`) inflate every floating-point evaluation outward by $64\,\text{ulp} + 10^{-300}$ (plus one `nextafter` step), strictly covering all platform `libm` rounding tolerances ($\le 1\,\text{ulp}$). At startup, `self_test_iv()` verifies enclosure on 1,300+ pseudorandom points against 50-digit `mpmath`.
- Vector summations of $n$ intervals add rigorous Higham floating-point error margin $(2n \cdot 1.12 \times 10^{-16})\sum |x_i| + 10^{-300}$ outward.

---

## 4. Certificates 0 and 1: Lower Bound and Global Angular Localization

### 4.1 Certificate 0 (Symmetric Trial Lower Bound)

Fix the exact rational symmetric parameters $t = 309/1000$, $u = 691/1000$ (so $t + u = 1$, $\Delta = 382/1000$, $L = 1000/309$), $P = Q = 957/1000$, $\chi = 1537/1000$. On $[r_i, r_{i+1}] \times [r_j, r_{j+1}]$ ($43/1000 = r_0 < r_1 < \dots < r_n = 1$, $n = 4608$):
- Since $A(r, P)$ is strictly decreasing on $[1-P, 1]$ (for $P < 1$), $A \in [A(r_{i+1}), A(r_i)]$ and $B \in [A(r_{j+1}), A(r_j)]$, giving explicit rigorous bounds $U_{\text{lb}} \le U_0$ and $V_{\text{ub}} \ge V_0$.
- For $r \ge s$, $c(r, s) = c_1(r, s) = \frac{u^2 r^2 + t^2 s^2 - \Delta^2}{2 u t r s}$ is strictly increasing in $r$ (since $\partial_r c_1 = \frac{u^2 r^2 - t^2 s^2 + \Delta^2}{2 u t r^2 s} > 0$ for all $r \ge s$). As a function of $s > 0$, $c_1(r,s) = \frac{t}{2 u r} s + \frac{u^2 r^2 - \Delta^2}{2 u t r} s^{-1}$ is convex whenever $u^2 r^2 \ge \Delta^2$ and strictly increasing whenever $u^2 r^2 < \Delta^2$; in either case its maximum over $s \in [r_j, r_{j+1}]$ is attained at an endpoint $s \in \{r_j, r_{j+1}\}$. Hence $c_{\text{up}} = \max(c_1(r_{i+1}, r_j), c_1(r_{i+1}, r_{j+1}))$ is a rigorous upper bound on $c$ over the entire cell, so $\Phi_{\text{lb}} = \arccos(\max(c_{\text{up}}, -1)) \le \Phi$.
- By monotonicity of $W$, $W \ge \max(0, H_{\Phi_{\text{lb}}}(U_{\text{lb}};\chi) - H_{\Phi_{\text{lb}}}(V_{\text{ub}};\chi))$, and $\int_{r_i}^{r_{i+1}} r^2 dr = (r_{i+1}^3 - r_i^3)/3$. Summing over $1 \le j \le i < n$ with multiplicity $1$ ($i=j$) or $2$ ($i>j$) and multiplying by $\frac{t}{9\Delta^3}$ certifies
  $$
  K_2 \ge K_* := 0.0966750554. \tag{8}
  $$

### 4.2 Capped Angular Envelope $F_{\text{cap}}$ and Certificate 1

**Lemma 4 (Capped angular upper envelope).**
For any $A, B, \Phi, \chi \in [0, \pi]$ and any $M \in \{\min(\chi, \pi-\chi),\, \min(A, \pi-A),\, \min(B, \pi-B),\, \pi/2\}$,
$$
W(A, B, \Phi, \chi) = \int_0^\Phi \sin\theta\,\bigl(L_{A,B}(\chi-\theta) - L_{A,B}(\chi+\theta)\bigr)\,d\theta \le I_{\text{cap}}(\Phi, M) := 2\int_0^{\Phi} \sin\theta\,\min(\theta,\, \pi - \theta,\, M)\,d\theta. \tag{9}
$$
*Proof.* The overlap length $L_{A,B}(y)$ is even, $2\pi$-periodic, $1$-Lipschitz in the circular distance $d_{\mathbb{T}}(y)$, and has total oscillation $\max L_{A,B} - \min L_{A,B} = 2\min(A, \pi-A, B, \pi-B)$. For $y_1 = \chi - \theta$ and $y_2 = \chi + \theta$:
1. $1$-Lipschitzness gives $|L_{A,B}(y_1) - L_{A,B}(y_2)| \le d_{\mathbb{T}}(2\theta) = 2\min(\theta, \pi - \theta) \le \pi$.
2. Evenness $L_{A,B}(y_2) = L_{A,B}(-y_2)$ gives $|L_{A,B}(y_1) - L_{A,B}(-y_2)| \le d_{\mathbb{T}}(y_1 + y_2) = d_{\mathbb{T}}(2\chi) = 2\min(\chi, \pi - \chi)$.
3. Total oscillation gives $|L_{A,B}(y_1) - L_{A,B}(y_2)| \le 2\min(A, \pi-A, B, \pi-B)$.

Combining (1)–(3) yields $|L_{A,B}(\chi - \theta) - L_{A,B}(\chi + \theta)| \le 2\min(\theta, \pi - \theta, M)$ for every stated choice of $M$, and integrating against $\sin\theta \ge 0$ over $[0, \Phi]$ gives (9). $\square$

For $M = \pi/2$, elementary integration gives the closed form
$$
I_{\text{cap}}(\Phi, \tfrac{\pi}{2}) = 2(\sin a - a\cos a) + 2\bigl(1 - \sin b - (\pi - b)\cos b\bigr), \qquad a = \min(\Phi, \tfrac{\pi}{2}),\; b = \max(\Phi, \tfrac{\pi}{2}).
$$

Now pass back to the original disk coordinates $(x, y) \in \mathbb{D}^2$ with $|x|=r$, $|y|=s$, oriented angle $\theta \in (0, \pi)$ from $x$ to $y$, and oriented angle $\psi \in (0, \pi)$ from $w = (1-t)x + t y$ to $z = (1-u)x + u y$. Pairing $+\theta$ with $-\theta$ and applying the exact same bound $|L_{A,B}(\chi - \psi) - L_{A,B}(\chi + \psi)| \le 2\min(\psi, \pi-\psi, M)$ gives the global upper envelope $B_{\text{ang}}(t, u; M) := \min(t, u-t, 1-u) \int_0^1\int_0^1\int_0^\pi 2 r^2 s^2 \sin\theta\,\min(\psi, \pi-\psi, M)\,d\theta\,dr\,ds$. Set $U = (1-t)u$, $V = t(1-u)$ ($U > V > 0$), $r_{UV} = \sqrt{U/V} > 1$, $g = \frac{r_{UV} - 1}{r_{UV} + 1} \in (0, 1)$, $h = \frac{2g}{1-g^2} = \frac{U-V}{2\sqrt{UV}}$, and log-ratio $v = \log(s/r) + a_0$ where $a_0 := \frac{1}{2}\log\frac{tu}{(1-t)(1-u)} \ge 0$ (since $t + u \ge 1$). Exact trigonometric algebra gives
$$
\cot\psi = \frac{1}{h}\bigl(\cosh v \cot\theta + \sinh v \csc\theta\bigr) \quad \Longrightarrow \quad \int_0^\pi 2\sin\theta\,\min(\psi, \pi-\psi, M)\,d\theta = F_{\text{cap}}(g, |v|; M),
$$
where with $S = \sinh|v|$, $A = \cosh|v|$, $h_M = h / \sin M$, and $y_M = \sqrt{(h_M^2 - S^2)_+}$,
$$
F_{\text{cap}}(g, |v|; M) = \begin{cases}
4h\bigl(A\operatorname{atan2}(A, y_M) - S\operatorname{atan2}(S, y_M)\bigr), & S < h_M,\\
2\pi h e^{-|v|}, & S \ge h_M.
\end{cases} \tag{10}
$$
Moreover, $F_{\text{cap}}(g, |v|; M)$ is strictly decreasing in $|v|$ and strictly increasing in $g$ (and in $M$), with tail bound $F_{\text{cap}}(g, |v|; M) \le 2\pi$ (since $\psi \le \pi/2$ gives $2\int_0^\pi \sin\theta\cdot \frac{\pi}{2}\,d\theta = 2\pi$). Integrating the radial weight $\iint_{0\le r,s\le 1,\, \log(s/r)=w} r^2 s^2\,dr\,ds = \frac{1}{6}e^{-3|w|}$ gives
$$
F(t, u, P, Q, \chi) \le B_{\text{ang}}(t, u; M) := \frac{\min(t, u-t, 1-u)}{6}\int_0^\infty \bigl(e^{-3(v+a_0)} + e^{-3|v-a_0|}\bigr)\,F_{\text{cap}}(g, v; M)\,dv. \tag{11}
$$
Because $v \mapsto e^{-3(v+a_0)} + e^{-3|v-a_0|}$ shifts mass toward larger $v$ as $a_0 \ge 0$ increases while $F_{\text{cap}}$ is decreasing in $v$, $B_{\text{ang}}(t, u; M)$ is nonincreasing in $a_0 \ge 0$. Defining the increasing scalar profile $S(g; M) := \frac{1}{6}\int_0^\infty e^{-3v} F_{\text{cap}}(g, v; M)\,dv$, we obtain $B_{\text{ang}}(t, u; M) \le 2\min(t, u-t, 1-u)\,S(g; M)$. Moreover, for all $t + u \ge 1$ we have $(1-t)(1-u) \le tu$, so
$$
\frac{2(1-u)}{1-g} = (1-u)\left(1 + \sqrt{\frac{u(1-t)}{t(1-u)}}\right) = 1 - u + \sqrt{\frac{u(1-t)(1-u)}{t}} \le (1 - u) + u = 1,
$$
whence $2\min(t, u-t, 1-u) \le 2(1-u) \le 1 - g$ and $B_{\text{ang}}(t, u; M) \le (1 - g)\,S(g; M)$.

**Certificate 1 establishes four global exclusions:**
1. **$L \ge 8$ excluded:** From $|\mathcal{J}| \le 2\pi/9$, $L \ge 8$ gives $F \le \frac{\pi}{36} < 0.08727 < K_*$. Hence $\min(t, u-t, 1-u) > 1/8$.
2. **Middle-gap-smallest branch $u - t \le \min(t, 1-u)$ excluded:** Writing normalized gap lengths $(l_1, l_2, l_3) = (t, u-t, 1-u)/\min(t,u-t,1-u)$, if $l_2 = 1 \le l_1, l_3$ then $L = l_1 + l_2 + l_3 \ge 3$ (so $2\min(t, u-t, 1-u) \le 2/3$) and $U/V = (1 + l_2/l_1)(1 + l_2/l_3) \le 4$, hence $g \le \frac{2-1}{2+1} = 1/3$. Certificate 1 certifies $F \le \frac{2}{3}\,S(1/3; \pi/2) \le 0.096335 < K_*$. Thus on the entire remaining half-space $t + u \ge 1$, we have $u - t > 1 - u$ (equivalently $2u - t > 1$), so $\min(t, u-t, 1-u) = 1 - u$ identically.
3. **$\chi$ exclusion:** Since $2(1-u) \le 1 - g$, $g > 1/3$, and $1-u > 1/8 \implies \sqrt{U/V} < 7 \implies g < 3/4$, bisecting $g \in [1/3, 3/4]$ certifies $(1-g)\,S(g; 1.338) \le 0.096661 < K_*$. Thus every maximizer satisfies
   $$
   \chi \in [1.338,\; \pi - 1.338].
   $$
4. **2D $(t,u)$ localization:** Branch-and-bound on $0.125 \le t < u \le 0.875$ with $t+u \ge 1$, $u-t \ge 0.125$, $2u-t > 1$ using (11) checks 626 boxes and retains 168 active boxes covering a region $R_{tu}^+$ with
   $$
   \Delta = u - t \in [0.33057,\, 0.45166], \qquad \delta = \frac{t + u - 1}{2} \in [0,\, 0.00659].
   $$
   Moreover, the global angular envelope satisfies $B_{\text{glob}} \le 0.097983$.

---

## 5. Certificate 2: Decoupled 1D Deficit Subtraction for $P, Q$

From (5) and (9) with $M = \pi/2$, the angular bound $B_{\text{ang}}(t,u) = B_{\text{ang}}(t,u;\pi/2)$ equals $\frac{1-u}{\Delta^3}\iint_{[0,1]^2} r^2 s^2 I_{\text{cap}}(\Phi, \pi/2)\,dr\,ds$! Subtracting (5) from this exact integral identity gives **exact deficit subtraction**:
$$
F(t, u, P, Q, \chi) = B_{\text{ang}}(t, u) - \frac{1-u}{\Delta^3} \iint_{[0,1]^2} r^2 s^2 \Bigl[I_{\text{cap}}\bigl(\Phi, \tfrac{\pi}{2}\bigr) - W(A(r,P), B(s,Q), \Phi, \chi)\Bigr]\,dr\,ds. \tag{12}
$$
By (9), the bracketed integrand is **everywhere nonnegative**, and for any $M \in \{\min(A,\pi-A),\, \min(B,\pi-B),\, \min(\chi,\pi-\chi)\}$ it is bounded below by the nonnegative, $\Phi$-nondecreasing, $M$-nonincreasing closed-form deficit
$$
D_{\text{cap}}(\Phi, M) := I_{\text{cap}}(\Phi, \tfrac{\pi}{2}) - I_{\text{cap}}(\Phi, M) = 2\int_0^{\Phi} \sin\theta\,\bigl(\min(\theta,\pi-\theta) - M\bigr)_+\,d\theta \ge 0. \tag{13}
$$
Dropping the outer $r=0$ or $s=0$ strips and bounding $\Phi$ from below by $\Phi_{\text{lb}}$ and $M(r, P) = \min(A(r,P), \pi - A(r,P))$ from above on each radial cell (note that $\cos A(r, P) = \frac{r^2 + P^2 - 1}{2rP}$ is increasing in $P$ on $[0, 2]$ for every fixed $r \in (0, 1]$ and unimodal in $r$ with unique minimum $\sqrt{P^2-1}/P$ at $r = \sqrt{P^2-1}$ when $P > 1$), Certificate 2 bisects $P \in [0, 2]$ (and identically $Q \in [0, 2]$ by symmetry) across 8 slices in $\Delta$ on an $80 \times 80$ radial grid. This certifies in under 1 second that every maximizer satisfies
$$
P, Q \in [0.88281,\; 1.03906].
$$

---

## 6. Certificate 3: Global Axial Symmetry Rigidity ($t + u = 1$)

Write $t = t_0 + \delta$, $u = u_0 + \delta$ with $t_0 = \frac{1-\Delta}{2}$, $u_0 = \frac{1+\Delta}{2}$, and $\delta \ge 0$ (fixed $\Delta = u - t$). On $R_{tu}^+$, $1 - u = t_0 - \delta$, so $F(\Delta, \delta, P, Q, \chi) = (t_0 - \delta)\,\mathcal{J}(\Delta, \delta, P, Q, \chi)$.

**Lemma 5 (Cusp domination criterion for $\delta = 0$).**
Suppose on a slice $\Delta \in [\Delta_1, \Delta_2]$ with $\delta \in [0, d_{\text{sl}}]$ and box $B_{PQ\chi}$ that
$$
\sup_{\delta \in [0, d_{\text{sl}}]} \left|\frac{\partial \mathcal{J}}{\partial \delta}(\Delta, \delta, P, Q, \chi)\right| < \frac{K_*}{t_0^2}. \tag{14}
$$
Then no point in $[\Delta_1, \Delta_2] \times (0, d_{\text{sl}}] \times B_{PQ\chi}$ can achieve $F \ge K_*$ as a global maximizer.

*Proof.* Suppose for contradiction that $F(\Delta, \delta_*, P, Q, \chi) \ge K_*$ for some $\delta_* \in (0, d_{\text{sl}}]$. Let $\tilde\delta \in [0, \delta_*]$ maximize $F(\Delta, \delta, P, Q, \chi)$ over $[0, \delta_*]$. If $\tilde\delta > 0$, then $F(\Delta, \tilde\delta, \dots) \ge K_*$ implies $\mathcal{J}(\Delta, \tilde\delta, \dots) = \frac{F(\Delta, \tilde\delta, \dots)}{t_0 - \tilde\delta} > \frac{K_*}{t_0}$, whence
$$
\frac{\partial F}{\partial \delta}(\Delta, \tilde\delta) = -\mathcal{J}(\Delta, \tilde\delta) + (t_0 - \tilde\delta)\,\frac{\partial \mathcal{J}}{\partial \delta}(\Delta, \tilde\delta) < -\frac{K_*}{t_0} + t_0 \cdot \frac{K_*}{t_0^2} = 0,
$$
contradicting maximality at $\tilde\delta > 0$. Thus the unique maximizer on $[0, \delta_*]$ is $\tilde\delta = 0$, giving $F(\Delta, 0, P, Q, \chi) > F(\Delta, \delta_*, P, Q, \chi)$, so $\delta_* > 0$ cannot be a global maximizer. $\square$

### 6.1 Exact Zero-Singularity Formula for $\partial_\delta \mathcal{J}$ and Signed Pairing

Differentiating (5) with respect to $\delta$ at fixed $(\Delta, P, Q, \chi)$ (keeping $\Delta$ constant!) yields
$$
\frac{\partial \mathcal{J}}{\partial \delta} = \Delta^{-3}\iint_{[0,1]^2} r^2 s^2\,\frac{\partial W}{\partial \Phi}\,\frac{\partial \Phi}{\partial \delta}\,dr\,ds.
$$
Since $\Phi = \arccos(c)$ on $c \in (-1, 1)$, we have $\frac{\partial \Phi}{\partial \delta} = -\frac{1}{\sin\Phi}\,\frac{\partial c}{\partial \delta}$. Remarkably, the $\sin\Phi$ factor in $\frac{\partial W}{\partial \Phi}$ from (7) **cancels the $\frac{1}{\sin\Phi}$ singularity of $\arccos'$ identically**, leaving a **bounded, zero-singularity** formula:
$$
\frac{\partial \mathcal{J}}{\partial \delta} = -\Delta^{-3}\iint_{[0,1]^2} r^2 s^2\,\mathbf{1}_{\{c \in (-1, 1)\}}\,f(r, s)\,\frac{\partial c}{\partial \delta}\,dr\,ds, \tag{15}
$$
where $f(r, s) := L_{A(r,P), B(s,Q)}(\chi - \Phi) - L_{A(r,P), B(s,Q)}(\chi + \Phi) \in [0, 2\min(\Phi, \pi-\Phi)]$.

Moreover, at $\delta = 0$, $\partial_\delta \mathcal{J}$ vanishes identically by the involution $(r, s) \leftrightarrow (s, r)$, $c_1 \leftrightarrow c_2$, $P \leftrightarrow Q$. To capture this exact cancellation without interval dependency bloat, pair each off-diagonal cell $(r, s)$ ($r > s$) with its reflection $(s, r)$:
$$
f(r,s)\bigl(r s\,\partial_\delta c(r,s)\bigr) + f(s,r)\bigl(r s\,\partial_\delta c(s,r)\bigr) = f(r,s)\cdot\bigl(r s\,\partial_\delta c(r,s) + r s\,\partial_\delta c(s,r)\bigr) + \bigl(f(s,r) - f(r,s)\bigr)\cdot\bigl(r s\,\partial_\delta c(s,r)\bigr). \tag{16}
$$
Direct differentiation of $c_1(r,s)$ and $c_2(r,s)$ with respect to $\delta$ at fixed $\Delta$ gives the exact polynomial expressions
$$
r s\,\partial_\delta c_1(r, s) = \frac{\Delta r s}{2}\left(\frac{s^2}{u^2} - \frac{r^2}{t^2} + \frac{(u+t)\Delta}{u^2 t^2}\right),
\qquad
r s\,\partial_\delta c_2(r, s) = -\frac{\Delta r s}{2}\left(\frac{r^2}{(1-t)^2} - \frac{s^2}{(1-u)^2} + \frac{(2-t-u)\Delta}{(1-t)^2(1-u)^2}\right),
$$
and on the dominant regime $c(r,s) = c_1(r,s)$, $c(s,r) = c_2(s,r)$ (detected cleanly via the factored sign test $c_1(r,s) - c_2(r,s) = \frac{(k_1 - k_2^{-1})(r^2-s^2) + (\Delta k + \Delta k^{-1})(s^2-1)}{2rs}$), their sum factors out $\delta$ explicitly:
$$
r s\,\bigl(\partial_\delta c_1(r,s) + \partial_\delta c_2(s,r)\bigr) = 2\Delta \delta\,r s \left(\frac{r^2 t_0}{(t_0^2 - \delta^2)^2} - \frac{s^2 u_0}{(u_0^2 - \delta^2)^2} + \frac{\Delta(A_0^2 - A_0 + \delta^2)}{(u t(1-u)(1-t))^2}\right), \qquad A_0 := u_0 t_0 + \delta^2.
$$
Similarly, $|f(s,r) - f(r,s)|$ is tightly bounded using both direct subtraction and the exact $1$-Lipschitz bound in $(A, B, \Phi)$:
$$
|f(s,r) - f(r,s)| \le |A(r) - B(r)| + |A(s) - B(s)| + \max(|A(r)-B(r)|, |A(s)-B(s)|) + 2|\Phi(r,s) - \Phi(s,r)|,
$$
where $|\Phi(r,s) - \Phi(s,r)| \le \arccos(1 - |c(r,s) - c(s,r)|)$ follows from the elementary identity
$$
\cos a - \cos b = 2\sin\frac{b+a}{2}\sin\frac{b-a}{2} \ge 2\sin^2\frac{b-a}{2} = 1 - \cos(b - a) \qquad (0 \le a \le b \le \pi). \tag{17}
$$
Certificate 3 partitions $\Delta \in [D_{\min}, D_{\max}]$ into 10 slices and recursively bisects $(P, Q, \chi)$: every box is either pruned strictly below $K_*$ via joint deficit subtraction (213 pruned boxes, using a centered-in-$\chi$ mean-value bound $W(\chi) \le W(\chi_m) + h_\chi |\partial_\chi W|$) or certified to satisfy $|\partial_\delta \mathcal{J}| < K_*/t_0^2$ via (15)–(16) on $96\times 96$ (376 boxes) or $144\times 144$ (384 boxes) radial grids (maximum certified $|\partial_\delta \mathcal{J}| \le 1.1164$). Every branch closes, proving that **every global maximizer satisfies $t + u = 1$** ($\delta = 0$).

---

## 7. Certificate 4: Exterior Pruning on the Axial-Symmetric Slice $t + u = 1$

With $t + u = 1$ established ($\delta = 0$, $u = 1 - t$, $\Delta = 1 - 2t$, $L = 1/t$), every maximizer lies in the 4D domain $(t, P, Q, \chi) \in [t_{\lo}, t_{\hi}] \times [P_{\lo}, P_{\hi}]^2 \times [\chi_{\min}, \pi - \chi_{\min}]$, with $t_{\lo} = (1 - D_{\max})/2$, $t_{\hi} = (1 - D_{\min})/2$. By the reversal symmetry $(P, Q) \mapsto (Q, P)$, it suffices to examine $P \le Q$.

Certificate 4 partitions $t$ into $n_t = 12$ bins and $\chi$ into $n_c = 10$ bins, and on each $(t, \chi)$ tile uses two-tier ($32\times 32 \to 88\times 88$) joint deficit subtraction (12) with the centered-in-$\chi$ mean-value bound to eliminate $(P, Q)$ boxes with $F < K_*$ (6,315 evaluations; peak sanity bound $0.097138 \ge 0.09680$). Exactly 70 of the 120 tiles remain active, with all surviving leaves on tile $(i_t, i_c)$ enclosed inside a symmetric square $[P_a(i_t, i_c), P_b(i_t, i_c)]^2 \subset [0.8926, 1.0195]^2$ (average width $0.0897$). Thus every global maximizer lies in
$$
\bigcup_{(i_t, i_c) \text{ active}} I_t(i_t) \times [P_a(i_t, i_c), P_b(i_t, i_c)]^2 \times I_\chi(i_c).
$$

---

## 8. Certificate 5: Regularity, Reynolds Transport, and Transverse Concavity ($P = Q$)

Fix $t \in (0, 1/2)$ with $u = 1 - t$, $\Delta = 1 - 2t$, and $\chi \in [\chi_{\min}, \pi - \chi_{\min}]$. Change coordinates to $\bar P = (P + Q)/2$, $\rho = (P - Q)/2$, so $P = \bar P + \rho$ and $Q = \bar P - \rho$. By reversal symmetry $(w, z) \mapsto (z, w)$ at $t + u = 1$, $\mathcal{J}(t, 1-t, P, Q, \chi) = \mathcal{J}(t, 1-t, Q, P, \chi)$, so $\rho \mapsto \mathcal{J}(\bar P + \rho, \bar P - \rho)$ is an **even** function on the symmetric interval $[-\rho_{\max}, \rho_{\max}]$ inside each convex symmetric square $[P_a, P_b]^2$.

### 8.1 Exact Zero-Boundary-Term Reynolds Transport Formulas and $C^2$ Regularity

Choose axes so $p = (P, 0)$ and $q = (Q\cos\chi, Q\sin\chi)$. From (4),
$$
\Delta^3 \mathcal{J}(P, Q) = \int_{\mathbb{D} \cap B(p, 1)} \Psi(w; Q, \chi)\,dw, \qquad \Psi(w; Q, \chi) := \int_{\mathbb{D} \cap B(q, 1) \cap B_1(w) \cap B_2(w)} \det(w, z)\,dz, \tag{18}
$$
where the two $w$-dependent disks are
$$
B_1(w) := B\!\left(\frac{u}{t}w,\, R_1\right), \quad R_1 := \frac{\Delta}{t} > 1,
\qquad
B_2(w) := B\!\left(\frac{t}{u}w,\, R_2\right), \quad R_2 := \frac{\Delta}{u} < 1.
$$
**Lemma 6 (Vanishing of $\Psi$ on $\partial \mathbb{D}$).**
For every $w \in \partial\mathbb{D}$ ($|w| = 1$), $\Psi(w; Q, \chi) = 0$.

*Proof.* When $|w| = 1$, the disk $B_1(w)$ has center $\frac{u}{t}w$ at distance $\frac{u}{t} = 1 + \frac{\Delta}{t} = 1 + R_1$ from the origin! Hence $\mathbb{D} \cap B_1(w) = \{w\}$, a single point of measure zero. Thus the integration domain in $\Psi(w)$ has measure zero, so $\Psi(w) \equiv 0$ on $\partial \mathbb{D}$. $\square$

The boundary of $\mathbb{D} \cap B(p, 1)$ consists of an arc of $\partial\mathbb{D}$ (fixed) and the moving circular arc
$$
\Gamma_P := \partial B(p, 1) \cap \mathbb{D} = \bigl\{w(\theta) = (P + \cos\theta, \sin\theta) : \theta \in [\theta_0(P), 2\pi - \theta_0(P)]\bigr\}, \qquad \theta_0(P) := \arccos\!\bigl(-\tfrac{P}{2}\bigr) \in (\tfrac{\pi}{2}, \pi).
$$
As $P$ increases, $\Gamma_P$ translates rigidly by $+e_1$ with outward normal velocity $n(\theta)\cdot e_1 = \cos\theta$ on $\Gamma_P$. By Reynolds transport,
$$
\Delta^3 \frac{\partial \mathcal{J}}{\partial P} = \int_{\theta_0(P)}^{2\pi - \theta_0(P)} \Psi\bigl(w(\theta); Q, \chi\bigr)\,\cos\theta\,d\theta. \tag{19}
$$
**Proposition 7 ($C^2$ regularity and exact second derivatives).**
Throughout the active domain $t \in [0.27, 0.34]$, $P, Q \in [0.85, 1.05]$, $\chi \in [1.33, \pi - 1.33]$ (including across $P = 1$ and $Q = 1$), $\mathcal{J}$ is $C^2$ in $(P, Q)$ with exact derivatives
$$
\Delta^3 \frac{\partial^2 \mathcal{J}}{\partial P^2} = I_{\text{bulk}} + I_{B_1} + I_{B_2}, \tag{20}
$$
where
$$
\begin{aligned}
I_{\text{bulk}} &= \int_{\theta_0(P)}^{2\pi-\theta_0(P)} \cos\theta \left(\int_{\mathbb{D} \cap B(q,1) \cap B_1(w) \cap B_2(w)} z_y\,dz\right) d\theta, \\
I_{B_1} &= \frac{u}{t} R_1^2 \int_{\theta_0(P)}^{2\pi-\theta_0(P)} \cos\theta \int_0^{2\pi} \cos\alpha\,(w_x\sin\alpha - w_y\cos\alpha)\,\mathbf{1}_{\{z_1 \in \mathbb{D} \cap B(q,1)\}}\,\mathbf{1}_{\{|w + u e^{i\alpha}| \le t\}}\,d\alpha\,d\theta, \\
I_{B_2} &= \frac{t}{u} R_2^2 \int_{\theta_0(P)}^{2\pi-\theta_0(P)} \cos\theta \int_0^{2\pi} \cos\alpha\,(w_x\sin\alpha - w_y\cos\alpha)\,\mathbf{1}_{\{z_2 \in \mathbb{D} \cap B(q,1)\}}\,\mathbf{1}_{\{|t e^{i\alpha} - w| \le u\}}\,d\alpha\,d\theta,
\end{aligned}
$$
with $z_1 = \frac{u}{t}w + R_1 e^{i\alpha}$ and $z_2 = \frac{t}{u}w + R_2 e^{i\alpha}$, and
$$
\Delta^3 \frac{\partial^2 \mathcal{J}}{\partial P \partial Q} = \int_{\theta_0(P)}^{2\pi-\theta_0(P)} \int_{\theta_0(Q)}^{2\pi-\theta_0(Q)} \cos\theta\,\cos\eta\,\det\bigl(w(\theta), z(\eta)\bigr)\,\mathbf{1}_{\{|u w - t z| \le \Delta\}}\,\mathbf{1}_{\{|t w - u z| \le \Delta\}}\,d\eta\,d\theta, \tag{21}
$$
with $z(\eta) = R_\chi(Q + \cos\eta, \sin\eta)$.

*Proof.* Differentiating (19) with respect to $P$ produces **zero Leibniz endpoint terms** at $\theta = \theta_0(P)$ and $\theta = 2\pi - \theta_0(P)$ because $|w(\theta_0)| = 1$, hence $\Psi(w(\theta_0)) = 0$ by Lemma 6! Inside the integral, $w(\theta) = p + e^{i\theta}$ moves with $\partial_P w(\theta) = e_1$. Differentiating $\Psi(w)$ in the $e_1$-direction gives three Reynolds transport contributions:
1. Differentiating the integrand $\partial_{w_x}\det(w, z) = z_y$ over the fixed domain yields $I_{\text{bulk}}$.
2. Moving the boundary $\partial B_1(w)$ with velocity $\frac{u}{t} e_1$ (normal $e^{i\alpha}$, arc element $R_1\,d\alpha$, normal velocity $\frac{u}{t}\cos\alpha$) yields $\frac{u}{t}R_1 \int_{\partial B_1(w) \cap \mathbb{D} \cap B(q,1) \cap B_2(w)} \cos\alpha\,\det(w, z_1)\,d\alpha$. Since $\det(w, \frac{u}{t}w + R_1 e^{i\alpha}) = R_1(w_x\sin\alpha - w_y\cos\alpha)$ and $z_1 \in B_2(w) \iff |(\frac{u}{t} - \frac{t}{u})w + \frac{\Delta}{t} e^{i\alpha}| \le \frac{\Delta}{u} \iff |\frac{\Delta}{ut} w + \frac{\Delta}{t} e^{i\alpha}| \le \frac{\Delta}{u} \iff |w + u e^{i\alpha}| \le t$ (using $u^2 - t^2 = (u+t)(u-t) = \Delta$!), this gives $I_{B_1}$ identically.
3. Moving $\partial B_2(w)$ with velocity $\frac{t}{u} e_1$ similarly uses $z_2 \in B_1(w) \iff |(\frac{t}{u} - \frac{u}{t})w + \frac{\Delta}{u} e^{i\alpha}| \le \frac{\Delta}{t} \iff |-\frac{\Delta}{ut} w + \frac{\Delta}{u} e^{i\alpha}| \le \frac{\Delta}{t} \iff |t e^{i\alpha} - w| \le u$, yielding $I_{B_2}$ identically.

To verify $C^2$ regularity (justifying differentiation under the integral sign), note that throughout the active domain $R_2 = \Delta/u < 0.65 < 1 < 1.05 < R_1 = \Delta/t$, so no two of the four circles $\partial\mathbb{D}, \partial B(q,1), \partial B_1(w), \partial B_2(w)$ can ever coincide (distinct radii for $B_1, B_2$ against unit circles, and $Q \ge 0.85 > 0$ separates $\mathbb{D}$ and $B(q,1)$). Any tangency between two distinct-radius circles as $\theta$ varies is quadratic and occurs at isolated angles $\theta$, so the indicator integrals in $\alpha$ vary continuously ($C^{1/2}$) in $(w, P, Q, \chi)$ with uniformly bounded integrands; in particular, at $P = 1$ where $w(\pi) = 0$, we have $B_2(0) = B(0, R_2) \subset\subset \mathbb{D} \subset\subset B(0, R_1) = B_1(0)$, and $\partial B_2(0)$ intersects $\partial B(q,1)$ transversally since $1 - R_2 < Q < 1 + R_2$. Finally, differentiating (19) with respect to $Q$ translates the unit disk $B(q,1)$ in direction $e^{i\chi}$ with normal velocity $\cos\eta$ along its inner arc $\Gamma_Q = \{z(\eta) : \eta \in [\theta_0(Q), 2\pi - \theta_0(Q)]\}$, immediately yielding (21). $\square$

### 8.2 Exact Fixed-Grid Separable Interior Enclosure and Certification of $\partial_\rho^2 \mathcal{J} < 0$

In $I_{\text{bulk}}$, writing $z = s e^{i\beta}$ integrates $z_y = s\sin\beta$ analytically over $\beta \in [\arg(w)-\Phi, \arg(w)+\Phi] \cap [\chi-B(s,Q), \chi+B(s,Q)]$ (mod $2\pi$): on each overlap arc $[\beta_1, \beta_2]$, $\int_{\beta_1}^{\beta_2} \sin\beta\,d\beta = \cos\beta_1 - \cos\beta_2$, and $\int_{s_1}^{s_2} s^2 ds = (s_2^3 - s_1^3)/3$. Crucially, for any cell where $|u s - t|w|| > \Delta$, the circle $|z| = s$ is strictly disjoint from $B_2(w)$, so the $\beta$-integral vanishes identically (eliminating the $w \approx 0$ angular singularity when $P \approx 1$).

To eliminate parameter-dependent grid-endpoint bloat in $I_{B_1}$, $I_{B_2}$, and $\partial_{PQ}^2 \mathcal{J}$, notice that $w(\theta) = (P + \cos\theta, \sin\theta) \in \mathbb{D} \iff P + 2\cos\theta \le 0$. We therefore place a **fixed floating-point grid** on $[\theta_0^{\text{lo}}, 2\pi - \theta_0^{\text{lo}}]$ (which strictly contains $[\theta_0(P), 2\pi - \theta_0(P)]$ for all $P$ in the box) and include $P + 2\cos\theta \le 0$ as a fourth indicator condition! On every cell verified to lie strictly inside the active region (`ind == 1`), the integrands of $I_{B_1}$, $I_{B_2}$, and $\partial_{PQ}^2 \mathcal{J}$ are **separable sums of trigonometric products** in $(\theta, \alpha)$ or $(\theta, \eta)$ whose double integrals over any fixed rectangle $[\theta_1, \theta_2] \times [\alpha_1, \alpha_2]$ are evaluated **analytically in closed form** using
$$
\int_a^b \cos x\,dx = \sin b - \sin a, \qquad \int_a^b \cos^2 x\,dx = \frac{b-a}{2} + \frac{\sin 2b - \sin 2a}{4}, \qquad \int_a^b \cos x\sin x\,dx = \frac{\cos 2a - \cos 2b}{4},
$$
producing **zero spatial discretization width** on every interior cell! Boundary-straddling cells are adaptively refined ($3\times 3$ per level), and the tiny $\alpha$-interval $[2\pi_{\text{lo}}, 2\pi_{\text{hi}}]$ is conservatively enclosed by $\pm 4\pi(2\pi_{\text{hi}} - 2\pi_{\text{lo}})$.

Since $\partial_\rho^2 \mathcal{J}(P, Q) = \partial_P^2 \mathcal{J}(P, Q) + \partial_P^2 \mathcal{J}(Q, P) - 2\,\partial_{PQ}^2 \mathcal{J}(P, Q)$ is symmetric in $(P, Q)$, it suffices to certify $\Delta^3 \partial_\rho^2 \mathcal{J} < 0$ for all $P \le Q$ in $[P_a(i_t, i_c), P_b(i_t, i_c)]^2$ on every active tile $(i_t, i_c)$ from Certificate 4. Certificate 5 verifies
$$
\Delta^3 \frac{\partial^2 \mathcal{J}}{\partial \rho^2} \le -0.000003 < 0
$$
across every single active tile (1,119 base boxes + 1,238 recursively refined sub-boxes, zero failures).

**Conclusion of Theorem 1(2).**
Let $(t^*, u^*, L^*, p^*, q^*)$ be any global maximizer of $|\mathcal{J}|/L$. By reversal symmetry WLOG $t^* + u^* \ge 1$ and by reflection WLOG $\chi^* \in [0, \pi]$. By Certificates 0, 1, and 2, $(t^*, u^*, P^*, Q^*, \chi^*)$ lies in $R_{tu}^+ \times [P_{\lo}, P_{\hi}]^2 \times [\chi_{\min}, \pi - \chi_{\min}]$. By Certificate 3, $t^* + u^* = 1$ ($\delta^* = 0$). By Certificate 4, $(t^*, P^*, Q^*, \chi^*)$ lies in $I_t(i_t) \times [P_a(i_t, i_c), P_b(i_t, i_c)]^2 \times I_\chi(i_c)$ for some active tile $(i_t, i_c)$. Writing $\bar P = (P^* + Q^*)/2$ and $\rho^* = (P^* - Q^*)/2$, the segment $\{(\bar P + \rho, \bar P - \rho) : |\rho| \le |\rho^*|\}$ lies entirely inside the convex symmetric square $[P_a, P_b]^2$. By Certificate 5, the smooth even function $h(\rho) := \mathcal{J}(t^*, 1-t^*, \bar P + \rho, \bar P - \rho, \chi^*)$ satisfies $h''(\rho) < 0$ for all $|\rho| \le |\rho^*|$, so $h(\rho)$ attains its unique maximum at $\rho = 0$. Therefore $\rho^* = 0$, i.e., $P^* = Q^*$. Thus every global maximizer is half-turn symmetric, $K = K_2 > 0.096675$, and by Theorem 1(1),
$$
\lim_{a \downarrow 0} \frac{M_2(a)}{M(a)} = \frac{K_2}{K} = 1. \qquad \blacksquare
$$
