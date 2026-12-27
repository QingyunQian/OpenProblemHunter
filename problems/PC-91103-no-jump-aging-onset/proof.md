# Complete Proof for PC-91103: Full-Range Onset of the No-Jump Aging Law in the Exponential Random Energy Model

## Main Result (Answer: YES)

**Theorem 1 (Full-range microscopic persistence / no-jump aging law).**
*Let $Q_n = \{0,1\}^n$ be the $n$-dimensional hypercube equipped with i.i.d. $\mathrm{Exp}(1)$ trap depths $(D_x)_{x \in Q_n}$. Fix $\alpha \in (1/2, 1)$ and run the continuous-time Metropolis walk $(X_u)_{u \ge 0}$ on $Q_n$ from a uniform initial vertex $X_0 \sim \mathrm{Unif}(Q_n)$, with single-spin transition rates*
$$
q(x, y) = \min\!\big\{1,\, \exp[(D_y - D_x)/\alpha]\big\} \qquad (x \sim y).
$$
*Let $P_n(t, s)$ be the conditional probability given the disorder $(D_x)_{x \in Q_n}$ that $X$ makes **no actual jump** during $[t T_n, (t+s) T_n]$. Let $\mathcal{T}$ be the rooted Poisson tree with root mark $+\infty$ and independent children's marks generated at each vertex by a Poisson point process on $(0, \infty)$ of intensity $\alpha z^{-1-\alpha}\,dz$, with edge conductance equal to the minimum of its endpoint marks. On $\mathcal{T}$, let $S$ be the sum of conductances incident to the root and $C = \lim_{r\to\infty} C_r$ be the effective conductance from the root to infinity (wired generation $r \to \infty$). Set*
$$
H_\alpha(v) = \frac{\sin(\pi\alpha)}{\pi}\int_0^{1/(1+v)} y^{\alpha-1}(1-y)^{-\alpha}\,dy \qquad (v > 0).
$$
*Then for **every** deterministic sequence $(T_n)_{n \ge 1}$ satisfying*
$$
T_n \longrightarrow \infty \qquad \text{and} \qquad M_n := \frac{2^n}{n T_n^\alpha} \longrightarrow \infty, \tag{1}
$$
*and every fixed $t, s > 0$, we have convergence in probability over the disorder:*
$$
P_n(t, s) \xrightarrow{\;\Pr\;} F_\alpha(s/t) := \frac{\mathbb{E}\!\left[C^{1-\alpha} H_\alpha\!\left(\frac{s S}{t C}\right)\right]}{\mathbb{E}\!\left[C^{1-\alpha}\right]}. \tag{2}
$$
*In particular, (2) holds for arbitrarily slowly growing scales such as $T_n = \log n$ and for every fixed power $T_n = n^p$ ($p > 0$), as well as up to any scale with $2^n / (n T_n^\alpha) \to \infty$.*

---

## 1. Overview of the Proof and Resolution of the Early-Time Obstruction

The partial theorem of Zhang and Cui (reference note `aging-returns`, commit `5f55d35`) establishes (2) under the extra assumption $\log T_n / (\log n)^2 \to \infty$. That extra assumption enters in a single place: their variational comparison for the resolvent energy $J(f)$ builds flows out of radius-$(r+l)$ balls ($l = \lceil K_0 \log_2 n \rceil$) and removes all deep sites whose neighborhoods of radius $2(r+l)+2$ overlap, requiring $|B(0, 2(r+l)+2)| M_n / 2^n = \exp(O((\log n)^2)) / (n T_n^\alpha) \to 0$.

When $T_n$ grows slowly—for instance $T_n = \log n$—not only do logarithmic balls overlap massively, **even radius-$2$ balls around deep sites overlap** (every deep site has $\Theta(n T_n^{-\alpha}) \to \infty$ other deep sites at Hamming distance $2$). Moreover, a direct global Poincaré inequality relative to the global average $\bar f = 2^{-n}\sum_x f(x)$ **genuinely fails** at small $T_n$: for a half-cube indicator $f_H(x) = \mathbf{1}_{\{x_1=1\}}$, the Dirichlet energy per anchor satisfies
$$
\frac{\mathcal{E}(f_H)}{M_n} \asymp \frac{2^{n-1} n^{-1/\alpha}}{2^n / (n T_n^\alpha)} \asymp n^{1 - 1/\alpha} T_n^\alpha \longrightarrow 0
$$
whenever $T_n^\alpha \ll n^{1/\alpha - 1}$ (which includes $T_n = \log n$). Physically, the walk at time $T_n = \log n$ makes only $O(n^{2-1/\alpha} T_n^\alpha) \ll n$ actual jumps, so it never mixes across all $n$ spin coordinates; it equilibrates only on a mesoscopic neighborhood while still sampling deep traps with the same local law.

We eliminate the condition $\log T_n / (\log n)^2 \to \infty$ completely by combining four new ingredients with the resolvent-to-age framework:

1. **Double-exponential descent flows of depth $J = O(\log\log n)$ (Section 5):** Instead of extending each retained depth-$r$ tree $T_r(x)$ by a constant-mark binary tree of depth $K_0 \log_2 n$, we descend through a double-exponential ladder of mark cutoffs $a_m = b^{\beta^m}$ with $\beta = \frac{1}{2(1-\alpha)} \in (1, \frac{\alpha}{1-\alpha})$ (valid precisely because $\alpha > 1/2$), terminating at $a_J = n^{-1/\alpha}$ where every vertex of $Q_n$ qualifies deterministically. This flow is automorphism-symmetric, vertex-disjoint inside each tree $F_1(x)$, has depth only $d = r + J = O(\log\log n)$, adds arbitrarily small energy, and spreads mass to $N_J^- \gtrsim n^{1 + 1/\beta} \gg n^{1/\alpha}$ endpoints.
2. **Tree-isolated variational upper bound for all scales (Section 6):** Modifying the test voltage only on the *finite retained internal trees* $T_{r-1}(x)$ (rather than full Hamming balls $B(x, r)$) replaces the ball-volume factor $n^{2r}$ by a path-weighted factor $\sum_{L=1}^{2r-1} n^L (b_*^{-\alpha}/n)^{L-1} (\eta^{-\alpha}/(n T_n^\alpha)) = O_{r,b_*,\eta}(T_n^{-\alpha}) \to 0$, proving the upper bound $J(f_n) \le \Phi(b) + o_{\Pr}(1)$ uniformly under (1) alone.
3. **Gram-matrix Schur-test bound for overlapping flows (Section 7.1):** Rather than demanding disjoint flow supports when $\log T_n \le (\log n)^2$, we bound the operator norm of the flow-overlap Gram matrix $G_{x,x'}$ via the Schur test and a first-meeting path decomposition. Every power of $n$ cancels exactly, and because $\alpha - \beta(1-\alpha) = \alpha - \frac{1}{2} > 0$, the expected off-diagonal overlap per anchor sums double-exponentially to $O(T_n^{-\alpha}) \to 0$. Pruning anchors with excess overlap, edge load, or endpoint load yields a uniform quadratic lower bound over all $f : Q_n \to \mathbb{R}$.
4. **Mesoscopic heat-semigroup smoothing $P_{\tau_n}$ + Efron–Stein + hypercube coloring Bernstein bounds (Section 7.2):** At scales $\log T_n \le (\log n)^2$, we replace the global mean $\bar f$ in the anchor comparison by the mesoscopically smoothed voltage $\tilde f = P_{\tau_n} f = e^{\tau_n \Delta} f$ at time $\tau_n = n^{\delta - 1}$ with $\delta = \frac{2\alpha - 1}{4\alpha} > 0$. This $\tau_n$ simultaneously achieves:
   - small $L^2$ perturbation $\sum_z |f(z) - \tilde f(z)|^2 \le \tau_n n^{1/\alpha} \mathcal{E}(f) = n^{\frac{1}{\alpha}-1+\delta} \mathcal{E}(f)$ (matched by endpoint-load pruning $W_{\max} = n^{1-\frac{1}{\alpha}-2\delta}$),
   - large smoothing cloud ($\max_x P_{\tau_n/2}(y, x) \le e^{-\frac{1}{4} n^\delta}$), which crushes the coloring number $C_{\mathrm{loc}} \le (n+1)^{O(\log\log n)} = \exp(O(\log n \log\log n))$ and $T_n^\alpha \le \exp(\alpha(\log n)^2)$ in a uniform Bernstein bound over all $2^n$ vertices, and
   - exact variance control via the Efron–Stein inequality for the product measure $P_{\tau_n/2}(x, \cdot)$, recovering both the lower bound $J(f_n) \ge \Phi(\bar f_n) - o_{\Pr}(1)$ (by Jensen on the convex quadratic $\Phi$) and the uniform reference-voltage bound (11) for arbitrary $f : Q_n \to \mathbb{R}$.

For the complementary regime $\log T_n > (\log n)^2$, the same double-exponential descent flows of depth $d = O(\log\log n)$ live inside pairwise disjoint balls $B(x, d)$ (since $|B(0, 2d+2)| M_n / 2^n = \exp(O(\log n \log\log n) - \alpha (\log n)^2) \to 0$), yielding (11) and $J(f_n) \ge \Phi(\bar f_n) - o_{\Pr}(1)$ directly (Section 7.3). By subsequence extraction, every sequence satisfying (1) satisfies (2).

---

## 2. Network Formulation and Basic Tail Bounds

Write $V = 2^n = |Q_n|$, $T = T_n$, and $M = M_n = V / (n T^\alpha)$. Define the rescaled vertex marks, normalized weights, and edge conductances:
$$
v_x := n^{-1/\alpha} e^{D_x/\alpha}, \qquad u_x := \frac{v_x}{T}, \qquad c_{xy} := \min(v_x, v_y) \quad (x \sim y).
$$
Let $S_x := \sum_{y \sim x} c_{xy}$ be the total conductance incident to $x$, and define the conductance Laplacian and Dirichlet form (summing over unordered edges $\{x, y\}$ of $Q_n$):
$$
Lf(x) := \sum_{y \sim x} c_{xy}(f(x) - f(y)), \qquad \mathcal{E}(f) := \sum_{\{x,y\}: x \sim y} c_{xy}(f(x) - f(y))^2 = \langle f, L f \rangle_{\ell^2(Q_n)}.
$$
Since $q(x, y) = \min(1, e^{(D_y-D_x)/\alpha}) = c_{xy}/v_x$, the generator of the time-changed walk $\widetilde{X}_t := X_{tT}$ (measured in units of $T$) is
$$
Gf(x) = T \sum_{y \sim x} q(x, y)(f(y) - f(x)) = -\frac{1}{u_x} Lf(x).
$$
The jump rate out of $x$ in observation-time units is $S_x / u_x$. Conditional on the disorder and on $\widetilde{X}_t = x$, the probability of no actual jump during $[t, t+s]$ is $\exp(-s S_x / u_x)$, so
$$
P_n(t, s) = \frac{1}{V} \sum_{x \in Q_n} \big(e^{t G} h^{(s)}\big)(x), \qquad h^{(s)}_x := \exp\!\left(-\frac{s S_x}{u_x}\right). \tag{3}
$$

**Lemma 2.1 (Exact tail law and $S_x$ tail bound).**
*For every $x \in Q_n$:*
1. *$\Pr(v_x \ge a) = \min(1, a^{-\alpha}/n)$ for all $a > 0$; in particular, $v_x \ge n^{-1/\alpha}$ almost surely and $\Pr(u_x \ge a) = a^{-\alpha} M/V$ whenever $a T \ge n^{-1/\alpha}$.*
2. *Define the measure $\mu(du) = \alpha u^{-1-\alpha}\,du$ on $(0,\infty)$. For any $0 < \eta < R < \infty$ and all large $n$, $\mathbb{E}[\#\{x : \eta \le u_x \le R\}] = M \int_\eta^R \mu(du) = M(\eta^{-\alpha} - R^{-\alpha})$.*
3. *For the shallow weight sum:*
   $$
   \mathbb{E}\!\left[\frac{1}{M} \sum_{x \in Q_n} u_x \mathbf{1}_{\{u_x < \eta\}}\right] \le \frac{\eta^{1-\alpha}}{1-\alpha} + n^{1-1/\alpha} T^{\alpha-1}.
   $$
4. *There exists a constant $K = K(\alpha) < \infty$ such that uniformly in $u_x$ and $n$,*
   $$
   \Pr(S_x > b \mid u_x) \le \min(1, K b^{-\alpha}) \quad (b > 0), \qquad \mathbb{E}[\min(S_x, \lambda u_x) \mid u_x] \le K_\lambda u_x^{1-\alpha} \quad (u_x \ge 1). \tag{4}
   $$
   *Consequently, for $R \ge 1$ and $\lambda > 0$, $\mathbb{E}[M^{-1}\sum_{u_x > R} \min(S_x, \lambda u_x)] \le \frac{\alpha K_\lambda}{2\alpha - 1} R^{1-2\alpha}$.*

*Proof.*
(1)–(2) follow directly from $\Pr(D_x \ge d) = e^{-d}$ ($d \ge 0$). For (3), since $v_x \ge n^{-1/\alpha}$,
$$
\mathbb{E}[v_x \mathbf{1}_{\{v_x < \eta T\}}] \le n^{-1/\alpha} + \int_{n^{-1/\alpha}}^{\eta T} \frac{a^{-\alpha}}{n}\,da \le n^{-1/\alpha} + \frac{(\eta T)^{1-\alpha}}{n(1-\alpha)};
$$
dividing by $T$ and multiplying by $V/M = n T^\alpha$ gives (3). For (4), $S_x \le \sum_{y \sim x} v_y$, a sum of $n$ i.i.d. marks independent of $u_x$. By a union bound on $\{\exists y \sim x : v_y > b\}$ and Markov's inequality on $\sum_{y \sim x} v_y \mathbf{1}_{\{v_y \le b\}}$,
$$
\Pr(S_x > b \mid u_x) \le n \cdot \frac{b^{-\alpha}}{n} + \frac{1}{b}\left(n \cdot n^{-1/\alpha} + \frac{b^{1-\alpha}}{1-\alpha}\right) \le \left(1 + \frac{1}{1-\alpha}\right) b^{-\alpha} + n^{1-1/\alpha} b^{-1}.
$$
For $b \ge n^{-1/\alpha}$ we have $n^{1-1/\alpha} b^{-1} \le b^{-\alpha}$, giving $\Pr(S_x > b \mid u_x) \le K b^{-\alpha}$ with $K = 2 + (1-\alpha)^{-1}$ (for $b < n^{-1/\alpha}$, $\min(1, K b^{-\alpha}) = 1$). Integrating $\Pr(S_x > b \mid u_x)$ from $0$ to $\lambda u_x$ yields $\mathbb{E}[\min(S_x, \lambda u_x) \mid u_x] \le \int_0^{\lambda u_x} \min(1, K b^{-\alpha})\,db \le K_\lambda u_x^{1-\alpha}$ for $u_x \ge 1$. Multiplying by $\mu(du) = \alpha u^{-1-\alpha}\,du$ and integrating over $[R, \infty)$ converges because $2\alpha > 1$, yielding $O(R^{1-2\alpha})$. $\square$

---

## 3. Effective Conductance and Current Spreading on the Infinite Poisson Tree

Let $\mathcal{T}$ be the rooted Poisson tree defined in Theorem 1. By Poisson integration, the root sum $S = \sum_{i} z_i$ satisfies $\Pr(S > b) \le \min(1, K b^{-\alpha})$ by the same argument as Lemma 2.1(4), so $S < \infty$ almost surely (and similarly at every vertex of $\mathcal{T}$). Let $C_r$ denote the effective conductance from the root $o$ of $\mathcal{T}$ to generation $r$ wired to potential $0$, and let $R_r = 1/C_r$.

**Lemma 3.1 (Tree conductances and spreading of current).**
1. *By finite-depth series–parallel reduction, $C_r$ is strictly decreasing in $r \ge 1$ and converges almost surely to $C := \lim_{r\to\infty} C_r$ satisfying*
   $$
   0 < C \le C_2 < S < \infty \quad \text{a.s.}, \qquad 0 < \mathbb{E}[C^{1-\alpha}] < \infty.
   $$
2. *Let $(p_i)_{i}$ be the terminal masses of the unique energy-minimizing unit flow from $o$ to generation $r$ in $\mathcal{T}$, and $(z_i)_{i}$ the corresponding marks at generation $r$. Then almost surely as $r \to \infty$,*
   $$
   \sum_i \frac{p_i^2}{z_i} \longrightarrow 0 \qquad \text{and} \qquad \sum_i p_i^2 \longrightarrow 0. \tag{5}
   $$
3. *For fixed $r \ge 1$ and positive level cutoffs $b_1, \dots, b_r > 0$, let $\mathcal{T}_r(b_1, \dots, b_r)$ be the finite subtree obtained by retaining only children at level $j$ with mark $\ge b_j$. As $\max_{1 \le j \le r} b_j \downarrow 0$, the retained conductance $C_r^{\mathrm{ret}} \uparrow C_r$ a.s., the minimizing unit flows converge in energy norm, and the terminal weights $(p_i^{\mathrm{ret}})$ converge to $(p_i)$ in $\ell^1$ and in $\sum_i (p_i^{\mathrm{ret}} - p_i)^2 / z_i \to 0$ a.s.*

*Proof.*
(1) At each interior vertex, combining a child edge of conductance $c$ in series with downstream conductance $d$ yields $cd/(c+d) < c$ (since $d < \infty$ a.s.), so $C_r$ decreases strictly with $C_2 < S < \infty$. To prove $C > 0$ a.s., retain only children with mark $\ge b_0 > 0$: each vertex has $\mathrm{Poisson}(b_0^{-\alpha})$ retained children. Choosing $b_0$ small so that $\Pr(\mathrm{Poisson}(b_0^{-\alpha}/2) \ge 2) \ge 1/2$, induction on depth shows every vertex of mark $\ge b_0$ roots a full binary subtree of retained vertices of all depths with probability $\ge 1/2$. An infinite binary subtree with all edge conductances $\ge b_0$ carries a unit flow (halving at each fork) of energy $\sum_{k \ge 1} 2^k (2^{-k})^2 / b_0 = 1/b_0 < \infty$. Since the root has infinitely many children a.s., at least one child has such an infinite binary subtree a.s. (its initial edge and first two child edges have positive conductances), so $C > 0$ a.s. Since $C \le S$ and $\Pr(S > b) \le K b^{-\alpha}$, $\mathbb{E}[C^{1-\alpha}] \le \mathbb{E}[S^{1-\alpha}] < \infty$.

(2) Restricting the generation-$r$ minimizing unit flow to generations $0, \dots, r-1$ gives a unit flow to generation $r-1$, which has energy at least $R_{r-1}$; hence the energy on the final edges to generation $r$ is at most $R_r - R_{r-1} \to 0$ as $r \to \infty$. Since each final edge to vertex $i$ has conductance at most $z_i$, we obtain $\sum_i p_i^2 / z_i \le R_r - R_{r-1} \to 0$. For $\sum_i p_i^2 \le \max_i p_i \to 0$, note that if $\limsup_{r\to\infty} \max_i p_i \ge \varepsilon > 0$, then by monotonicity of currents along tree paths and König's lemma (finitely many edges at each level can carry current $\ge \varepsilon$, because total energy is $\le 1/C < \infty$ and every edge carrying current $\ge \varepsilon$ must have conductance $\ge C \varepsilon^2$), there would exist an infinite ray of resistance at most $1/(C\varepsilon^2) < \infty$. Along any ray of finite resistance, the edge conductances—and hence vertex marks—must tend to $+\infty$, so the ray eventually stays above a threshold $B$ with $B^{-\alpha} < 1$. Yet the Galton–Watson process of descendants with marks $\ge B$ is subcritical (mean $B^{-\alpha} < 1$) and dies out a.s. from each of the countably many vertices of $\mathcal{T}$, a contradiction.

(3) By Dirichlet monotonicity, $C_r^{\mathrm{ret}}$ increases to $C_r$ as cutoffs decrease to $0$ (by induction on $r$ via series–parallel continuity). Extending the finite-tree minimizing unit flow $\theta^{\mathrm{ret}}$ by $0$ outside $\mathcal{T}_r$, orthogonality of the full minimizer $\theta$ to $\theta^{\mathrm{ret}} - \theta$ (which has zero net divergence at $o$ and is supported on finite depth with bounded voltages) gives $\|\theta^{\mathrm{ret}} - \theta\|_{\mathcal{E}}^2 = 1/C_r^{\mathrm{ret}} - 1/C_r \to 0$. In particular, on final edges $\sum_i (p_i^{\mathrm{ret}} - p_i)^2 / z_i \le \|\theta^{\mathrm{ret}} - \theta\|_{\mathcal{E}}^2 \to 0$, and coordinatewise convergence of nonnegative vectors summing to $1$ yields $\ell^1$ convergence by Scheffé's lemma. $\square$

---

## 4. Local Convergence at a Deep Site and Omitted-Edge Control

Fix $0 < \eta < R < \infty$, integer depth $r \ge 1$, and positive cutoffs $b_1, \dots, b_r > 0$. For any site $x \in Q_n$, explore outward from $x$ level by level up to depth $r$: set $L_0(x) = \{x\}$, and for $1 \le j \le r$, let $L_j(x)$ be the set of vertices at Hamming distance $j$ from $x$ that have a neighbor in $L_{j-1}(x)$ and satisfy $v_w \ge b_j$. Let $T_r(x)$ be the subgraph induced on $\bigcup_{j=0}^r L_j(x)$ by edges between $L_{j-1}(x)$ and $L_j(x)$, and let $T_{r-1}(x) := \bigcup_{j=0}^{r-1} L_j(x)$ be its set of internal vertices.

Let $C_{n,r}(x)$ be the effective conductance in $Q_n$ from $x$ to the wired Hamming sphere $\partial B(x, r) := \{w \in Q_n : \mathrm{dist}_H(x, w) = r\}$, and let $C_{n,r}^{\mathrm{ret}}(x)$ be the effective conductance in $T_r(x)$ from $x$ to $L_r(x)$ wired to potential $0$ (set $C_{n,r}^{\mathrm{ret}}(x) = 0$ if $L_r(x) = \emptyset$).

**Proposition 4.1 (Local convergence and $L^1$ omission control).**
*Assume $T_n \to \infty$. Uniformly over $u_x \in [\eta, R]$:*
1. *For fixed $r \ge 1$ and cutoffs $b_1, \dots, b_r > 0$, as $n \to \infty$: $T_r(x)$ is a tree with distinct flipped coordinates on all edges (hence no induced cross-edges) with probability $1 - O(1/n)$, its size is tight ($\mathbb{E}[|L_j(x)| \mid u_x] \le \prod_{i=1}^j b_i^{-\alpha}$), and the marked rooted network $(T_r(x), (v_w))$ converges in distribution to the truncated Poisson tree $\mathcal{T}_r(b_1, \dots, b_r)$.*
2. *Let $\Omega_{\mathrm{out}}(x)$ and $\Omega_{\mathrm{in}}(x)$ be the sums of conductances $c_{wy}$ over outward omitted edges ($w \in L_j(x)$, $0 \le j \le r-1$, $y \in \partial B(x, j+1) \setminus L_{j+1}(x)$) and inward omitted edges ($w \in L_j(x)$, $1 \le j \le r-1$, $y \in \partial B(x, j-1)$ not equal to the parent of $w$ in $T_r(x)$), respectively. Then:*
   $$
   \mathbb{E}[\Omega_{\mathrm{out}}(x) \mid u_x] \le K_1 \sum_{j=0}^{r-1} \left(\prod_{i=1}^j b_i^{-\alpha}\right) \left(b_{j+1}^{1-\alpha} + n^{1-1/\alpha}\right), \tag{6a}
   $$
   *and on the event $\{T_r(x) \text{ is a tree with } |T_r(x)| \le M_{\mathrm{cap}}\}$,*
   $$
   \mathbb{E}\!\left[\Omega_{\mathrm{in}}(x) \mathbf{1}_{\{T_r(x) \text{ tree},\, |T_r(x)| \le M_{\mathrm{cap}}\}} \,\Big|\, u_x\right] \le C(r, b_1, \dots, b_{r-1}, M_{\mathrm{cap}}, \alpha) \left(\frac{1}{n} + n^{-1/\alpha}\right). \tag{6b}
   $$
3. *For every fixed $r \ge 1$, uniformly over $u_x \in [\eta, R]$,*
   $$
   (S_x, C_{n,r}(x)) \;\Longrightarrow\; (S, C_r) \qquad (n \to \infty). \tag{7}
   $$

*Proof.*
(1) Every vertex in $L_j(x)$ is reached by an outward path of $j$ distinct vertices from $x$, of which there are at most $n^j$; each path passes $b_1, \dots, b_j$ with probability $\prod_{i=1}^j (b_i^{-\alpha}/n)$, so $\mathbb{E}[|L_j(x)| \mid u_x] \le \prod_{i=1}^j b_i^{-\alpha}$. Under any size cap $|T_r(x)| \le M_{\mathrm{cap}}$, exploring level by level: any two distinct parents at level $j-1$ share at most $2$ common outward neighbors at level $j$, so the probability that any shared candidate passes $b_j$ is at most $\binom{M_{\mathrm{cap}}}{2} \cdot 2 \cdot b_j^{-\alpha}/n = O(1/n)$. Likewise, reusing any of the $\le M_{\mathrm{cap}}$ earlier flipped coordinates costs at most $M_{\mathrm{cap}}^2 b_j^{-\alpha}/n = O(1/n)$, and two distinct parents recruiting the same fresh coordinate costs at most $n \cdot \binom{M_{\mathrm{cap}}}{2} (b_j^{-\alpha}/n)^2 = O(1/n)$. Excluding this $O(1/n)$ collision event leaves independent $\mathrm{Binomial}(n - O(1), b_j^{-\alpha}/n)$ counts with exact conditional Pareto($\alpha$) marks above $b_j$, which converge to independent Poisson point processes above $b_j$; meanwhile $v_x = u_x T_n \to \infty$.

(2) For (6a), conditional on levels $0, \dots, j$, each outward neighbor $y$ of $w \in L_j(x)$ is either omitted because $v_y < b_{j+1}$, so its mark is independent of levels $0, \dots, j$ and satisfies
$$
\mathbb{E}[v_y \mathbf{1}_{\{v_y < b_{j+1}\}}] \le n^{-1/\alpha} + \frac{b_{j+1}^{1-\alpha}}{n(1-\alpha)}.
$$
Summing over at most $n$ outward neighbors per parent $w \in L_j(x)$ and taking expectation over $|L_j(x)|$ gives (6a). (Setting $j=0$ also bounds the missing contribution to $S_x$ from level-$1$ marks below $b_1$.)

For (6b), reveal only the successes (vertices of $T_r(x)$ and their marks) and the identities of vertices tested at levels $1, \dots, r-1$. On $\{T_r(x) \text{ is a tree}, |T_r(x)| \le M_{\mathrm{cap}}\}$, every $w \in L_j(x)$ ($2 \le j \le r-1$) has at most $j - 1 < r$ inward omitted neighbors $y \in \partial B(x, j-1)$ (at $j = 1$, the sole inward neighbor is the root $x$). Conditional on the revealed exploration, each such inward omitted neighbor $y$ is either unexamined (so $v_y$ is an independent fresh mark) or failed an earlier threshold $b_i$ (so $v_y$ is stochastically dominated by an independent fresh mark). Moreover, conditional on $w$ being reached by a fixed path $P$ passing $b_1, \dots, b_j$, $v_w$ is conditioned only on $\{v_w \ge b_j\}$ (independent of $v_y$). Computing the exact expectation for independent fresh $v_y$ and $v_w$ conditioned on $v_w \ge b_j$:
$$
\begin{aligned}
\mathbb{E}[\min(v_w, v_y) \mid v_w \ge b_j]
&= \frac{1}{b_j^{-\alpha}/n} \int_0^\infty \Pr(v_w \ge \max(b_j, t))\Pr(v_y \ge t)\,dt \\
&\le \int_0^{b_j} \Pr(v_y \ge t)\,dt + \frac{n}{b_j^{-\alpha}} \int_{b_j}^\infty \frac{t^{-2\alpha}}{n^2}\,dt \\
&\le n^{-1/\alpha} + \frac{b_j^{1-\alpha}}{n(1-\alpha)} + \frac{b_j^{1-\alpha}}{n(2\alpha - 1)},
\end{aligned}
$$
where the second integral converges because $2\alpha > 1$. Summing over at most $r M_{\mathrm{cap}}$ inward omitted edges yields (6b).

(3) Extending the minimizing unit-voltage potential of $T_r(x)$ by $0$ outside $T_{r-1}(x)$ keeps all voltages in $[0,1]$, so by Dirichlet's principle
$$
C_{n,r}^{\mathrm{ret}}(x) \le C_{n,r}(x) \le C_{n,r}^{\mathrm{ret}}(x) + \Omega_{\mathrm{out}}(x) + \Omega_{\mathrm{in}}(x). \tag{8}
$$
Choosing $b_1, b_2, \dots, b_r$ successively small makes $\mathbb{E}[\Omega_{\mathrm{out}}(x) \mid u_x]$ (and the level-$1$ tail of $S_x$) arbitrarily small by (6a), while (6b) gives $\Omega_{\mathrm{in}}(x) \to 0$ in probability. Combining (1), (8), and Lemma 3.1(3) proves (7). $\square$

---

## 5. Double-Exponential Descent Flows of Depth $O(\log\log n)$

We now construct, for each anchor $x$, an automorphism-symmetric unit flow $\theta_1^{(x)}$ extending the minimizing flow on $T_r(x)$ out to $J = O(\log\log n)$ further levels.

### 5.1. Parameter selection

Fix $\alpha \in (1/2, 1)$ and define
$$
\beta := \frac{1}{2(1-\alpha)}, \qquad \delta := \frac{2\alpha - 1}{4\alpha}. \tag{9}
$$
Because $\alpha \in (1/2, 1)$, all key exponents are strictly positive:
$$
\beta > 1, \qquad \alpha - \beta(1-\alpha) = \alpha - \frac{1}{2} > 0, \qquad 1 + \frac{1}{\beta} - \frac{1}{\alpha} = \frac{(2\alpha - 1)(1-\alpha)}{\alpha} > 0, \qquad 2 - \frac{1}{\alpha} - 2\delta = \frac{2\alpha - 1}{2\alpha} > 0. \tag{10}
$$
Fix any small failure tolerance $p \in (0, 1/16)$. Choose a constant $b \in (0, 1/2)$ depending **only on $\alpha$ and $p$** such that:
1. $b^{-\alpha(\beta - 1)} \ge 2$ (geometric doubling: $a_{m-1}^{-\alpha} \le \frac{1}{2} a_m^{-\alpha}$ for all $m \ge 1$),
2. $b^{-\alpha \beta} \ge 64$ (so $\frac{1}{4} a_1^{-\alpha} \ge 16$), and
3. Writing $Y_m := b^{-\alpha \beta^m}$,
   $$
   \sum_{m=1}^{\infty} 2^m \, Y_m^{\frac{1}{\beta - 1}} \, e^{-0.05 \, Y_m} \le p. \tag{11}
   $$
(Such $b$ exists because $Y_m = Y_1^{\beta^{m-1}}$ grows double-exponentially in $m$, so the series converges and vanishes as $b \downarrow 0$.)

Define the raw descent thresholds $a_m^{\mathrm{raw}} := b^{\beta^m}$ ($m \ge 1$). For all sufficiently large $n$ (so that $2 (a_1^{\mathrm{raw}})^{-\alpha} \le n/8$), let $J = J(n) \ge 2$ be the unique integer such that
$$
2 (a_{J-1}^{\mathrm{raw}})^{-\alpha} \le \frac{n}{8} < 2 (a_J^{\mathrm{raw}})^{-\alpha},
$$
and set
$$
a_m := a_m^{\mathrm{raw}} = b^{\beta^m} \quad (1 \le m \le J-1), \qquad a_J := n^{-1/\alpha}. \tag{12}
$$
Observe that:
- $J = O_{b,\alpha}(\log\log n)$, since $\beta^{J-1} \le \frac{\log(n/16)}{\alpha \log(1/b)}$.
- By the doubling property $a_{m-1}^{-\alpha} \le \frac{1}{2} a_m^{-\alpha}$,
  $$
  \sum_{m=1}^{J-1} 2 a_m^{-\alpha} \le 4 a_{J-1}^{-\alpha} \le \frac{n}{4}. \tag{13}
  $$
- Since $a_m \ge (16/n)^{1/\alpha} > n^{-1/\alpha}$ for $1 \le m \le J-1$, $\Pr(v_z \ge a_m) = a_m^{-\alpha}/n$ is exact; and at level $J$, $\Pr(v_z \ge a_J) = 1$ identically.
- Because $a_{J-1}^\beta = a_J^{\mathrm{raw}} < (16/n)^{1/\alpha} = 16^{1/\alpha} a_J$, we have
  $$
  a_J > 16^{-1/\alpha} a_{J-1}^\beta \qquad \text{and} \qquad \frac{a_{J-1}^\alpha}{a_J^{1-\alpha}} \le 16^{\frac{1-\alpha}{\alpha}} a_{J-1}^{\alpha - 1/2}. \tag{14}
  $$

### 5.2. Automorphism-symmetric descent construction

Fix depth $r \ge 1$, cutoffs $b_1, \dots, b_r > 0$, and size cap $M_{\mathrm{cap}}$. Condition on $T_r(x)$ being a tree of size $\le M_{\mathrm{cap}}$ with distinct flipped coordinates on all its edges. For each leaf $y \in L_r(x)$ independently, attempt a $J$-step descent as follows:
- Initially forbid the set $F_0$ of all coordinates flipped anywhere in $T_r(x)$ (note $|F_0| \le M_{\mathrm{cap}}$).
- Recursively at descent level $m \in \{1, \dots, J-1\}$, for every active vertex $w$ at level $m-1$ (starting at $y$ for $m=1$) with forbidden coordinate set $F(w)$: test **all** allowed neighbors $\{w \oplus e_j : j \notin F(w)\}$, and let $S(w)$ be the set of allowed coordinates $j \notin F(w)$ whose neighbor $w \oplus e_j$ satisfies $v_{w \oplus e_j} \ge a_m$.
  - Require the branching count to satisfy
    $$
    \frac{1}{4} a_m^{-\alpha} \le |S(w)| \le 2 a_m^{-\alpha}. \tag{15}
    $$
  - If (15) holds, recruit all children $\{w \oplus e_j : j \in S(w)\}$, split the incoming flow mass at $w$ **equally** among all $|S(w)|$ children, and set $F(w \oplus e_j) := F(w) \cup S(w)$ (forbidding **all** recruited sibling coordinates $S(w)$ farther down each path).
- At the final level $m = J$: for each active vertex $w$ at level $J-1$, recruit **all** allowed neighbors $\{w \oplus e_j : j \notin F(w)\}$ (every one has $v_{w \oplus e_j} \ge n^{-1/\alpha} = a_J$ deterministically) and split the incoming mass equally among all $n - |F(w)|$ children.

Say that leaf $y \in L_r(x)$ **succeeds** if (15) holds at every descendant of $y$ across levels $1 \le m \le J-1$.

**Proposition 5.1 (Properties of the double-exponential descent).**
*For all sufficiently large $n$ (so that $M_{\mathrm{cap}} + n/4 \le n/2$), conditional on $T_r(x)$ being a tree with $|T_r(x)| \le M_{\mathrm{cap}}$ and distinct flipped coordinates:*
1. *(Tree property and symmetry).* *The descent exploration across all leaves $y \in L_r(x)$ visits strictly distinct vertices (forming a tree $F_1(x) \subseteq B(x, d)$ of depth $d := r + J$), every vertex tested at level $m \ge 1$ lies outside $B(x, r)$ and is fresh, and the construction is invariant under the full automorphism group of $Q_n$ (translations and coordinate permutations).*
2. *(Success probability).* *Each leaf $y \in L_r(x)$ succeeds with conditional probability at least $1 - p$.*
3. *(Energy and endpoint spread).* *Let $(p_y, z_y)_{y \in L_r(x)}$ be the minimizing unit-flow terminal masses and marks of $T_r(x)$. Set*
   $$
   N_m^- := \prod_{s=1}^m \left(\frac{1}{4} a_s^{-\alpha}\right) \quad (1 \le m \le J-1), \qquad N_J^- := N_{J-1}^- \cdot \frac{n}{2}. \tag{16}
   $$
   *For any successful leaf $y$, the added descent energy from $y$ to level $J$ is at most*
   $$
   \frac{p_y^2}{z_y} + C_{\mathrm{desc}}(b, \alpha) \, p_y^2, \qquad C_{\mathrm{desc}}(b, \alpha) := \frac{4}{b^{\beta(1-\alpha)}} + 16 \cdot 16^{\frac{1-\alpha}{\alpha}} \sum_{m=1}^\infty b^{(\alpha - 1/2)\beta^m} < \infty, \tag{17}
   $$
   *and every vertex $w$ at descent level $m \in \{1, \dots, J\}$ carries flow at most $p_y / N_m^-$. Moreover,*
   $$
   N_J^- \ge c_1(\alpha) \, n^{1 + \frac{1}{\beta}} \qquad \text{with } 1 + \frac{1}{\beta} > \frac{1}{\alpha}. \tag{18}
   $$

*Proof.*
(1) Along any path up to level $J-1$, the forbidden set has size $|F(w)| \le M_{\mathrm{cap}} + \sum_{m=1}^{J-1} 2 a_m^{-\alpha} \le M_{\mathrm{cap}} + n/4 \le n/2$ by (13), so $n - |F(w)| \ge n/2$ at every step. Take any two distinct vertices $u \neq u'$ in the descent forest: if they descend from different leaves of $T_r(x)$, they differ on coordinates in $F_0$ (which are never flipped in the descent); if they descend from the same leaf and diverge at ancestor $w$ via $j_1 \neq j_2 \in S(w)$, then because all of $S(w)$ is forbidden below $w$, $u$ has $j_1$ flipped and $j_2$ unflipped relative to $w$ whereas $u'$ has $j_2$ flipped and $j_1$ unflipped. Hence all vertices in $F_1(x)$ are distinct, and every descent vertex increases Hamming distance from $x$ by $1$ at each step (since no coordinate from $x$ to $w$ is ever reused). Testing all allowed coordinates preserves coordinate-permutation and translation symmetry.

(2) Fix a leaf $y \in L_r(x)$. At level $m \in \{1, \dots, J-1\}$, there are at most $N_{m-1}^+ := \prod_{s=1}^{m-1} (2 a_s^{-\alpha}) \le 2^{m-1} b^{-\alpha \frac{\beta^m - \beta}{\beta-1}} \le 2^{m-1} Y_m^{\frac{1}{\beta-1}}$ active parents $w$ descending from $y$. For each active parent $w$, conditional on earlier levels, $|S(w)| \sim \mathrm{Binomial}(n - |F(w)|, a_m^{-\alpha}/n)$ with mean $\mu_w \in [\frac{1}{2} a_m^{-\alpha}, a_m^{-\alpha}] = [\frac{1}{2} Y_m, Y_m]$. By the multiplicative Chernoff bound ($\Pr(\mathrm{Bin} < \frac{1}{2}\mu) \le e^{-\mu/8}$ and $\Pr(\mathrm{Bin} > 2\mu) \le e^{-\mu/3}$),
$$
\Pr\!\left(|S(w)| \notin \left[\tfrac{1}{4} Y_m, 2 Y_m\right]\right) \le e^{-Y_m / 16} + e^{-Y_m / 3} \le 2 e^{-0.05 Y_m}.
$$
Taking a union bound over all $m = 1, \dots, J-1$ and all at most $N_{m-1}^+$ parents at level $m-1$ gives failure probability at most $\sum_{m=1}^{J-1} 2^m Y_m^{\frac{1}{\beta-1}} e^{-0.05 Y_m} \le p$ by (11). Level $J$ never fails.

(3) At descent level $m = 1$, $y$ splits mass $p_y$ equally among $d_1 \ge \frac{1}{4} a_1^{-\alpha}$ edges of conductance $\ge \min(z_y, a_1)$, contributing energy
$$
d_1 \frac{(p_y / d_1)^2}{\min(z_y, a_1)} \le \frac{p_y^2}{d_1 z_y} + \frac{p_y^2}{d_1 a_1} \le \frac{p_y^2}{z_y} + \frac{4 p_y^2}{a_1^{1-\alpha}}.
$$
At level $m \in \{2, \dots, J\}$, let $E_{m-1}(y) = \sum_{w \text{ at level } m-1} \theta(w)^2$. Splitting each $\theta(w)$ equally among $d_m(w) \ge d_m^- := \frac{1}{4} a_m^{-\alpha}$ (or $d_J^- := n/2 = \frac{1}{2} a_J^{-\alpha}$) children gives $E_m(y) \le E_{m-1}(y) / d_m^-$ and level-$m$ energy at most
$$
\sum_{w} d_m(w) \frac{(\theta(w)/d_m(w))^2}{a_m} \le \frac{E_{m-1}(y)}{d_m^- a_m} \le \frac{p_y^2}{N_m^- a_m} \le \frac{p_y^2}{d_{m-1}^- d_m^- a_m} \le \frac{16 p_y^2 a_{m-1}^\alpha}{a_m^{1-\alpha}}.
$$
Using $a_{m-1}^\alpha / a_m^{1-\alpha} = b^{(\alpha - 1/2)\beta^{m-1}}$ for $2 \le m \le J-1$ and (14) for $m = J$ gives (17). Finally, by (14), $a_{J-1}^{-\alpha} > 16^{-1} n^{1/\beta}$, so $N_J^- \ge (\frac{1}{4} a_{J-1}^{-\alpha})(n/2) > \frac{1}{128} n^{1 + 1/\beta}$, proving (18). $\square$

---

## 6. Resolvent Variational Problem and Universal Upper Bound

Let $h : (0,\infty) \times (0,\infty) \to [0,1]$ be continuous with compact support in the first variable inside $[\eta_0, R_0] \subset (0,\infty)$, and put $h_x := h(u_x, S_x)$. For fixed $\lambda > 0$, define
$$
J(f) := \frac{1}{M}\left(\mathcal{E}(f) + \lambda \sum_{x \in Q_n} u_x (f(x) - h_x)^2\right). \tag{19}
$$
The unique minimizer $f_n$ solves $L f_n + \lambda u (f_n - h) = 0$, i.e., $(\lambda - G) f_n = \lambda h$, so $f_n \in [0,1]$ by clipping and
$$
\bar f_n := \frac{1}{V} \sum_{x \in Q_n} f_n(x) = \int_0^\infty \lambda e^{-\lambda t} \left(\frac{1}{V} \sum_{x \in Q_n} (e^{tG} h)(x)\right) dt. \tag{20}
$$
Moreover, comparing $f_n$ with the zero function gives $J(f_n) \le J(0) = \frac{\lambda}{M} \sum_{\eta_0 \le u_x \le R_0} u_x h_x^2 = O_{\Pr}(1)$, hence $\mathcal{E}(f_n) = O_{\Pr}(M)$.

Define the scalar reduced conductance and limiting quadratic functional:
$$
w_\lambda(u, c) := \frac{\lambda u c}{\lambda u + c} = \min_{z \in \mathbb{R}} \frac{c(z-b)^2 + \lambda u(z-h)^2}{(b-h)^2}, \qquad \Phi(b) := \int_0^\infty \mathbb{E}\!\left[w_\lambda(u, C)(b - h(u, S))^2\right] \mu(du). \tag{21}
$$
Since $w_\lambda(u, C) \le \min(S, \lambda u)$, Lemma 2.1(4) implies $\Phi(b) < \infty$ for all $b \in \mathbb{R}$, with strictly positive quadratic coefficient $A_\lambda := \int_0^\infty \mathbb{E}[w_\lambda(u, C)]\,\mu(du) > 0$ and unique minimizer
$$
b_\lambda := \frac{\int_0^\infty \mathbb{E}[w_\lambda(u, C) h(u, S)]\,\mu(du)}{\int_0^\infty \mathbb{E}[w_\lambda(u, C)]\,\mu(du)} \in [0,1]. \tag{22}
$$

**Lemma 6.1 (Fixed-depth empirical convergence under (1) alone).**
*Assume (1). Fix $0 < \eta < R < \infty$, $r \ge 1$, and any bounded continuous function $F(u, S, C)$. Then in probability,*
$$
\frac{1}{M} \sum_{x \in A} F(u_x, S_x, C_{n,r}(x)) \;\xrightarrow{\;\Pr\;}\; \int_\eta^R \mathbb{E}[F(u, S, C_r)]\,\mu(du), \qquad A := \{x \in Q_n : \eta \le u_x \le R\}. \tag{23}
$$
*More generally, any bounded local observable $Y_x$ measurable in $B(x, \rho_n)$ with $|B(0, 2\rho_n)| / 2^n \to 0$ and supported on $\{x \in A\}$ satisfies $\mathrm{Var}(M^{-1}\sum_x Y_x) = O(M^{-1} + |B(0, 2\rho_n)| / 2^n) \to 0$.*

*Proof.*
Expectations converge by Proposition 4.1(3) and Lemma 2.1(2). For the variance, pairs $(x, x')$ with $\mathrm{dist}_H(x, x') > 2\rho_n$ have disjoint balls and zero covariance; diagonal pairs $x = x'$ contribute $O(V \cdot (M/V) / M^2) = O(1/M)$; distinct nearby pairs $1 \le \mathrm{dist}_H(x, x') \le 2\rho_n$ require both $u_x, u_{x'} \in [\eta, R]$ (independent events, probability $O((M/V)^2)$), contributing at most $O(V \cdot |B(0, 2\rho_n)| \cdot (M/V)^2 / M^2) = O(|B(0, 2\rho_n)| / V) \to 0$. $\square$

**Proposition 6.2 (Tree-isolated upper bound under (1) alone).**
*Assume (1). For every fixed $b \in [0, 1]$, $J(f_n) \le \Phi(b) + o_{\Pr}(1)$.*

*Proof.*
Fix $0 < \eta < \eta_0 \le R_0 < R < \infty$, depth $r \ge 2$, cutoffs $b_1, \dots, b_r > 0$, and size cap $M_{\mathrm{cap}}$. Call a site $x$ *deep* if $u_x \ge \eta$, and call an anchor $x \in A = \{\eta \le u_x \le R\}$ **tree-isolated** if:
(i) $T_r(x)$ is a tree with $|T_r(x)| \le M_{\mathrm{cap}}$, and
(ii) no other deep site $x' \neq x$ ($u_{x'} \ge \eta$) satisfies $\mathrm{dist}_H(T_{r-1}(x), T_{r-1}(x')) \le 1$.

*Bound on non-isolation probability.* If (ii) fails for $x$, concatenating paths from $x$ to $w \in T_{r-1}(x)$, an optional edge to $w' \in T_{r-1}(x')$, and from $w'$ to $x'$, and erasing loops produces a simple path $x = v_0 \sim v_1 \sim \dots \sim v_L = x'$ of length $1 \le L \le 2r - 1$ whose intermediate vertices all have mark $\ge b_* := \min_{1 \le j \le r-1} b_j$ and whose endpoint $x'$ has $v_{x'} \ge \eta T$. Since $v_1, \dots, v_L$ are distinct and distinct from $x$,
$$
\Pr\big(\text{(ii) fails for } x \mid u_x\big) \le \sum_{L=1}^{2r-1} n^L \left(\frac{b_*^{-\alpha}}{n}\right)^{L-1} \frac{(\eta T)^{-\alpha}}{n} = \frac{\eta^{-\alpha}}{T^\alpha} \sum_{L=1}^{2r-1} b_*^{-\alpha(L-1)} = O_{r, b_*, \eta}(T^{-\alpha}) \longrightarrow 0. \tag{24}
$$

*Test function.* Define $f : Q_n \to [0, 1]$ by setting $f \equiv b$ initially, and modifying $f$ only on two separated sets:
- For every tree-isolated anchor $x$: set $f(x) := z_x$, the minimizer of $C_{n,r}^{\mathrm{ret}}(x)(z-b)^2 + \lambda u_x(z-h_x)^2$, and on $T_{r-1}(x) \setminus \{x\}$ set $f$ to the harmonic extension on $T_r(x)$ with boundary value $b$ on $L_r(x)$.
- For every extreme site $x$ with $u_x > R$: set $f(x) := h_x$ if $S_x < \lambda u_x$, else keep $f(x) := b$.

By condition (ii), the modified sets $T_{r-1}(x)$ (for tree-isolated anchors $x$) and $\{y : u_y > R\}$ are pairwise at graph distance $\ge 2$, so no edge connects any two distinct modified regions, and every vertex $w \in T_{r-1}(x) \setminus \{x\}$ satisfies $u_w < \eta$ (so $h_w = 0$). Also $f(z) \in [0,1]$ everywhere. Consequently, $J(f)$ decomposes cleanly:
1. *Tree-isolated anchors (internal edges of $T_r(x)$ plus central penalty):* exactly
   $$
   \frac{1}{M} \sum_{x \text{ tree-iso}} w_\lambda(u_x, C_{n,r}^{\mathrm{ret}}(x))(b - h_x)^2 \le \frac{1}{M} \sum_{x \in A} w_\lambda(u_x, C_{n,r}(x))(b - h_x)^2.
   $$
2. *Omitted edges incident to $T_{r-1}(x)$ (tree-isolated $x$):* every edge $\{w, y\}$ with $w \in T_{r-1}(x)$ and $y \notin T_r(x)$ has $f(y) = b$ and $(f(w) - b)^2 \le 1$, contributing at most $M^{-1} \sum_{x \text{ tree-iso}} (\Omega_{\mathrm{out}}(x) + \Omega_{\mathrm{in}}(x))$.
3. *Non-isolated anchors:* each stays at $b$ and has penalty $\le \lambda R$, contributing at most $\lambda R \cdot |A \setminus A_{\mathrm{iso}}| / M$.
4. *Extreme sites ($u_x > R$):* switched sites contribute edge energy at most $S_x$ and penalty $0$; unswitched sites contribute penalty at most $\lambda u_x$ and zero new edge energy, giving at most $M^{-1} \sum_{u_x > R} \min(S_x, \lambda u_x)$.
5. *Shallow sites ($u_x < \eta$, including $T_{r-1}(x) \setminus \{x\}$):* all have $h_x = 0$ and $f(x) \in [0,1]$, contributing at most $\lambda M^{-1} \sum_{u_x < \eta} u_x$.

By Proposition 4.1(1)–(2), (24), and Lemma 2.1(3)–(4), for any $\varepsilon > 0$ we may choose $\eta$ small and $R$ large (making terms 4 and 5 have expectation $< \varepsilon$), then $r$ large (so $\int_\eta^R \mathbb{E}[w_\lambda(u, C_r)(b - h(u, S))^2]\mu(du) \le \Phi(b) + \varepsilon$ by monotone convergence $C_r \downarrow C$), then $b_1, \dots, b_r$ successively small and $M_{\mathrm{cap}}$ large (making $\mathbb{E}[\Omega_{\mathrm{out}}]$ and the non-tree/cap fraction arbitrarily small), and finally let $n \to \infty$ (sending $\Omega_{\mathrm{in}}$ and (24) to $0$ and applying Lemma 6.1 to term 1). Since $J(f_n) \le J(f)$, Markov's inequality yields $J(f_n) \le \Phi(b) + o_{\Pr}(1)$. $\square$

---

## 7. Lower Bound and Uniform Reference-Voltage Inequality Across All Scales

To prove both $J(f_n) \ge \Phi(\bar f_n) - o_{\Pr}(1)$ and the uniform reference-voltage inequality (needed in Section 8 to recover deterministic ages), we split any subsequence of $(n, T_n)$ satisfying (1) into two exhaustive regimes:
- **Regime 1 (early / intermediate / sub-exponential scales):** $\log T_n \le (\log n)^2$.
- **Regime 2 (large scales):** $\log T_n > (\log n)^2$.

First we define the common set of locally good anchors $A_1 \subseteq A = \{\eta \le u_x \le R\}$ with flows constructed in Section 5. Fix tolerances $0 < c_0 < c_1 < \infty$, $\xi, \gamma > 0$, and $p \in (0, 1/16)$ small enough that $(1 - \sqrt{p})^{-2} \le 1 + \frac{c_0 \xi}{16}$. Choose $b = b(\alpha, p)$ as in Section 5.1; then by Lemma 3.1(2) choose $r$ large enough that on $\mathcal{T}$, $\sum_i p_i^2/z_i + C_{\mathrm{desc}}(b, \alpha)\sum_i p_i^2 \le \xi/16$ except on probability $\le \gamma/8$. Next choose cutoffs $b_1, \dots, b_r > 0$ and cap $M_{\mathrm{cap}}$ via Lemma 3.1(3) and Proposition 4.1 so that, for all large $n$, uniformly on $u_x \in [\eta, R]$, the following event $G_x$ fails with conditional probability at most $\gamma$:
- $c_0 \le C_{n,r}(x) \le c_1$ implies: $T_r(x)$ is a tree with $|T_r(x)| \le M_{\mathrm{cap}}$ and distinct flipped coordinates, $1/C_{n,r}^{\mathrm{ret}}(x) \le 1/C_{n,r}(x) + \xi/16$, $\sum_{y \in L_r(x)} (p_y^2/z_y + C_{\mathrm{desc}}(b,\alpha) p_y^2) \le \xi/8$, and the successful leaves of $T_r(x)$ in the depth-$J$ descent carry total mass at least $1 - \sqrt{p}$ (by Proposition 5.1(2) and Markov's inequality, conditional failure probability $\le \sqrt{p}$, chosen $\le \gamma/4$).

Set
$$
A_0 := \{x \in A : c_0 \le C_{n,r}(x) \le c_1\}, \qquad A_1 := \{x \in A_0 : G_x \text{ holds}\}. \tag{25}
$$
For each $x \in A_1$, delete all unsuccessful leaves from $T_r(x)$ (which only reduces currents and energy on $T_r(x)$), extend each successful leaf via its depth-$J$ descent, and renormalize by the retained mass $\ge 1 - \sqrt{p} \ge 1/2$. This yields a unit flow $\theta_1^{(x)}$ supported on a tree $F_1(x) \subseteq B(x, d)$ ($d = r + J = O(\log\log n)$) from $x$ to an endpoint probability distribution $p_1^{(x)}$ supported on level $J$, satisfying:
$$
\|\theta_1^{(x)}\|_{\mathcal{E}}^2 := \sum_{e \in E(Q_n)} \frac{(\theta_1^{(x)}(e))^2}{c_e} \le R_x := \frac{1}{C_{n,r}(x)} + \frac{\xi}{2}, \qquad \frac{1}{c_1} \le R_x \le \frac{1}{c_0} + \frac{\xi}{2}. \tag{26}
$$
Moreover, at every descent level $m \in \{1, \dots, J\}$, every vertex $w$ (and edge $e$ entering $w$) carries flow $|\theta_1^{(x)}(w)| \le 2 / N_m^-$ (in particular $|\theta_1^{(x)}(e)| \le 2 / (\frac{1}{4} a_1^{-\alpha}) \le 1/8$ since $a_1^{-\alpha} \ge 64$).

Let $A_2 \subseteq A_1$ consist of those $x \in A_1$ such that no other deep site $x' \neq x$ ($u_{x'} \ge \eta$) satisfies $\mathrm{dist}_H(T_r(x), T_r(x')) \le 1$. By the same path bound as (24) (with length $L \le 2r + 1$), $\mathbb{E}[|A_1 \setminus A_2|] = O(M T^{-\alpha}) = o(M)$, and the retained trees $\{T_r(x) : x \in A_2\}$ are pairwise disjoint.

---

### 7.1. Regime 1 ($\log T_n \le (\log n)^2$): Flow-overlap Schur bound and load pruning

On $A_2$, define the flow-overlap row sums, level-$m$ edge loads, and endpoint loads:
$$
D(x) := \sum_{x' \in A_2 \setminus \{x\}} \frac{1}{\sqrt{R_x R_{x'}}} \sum_{e \in E} \frac{|\theta_1^{(x)}(e)|\,|\theta_1^{(x')}(e)|}{c_e},
$$
$$
U_1^{(m)}(e) := \sum_{x \in A_2} |\theta_1^{(x)}(e)| \mathbf{1}_{\{e \text{ at level } m \text{ of } F_1(x)\}} \quad (0 \le m \le J), \qquad W_1(y) := \sum_{x \in A_2} p_1^{(x)}(y) \quad (y \in Q_n),
$$
where $m = 0$ denotes all edges inside $T_r(x)$ (note $U_1^{(0)}(e) \le 1$ deterministically because $\{T_r(x) : x \in A_2\}$ are pairwise disjoint). Set the endpoint load cap
$$
W_{\max} := n^{1 - \frac{1}{\alpha} - 2\delta}. \tag{27}
$$

**Lemma 7.1 (First-meeting bounds on overlaps, edge loads, and endpoint loads).**
*Under (1), with all parameters $r, b_1, \dots, b_r, b, c_0, c_1, \eta, R$ fixed:*
$$
\mathbb{E}\!\left[\frac{1}{M} \sum_{x \in A_2} D(x)\right] = O\!\left(T^{-\alpha}\right), \qquad \mathbb{E}\!\left[\frac{1}{M} \sum_{m=1}^J \sum_{e \in E} U_1^{(m)}(e)\mathbf{1}_{\{U_1^{(m)}(e) > 1\}}\right] = O\!\left(T^{-\alpha}\right), \tag{28a}
$$
$$
\mathbb{E}\!\left[\frac{1}{M} \sum_{y \in Q_n} W_1(y) \mathbf{1}_{\{W_1(y) > W_{\max}\}}\right] = O\!\left(n^{\frac{1}{\alpha} - 1 - \frac{1}{\beta} + 2\delta} + \frac{(\log n)^C}{n^{2 - \frac{1}{\alpha} - 2\delta} T^\alpha}\right) = o(1). \tag{28b}
$$

*Proof.*
*Step 1: Downstream energy bound.* For any $x \in A_2$ and any vertex $z \in F_1(x)$ at descent level $i \in \{1, \dots, J-1\}$, the mass entering $z$ is at most $2/N_i^-$, and the sub-flow $\theta_1^{(x)}|_z$ downstream of $z$ has energy
$$
\mathcal{E}_{\mathrm{down}}(\theta_1^{(x)}|_z) \le \sum_{m=i+1}^J \frac{(2/N_i^-)^2}{(N_m^-/N_i^-) a_m} \le \frac{4}{(N_i^-)^2} \cdot \frac{C_0}{a_{i+1}^{1-\alpha}}, \tag{29}
$$
because the $m = i+1$ term is $\frac{16}{(N_i^-)^2 a_{i+1}^{1-\alpha}}$ and each subsequent term $m \ge i+2$ shrinks by a factor $\frac{4 a_{m-1}}{a_m^{1-\alpha}} \le 4 \cdot 16^{(1-\alpha)/\alpha} a_{m-1}^{1 - \beta(1-\alpha)} \le 1/2$ (since $1 - \beta(1-\alpha) > 1 - \alpha > 0$ and $b$ is small). If $z \in T_r(x)$ (depth $s \in \{0, \dots, r\}$), then $\mathcal{E}_{\mathrm{down}}(\theta_1^{(x)}|_z) \le R_x \le 2/c_0$.

*Step 2: First-meeting decomposition for shared edges.* Let $x \neq x' \in A_2$ share an edge $e = \{u, v\} \in F_1(x) \cap F_1(x')$. Let $P_x(e) = (x = w_0, \dots, w_k)$ and $P_{x'}(e) = (x' = w'_0, \dots, w'_{k'})$ be the unique simple paths in the trees $F_1(x)$ and $F_1(x')$ ending at $e = \{w_{k-1}, w_k\} = \{w'_{k'-1}, w'_{k'}\}$. Let $z$ be the first vertex of $P_x(e)$ belonging to $P_{x'}(e)$. Since $w_{k-1} \in P_{x'}(e)$, $z \neq w_k$. Thus exactly one of two exhaustive cases occurs:
- **(A) Vertex first meeting:** $z \neq w'_{k'}$. Then $e$ lies strictly downstream of $z$ in both $F_1(x)$ and $F_1(x')$, and the prefixes $P_x[x \to z)$ and $P_{x'}[x' \to z)$ are vertex-disjoint. Summing over all edges $e$ below a fixed vertex-first-meeting $z$ and applying Cauchy–Schwarz yields
  $$
  \sum_{e \text{ below } z} \frac{|\theta_1^{(x)}(e)|\,|\theta_1^{(x')}(e)|}{c_e} \le \sqrt{\mathcal{E}_{\mathrm{down}}(\theta_1^{(x)}|_z)\,\mathcal{E}_{\mathrm{down}}(\theta_1^{(x')}|_z)}. \tag{30}
  $$
- **(B) Head-on edge meeting:** $z = w'_{k'}$. Because $P_x(e)$ is simple and $w_{k-1} \in \{w'_{k'-1}, w'_{k'}\}$, we must have $w_{k-1} = w'_{k'}$ and $w_k = w'_{k'-1}$. Thus $P_x[x \to w_{k-1}]$ and $P_{x'}[x' \to w'_{k'-1}]$ are completely vertex-disjoint simple paths meeting head-on across the single edge $e = \{w_{k-1}, w'_{k'-1}\}$.

Because the bounds in (29)–(30) are deterministic functions of the depths $(s, s')$ of $z$ (or $(m, m')$ of $e$) and $R_x \ge 1/c_1$, we upper-bound the indicator of $\{x, x' \in A_2, P_1 \subset F_1(x), P_2 \subset F_1(x')\}$ by the monotone product event that the distinct vertices along the disjoint paths exceed their respective level mark thresholds!

*Step 3: Expectation of Case (A) for $D(x)$.* Fix $z \in Q_n$ ($V$ choices) at depth $s$ from $x$ and $s'$ from $x'$; by symmetry assume $s \le s'$. Since $T_r(x) \cap T_r(x') = \emptyset$ on $A_2$, we must have $s' = r + i'$ with $1 \le i' \le J - 1$. Write $B_r := \prod_{j=1}^r b_j^{-\alpha}$.
For any simple path $P_1$ of length $r + i$ ($i \ge 1$) from $z$ to $x$, the $r + i$ vertices of $P_1 \setminus \{z\}$ are distinct, so the expected count of threshold-passing paths $P_1$ from $z$ is at most
$$
n^{r+i} \cdot \frac{\eta^{-\alpha}}{n T^\alpha} \left(\prod_{j=1}^r \frac{b_j^{-\alpha}}{n}\right) \left(\prod_{m=1}^{i-1} \frac{a_m^{-\alpha}}{n}\right) = \frac{\eta^{-\alpha} B_r}{T^\alpha} \cdot 4^{i-1} N_{i-1}^- = \frac{\eta^{-\alpha} B_r}{T^\alpha} \cdot 4^i N_i^- a_i^\alpha, \tag{31}
$$
where every single factor of $n$ cancels! Similarly, for $s \in \{0, \dots, r\}$, the expected count of threshold-passing paths of length $s$ from $z$ to $x$ is at most $\eta^{-\alpha} B_r T^{-\alpha}$ (for $s = 0$, i.e. $z = x$, count is $1$ and $v_z \ge \eta T$).
- *Subcase (A1): $s = r + i$ with $1 \le i \le i' \le J - 1$.* Here $v_z \ge \max(a_i, a_{i'}) = a_i$ (probability $a_i^{-\alpha}/n$). Multiplying $V \cdot (a_i^{-\alpha}/n)$, the independent path counts (31) for $P_1$ and $P_2$, and the deterministic bound (29)–(30), then dividing by $M = V/(n T^\alpha)$: the factors $V/(n M) = T^\alpha$, $a_i^{-\alpha} a_i^\alpha = 1$, and $N_i^- N_{i'}^- / (N_i^- N_{i'}^-) = 1$ all cancel identically, leaving at most
  $$
  \frac{C_1}{T^\alpha} \cdot 4^{i + i'} \frac{a_{i'}^\alpha}{\sqrt{a_{i+1}^{1-\alpha} a_{i'+1}^{1-\alpha}}} \le \frac{C_1}{T^\alpha} \cdot 16^{i'} \frac{a_{i'}^\alpha}{a_{i'+1}^{1-\alpha}} \le \frac{C_1'}{T^\alpha} \cdot 16^{i'} b^{(\alpha - 1/2)\beta^{i'}},
  $$
  using $a_{i+1} \ge a_{i'+1}$ and (14) if $i' = J - 1$. Since $\alpha - 1/2 > 0$ and $\beta > 1$, summing over $1 \le i \le i' \le J - 1$ gives $\le C_2 T^{-\alpha}$ (double-exponential convergence!).
- *Subcase (A2): $s \in \{0, \dots, r\}$ and $s' = r + i'$ ($1 \le i' \le J - 1$).* Here $v_z \ge b_*' := \min(b_1, \dots, b_r, a_1)$ (or $v_z \ge \eta T$ if $s = 0$). Multiplying and dividing by $M$ cancels $N_{i'}^-$ and leaves at most
  $$
  \frac{C_1''}{T^\alpha} \cdot 4^{i'} \frac{a_{i'}^\alpha}{a_{i'+1}^{(1-\alpha)/2}} \le \frac{C_1'''}{T^\alpha} \cdot 4^{i'} b^{(\alpha - \frac{\beta}{2}(1-\alpha))\beta^{i'}},
  $$
  which also sums over $1 \le i' \le J - 1$ to $O(T^{-\alpha})$ since $\alpha - \frac{\beta}{2}(1-\alpha) > \alpha - \frac{1}{2} > 0$.

*Step 4: Expectation of Case (B) (head-on edge meetings) for $D(x)$.* Fix an ordered edge $(u, v)$ ($n V$ choices), where $x$ traverses $u \to v$ at level $m$ and $x'$ traverses $v \to u$ at level $m'$; assume $m \le m'$ and $m' \ge 1$ (since $T_r(x) \cap T_r(x') = \emptyset$).
- If $1 \le m < m' \le J$: $v_u \ge a_{m-1}$ (for $m=1$, $v_u \ge b_r$), $v_v \ge a_m$, and $c_{uv} \ge \min(b_r, a_m)$ (in fact $c_{uv} \ge a_m$ for $m \ge 2$). Using $N_{m-1}^-/N_m^- = 4 a_m^\alpha$ ($m \ge 2$) and $N_{m'-1}^-/N_{m'}^- \le 4 a_{m'}^\alpha$ (for $m' = J$, $N_{J-1}^-/N_J^- = 2/n = 2 a_J^\alpha$), multiplying $n V$, mark probabilities, disjoint path counts (31) to $u$ and $v$, and $\frac{4}{N_m^- N_{m'}^- c_{uv}}$, then dividing by $M$:
  - For $m \ge 2$: all factors of $n$, $a_{m-1}^\alpha$, $a_m^\alpha$, $N_m^-$, $N_{m'}^-$ cancel, leaving at most $\frac{C_3}{T^\alpha} 16^{m'} \frac{a_{m'-1}^\alpha a_{m'}^\alpha}{a_m} \le \frac{C_3}{T^\alpha} 16^{m'} \frac{a_{m'}^\alpha}{a_{m'-1}^{1-\alpha}}$ (since $m \le m'-1 \implies a_m \ge a_{m'-1}$). For $m' \le J - 1$, $a_{m'}^\alpha / a_{m'-1}^{1-\alpha} = a_{m'-1}^{\beta\alpha - (1-\alpha)}$ with $\beta\alpha - (1-\alpha) > 2\alpha - 1 > 0$; for $m' = J$, $a_J^\alpha / a_{J-1}^{1-\alpha} = n^{-1} a_{J-1}^{-(1-\alpha)} \le (16)^{\frac{1-\alpha}{\alpha}} n^{\frac{1}{\alpha} - 2}$ (crushing $16^J = (\log n)^{O(1)}$).
  - For $m \in \{0, 1\}$: $c_{uv} \ge b_*'$ is a fixed constant, giving $\frac{C_3'}{T^\alpha} 4^{m'} a_{m'-1}^\alpha a_{m'}^\alpha$, which sums to $O(T^{-\alpha})$.
- If $1 \le m = m' \le J$: both $u$ and $v$ lie at level $m-1$ (for $m \ge 2$, $v_u, v_v \ge a_{m-1}$ and $c_{uv} \ge a_{m-1}$; for $m = 1$, $v_u, v_v \ge b_r$ and $c_{uv} \ge b_r$). For $m \ge 2$, cancellation yields $\frac{C_4}{T^\alpha} 16^m \frac{a_m^{2\alpha}}{a_{m-1}}$, which equals $16^m a_{m-1}^{2\alpha\beta - 1}$ ($2\alpha\beta - 1 > 0$) for $m \le J-1$ and $16^J n^{-2} / a_{J-1} = O(16^J n^{\frac{1}{\alpha}-2})$ for $m = J$.
Summing over all $(m, m')$ proves the first estimate in (28a).

*Step 5: Edge-load bound (second estimate in (28a)).* For every $m \in \{1, \dots, J\}$ and $x \in A_2$, $|\theta_1^{(x)}(e)| \le 1/8$. Hence whenever $U_1^{(m)}(e) > 1$,
$$
U_1^{(m)}(e) \le (U_1^{(m)}(e))^2 = \sum_{x \in A_2} |\theta_1^{(x)}(e)|^2 + \sum_{x \neq x'} |\theta_1^{(x)}(e)|\,|\theta_1^{(x')}(e)| \le \frac{1}{8} U_1^{(m)}(e) + \sum_{x \neq x'} |\theta_1^{(x)}(e)|\,|\theta_1^{(x')}(e)|,
$$
so $U_1^{(m)}(e) \mathbf{1}_{\{U_1^{(m)}(e) > 1\}} \le \frac{8}{7} \sum_{x \neq x'} |\theta_1^{(x)}(e)|\,|\theta_1^{(x')}(e)|$. Applying the exact same first-meeting decomposition: for Case (A) at vertex $z$ of levels $(i, i')$ ($i \le i'$), at each shared level $m \ge i' + 1$ below $z$,
$$
\sum_{e \text{ at level } m \text{ below } z} |\theta_1^{(x)}(e)|\,|\theta_1^{(x')}(e)| \le \frac{2}{N_m^-} \cdot \frac{2}{N_{i'}^-};
$$
summing over $m = i'+1, \dots, J$ gives $\le \frac{8}{N_{i'+1}^- N_{i'}^-} \le \frac{32 a_{i'+1}^\alpha}{N_i^- N_{i'}^-}$, which is strictly smaller than (30); and in Case (B) ($m = m' \ge 1$), $|\theta_1^{(x)}(e)|\,|\theta_1^{(x')}(e)| \le \frac{4}{(N_m^-)^2} \le \frac{4}{(N_m^-)^2 a_{m-1}}$ (since $a_{m-1} \le b < 1$), already bounded in Step 4. This proves (28a).

*Step 6: Endpoint-load bound (28b).* By Markov's inequality,
$$
\mathbb{E}\!\left[\sum_{y \in Q_n} W_1(y)\mathbf{1}_{\{W_1(y) > W_{\max}\}}\right] \le \frac{1}{W_{\max}} \mathbb{E}\!\left[\sum_{y \in Q_n} W_1(y)^2\right].
$$
Expand $W_1(y)^2 = \sum_x p_1^{(x)}(y)^2 + \sum_{x \neq x'} p_1^{(x)}(y) p_1^{(x')}(y)$.
- *Diagonal:* $\sum_{y} \sum_{x \in A_2} p_1^{(x)}(y)^2 \le \frac{2}{N_J^-} |A_2|$, with expectation $\le \frac{2 \eta^{-\alpha} M}{N_J^-}$.
- *Off-diagonal:* For $y \in L_J(x) \cap L_J(x')$, let $z$ be the first vertex of $P_x : x \to y$ on $P_{x'} : x' \to y$.
  - If $z = y$, then $P_x \setminus \{y\}$ and $P_{x'} \setminus \{y\}$ are disjoint paths of length $d = r + J$ from $y$; by (31) (at level $J$, with $N_{J-1}^-/N_J^- = 2/n$), the expected weighted count for one path is at most $\frac{4^J \eta^{-\alpha} B_r}{n T^\alpha}$, so squaring and multiplying by $V$ yields $V \left(\frac{4^J \eta^{-\alpha} B_r}{n T^\alpha}\right)^2 = M \cdot \frac{16^J \eta^{-2\alpha} B_r^2}{n T^\alpha}$.
  - If $z \neq y$ lies at depths $(s, s')$ ($s \le s' = r + i'$ with $1 \le i' \le J - 1$), then $\sum_{y \text{ below } z} p_1^{(x)}(y) p_1^{(x')}(y) \le \frac{4}{N_J^- N_{i'}^-}$. Multiplying by the expected count of $(x, x', z)$ as in Step 3 cancels $N_{i'}^-$ and uses $N_i^- / N_J^- \le N_{J-1}^-/N_J^- = 2/n$, yielding at most $M \cdot \frac{C_5 16^J}{n T^\alpha}$.

Since $16^J = (\log n)^{O(1)}$, dividing by $M W_{\max} = M n^{1 - \frac{1}{\alpha} - 2\delta}$ and applying (18) gives (28b), which vanishes by (10). $\square$

**Pruning to $A_3 \subseteq A_2$.**
Fix $\varepsilon_0 \in (0, 1/8)$ small enough that $(1 - 2\varepsilon_0)^{-2}(1 + \varepsilon_0)(1/c + \xi/2) \le 1/c + \xi$ for all $c \in [c_0, c_1]$. Let $B_{\mathrm{edge}} := \bigcup_{m=1}^J \{e : U_1^{(m)}(e) > 1\}$ and $B_{\mathrm{end}} := \{y \in Q_n : W_1(y) > W_{\max}\}$. For each $x \in A_2$, let $q_{\mathrm{edge}}(x)$ be the mass of $\theta_1^{(x)}$ carried by paths using any edge in $B_{\mathrm{edge}}$, and $q_{\mathrm{end}}(x) := p_1^{(x)}(B_{\mathrm{end}})$. Note $\sum_{x \in A_2} q_{\mathrm{edge}}(x) \le \sum_{m=1}^J \sum_e U_1^{(m)}(e)\mathbf{1}_{\{U_1^{(m)}(e)>1\}}$ and $\sum_{x \in A_2} q_{\mathrm{end}}(x) = \sum_y W_1(y)\mathbf{1}_{\{W_1(y) > W_{\max}\}}$. Define
$$
A_3 := \left\{x \in A_2 : D(x) \le \varepsilon_0,\;\; q_{\mathrm{edge}}(x) \le \varepsilon_0,\;\; q_{\mathrm{end}}(x) \le \varepsilon_0\right\}. \tag{32}
$$
By Lemma 7.1, $\mathbb{E}[|A_2 \setminus A_3|] = o(M)$. For each $x \in A_3$, delete from $\theta_1^{(x)}$ all paths in $F_1(x)$ traversing $B_{\mathrm{edge}}$ or ending in $B_{\mathrm{end}}$ (total deleted mass $\le 2\varepsilon_0$) and renormalize by $(1 - q_{\mathrm{del}}(x))^{-1} \le (1 - 2\varepsilon_0)^{-1}$, obtaining a unit flow $\theta_3^{(x)}$ from $x$ to a probability measure $p_3^{(x)}$.

**Corollary 7.2 (Simultaneous Schur-test energy inequality on $A_3$).**
*For every disorder realization and every function $f : Q_n \to \mathbb{R}$, putting $m_x := \sum_y p_3^{(x)}(y) f(y)$:*
$$
\sum_{x \in A_3} \frac{|f(x) - m_x|^2}{1/C_{n,r}(x) + \xi} \le \mathcal{E}(f). \tag{33}
$$

*Proof.*
Let $g(e) := \sqrt{c_e} \nabla f(e)$ so $\|g\|_{\ell^2(E)}^2 = \mathcal{E}(f)$, and define vectors $v_x(e) := \theta_3^{(x)}(e) / \sqrt{R_x c_e}$. Then $(f(x) - m_x)/\sqrt{R_x} = \langle v_x, g \rangle$, so $\sum_{x \in A_3} |f(x) - m_x|^2 / R_x \le \|G\|_{\mathrm{op}} \mathcal{E}(f)$ where $G_{x,x'} = \langle v_x, v_{x'} \rangle$. Since $|\theta_3^{(x)}(e)| \le (1 - 2\varepsilon_0)^{-1}|\theta_1^{(x)}(e)|$, for every $x \in A_3$ the Schur row sum satisfies
$$
\sum_{x' \in A_3} |G_{x, x'}| \le (1 - 2\varepsilon_0)^{-2}\big(1 + D(x)\big) \le (1 - 2\varepsilon_0)^{-2}(1 + \varepsilon_0).
$$
By the Schur test, $\|G\|_{\mathrm{op}} \le (1 - 2\varepsilon_0)^{-2}(1 + \varepsilon_0)$. Multiplying $R_x$ by this factor yields at most $1/C_{n,r}(x) + \xi$, proving (33). $\square$

---

### 7.2. Regime 1 ($\log T_n \le (\log n)^2$): Heat-semigroup smoothing, Efron–Stein, and Bernstein concentration

Let $\Delta f(x) := \sum_{j=1}^n (f(x \oplus e_j) - f(x))$ be the unweighted hypercube Laplacian and $P_\tau := e^{\tau \Delta}$ the heat semigroup. Explicitly, $(P_\tau f)(x) = \mathbb{E}[f(x \oplus \xi)]$, where $\xi = (\xi_1, \dots, \xi_n)$ has i.i.d. $\mathrm{Bernoulli}(p_\tau)$ coordinates with $p_\tau := \frac{1 - e^{-2\tau}}{2} \in (0, 1/2)$. Write $\mathcal{E}_{\mathrm{unw}}(f) := \sum_{\{x,y\}: x \sim y} (f(x) - f(y))^2$. Since $c_{xy} \ge n^{-1/\alpha}$ for every edge, $\mathcal{E}_{\mathrm{unw}}(f) \le n^{1/\alpha} \mathcal{E}(f)$.

**Lemma 7.3 (Exact Walsh–Fourier smoothing and Efron–Stein bounds on $Q_n$).**
*For every $f, h : Q_n \to \mathbb{R}$ and every $\tau > 0$:*
1. *$\sum_{x \in Q_n} |f(x) - (P_\tau f)(x)|^2 \le \tau \, \mathcal{E}_{\mathrm{unw}}(f) \le \tau \, n^{1/\alpha} \mathcal{E}(f)$, and $\mathcal{E}_{\mathrm{unw}}(P_\tau f) \le \mathcal{E}_{\mathrm{unw}}(f)$.*
2. *(Efron–Stein for $P_\tau(x, \cdot)$). Setting $g(y) := \sum_{j=1}^n (h(y \oplus e_j) - h(y))^2$, for every $x \in Q_n$:*
   $$
   P_\tau(h^2)(x) - (P_\tau h)(x)^2 = \mathrm{Var}_{Y \sim P_\tau(x, \cdot)}(h(Y)) \le p_\tau (1 - p_\tau) (P_\tau g)(x). \tag{34}
   $$

*Proof.*
(1) Expand $f = \sum_{S \subseteq [n]} \widehat{f}(S) \chi_S$ in the Walsh–Fourier basis $\chi_S(x) = (-1)^{\sum_{j \in S} x_j}$, where $\Delta \chi_S = -2|S|\chi_S$, $P_\tau \chi_S = e^{-2\tau|S|} \chi_S$, and $2^{-n} \mathcal{E}_{\mathrm{unw}}(f) = 2 \sum_S |S| |\widehat{f}(S)|^2$. Using $(1 - e^{-u})^2 \le u$ ($u \ge 0$),
$$
2^{-n} \sum_x |f(x) - (P_\tau f)(x)|^2 = \sum_S (1 - e^{-2\tau|S|})^2 |\widehat{f}(S)|^2 \le 2\tau \sum_S |S| |\widehat{f}(S)|^2 = \tau \cdot 2^{-n} \mathcal{E}_{\mathrm{unw}}(f),
$$
and $e^{-4\tau|S|} \le 1$ gives $\mathcal{E}_{\mathrm{unw}}(P_\tau f) \le \mathcal{E}_{\mathrm{unw}}(f)$.

(2) Let $Y = x \oplus \xi \sim P_\tau(x, \cdot)$ with independent coordinates $Y_1, \dots, Y_n$, and write $\Delta_j := \mathbb{E}[h(Y) \mid Y_1, \dots, Y_j] - \mathbb{E}[h(Y) \mid Y_1, \dots, Y_{j-1}]$. By orthogonality of martingale differences and conditional Jensen's inequality (conditioning on $Y_{-j} := (Y_i)_{i \neq j}$),
$$
\mathrm{Var}(h(Y)) = \sum_{j=1}^n \mathbb{E}[\Delta_j^2] \le \sum_{j=1}^n \mathbb{E}\!\left[\mathrm{Var}(h(Y) \mid Y_{-j})\right].
$$
Conditional on $Y_{-j}$, the two values $h(Y_{-j}, x_j)$ and $h(Y_{-j}, x_j \oplus 1)$ occur with probabilities $1 - p_\tau$ and $p_\tau$, so $\mathrm{Var}(h(Y) \mid Y_{-j}) = p_\tau(1-p_\tau)(h(Y_{-j}, x_j \oplus 1) - h(Y_{-j}, x_j))^2 = p_\tau(1-p_\tau)(h(Y \oplus e_j) - h(Y))^2$ deterministically regardless of $Y_j$. Taking expectation over $Y$ and summing over $j$ gives (34). $\square$

Set the mesoscopic smoothing time
$$
\tau_n := n^{\delta - 1}, \qquad \text{where } \delta = \frac{2\alpha - 1}{4\alpha} \in (0, 1/4). \tag{35}
$$
For all large $n$, $p_{\tau_n/2} = \frac{1 - e^{-\tau_n}}{2} \in [\frac{1}{4}\tau_n, \frac{1}{2}\tau_n]$, so the maximum kernel weight satisfies
$$
W_n := \max_{x, y \in Q_n} P_{\tau_n/2}(y, x) = (1 - p_{\tau_n/2})^n \le e^{-n p_{\tau_n/2}} \le e^{-\frac{1}{4} n^\delta}, \tag{36}
$$
and similarly $\max_{x,y} P_{\tau_n}(y, x) \le e^{-\frac{1}{2} n^\delta}$.

**Lemma 7.4 (Uniform Bernstein concentration of smoothed local observables in Regime 1).**
*Assume (1) and $\log T_n \le (\log n)^2$. Let $(X_u)_{u \in Q_n}$ be a translation-invariant family of random variables with $0 \le X_u \le L$, common mean $\mu_n = \mathbb{E}[X_u] \le L_0 \frac{M}{V}$, and dependency radius $R_n = O(\log\log n)$ (meaning $X_u$ and $X_{u'}$ are independent whenever $\mathrm{dist}_H(u, u') > R_n$). Then for every $\varepsilon > 0$ and $\tau \in \{\tau_n/2, \tau_n\}$,*
$$
\Pr\!\left(\max_{y \in Q_n} \left|\frac{V}{M} (P_\tau X)(y) - \frac{V}{M}\mu_n\right| > \varepsilon\right) \longrightarrow 0. \tag{37}
$$
*Similarly, if $\mu_n \le L_1 \frac{M}{n V}$ and $0 \le X_u \le 1$ with dependency radius $R_n = O(\log\log n)$ for each $j \in [n]$, then with probability $1 - o(1)$, uniformly over all $(z, j) \in Q_n \times [n]$, $(P_{\tau_n} X^{(j)})(z) \le \frac{2 L_1 M}{n V}$ (provided $L_1$ is bounded or $O(\log\log n)$).*

*Proof.*
The graph on $Q_n$ connecting pairs with $1 \le \mathrm{dist}_H(u, u') \le R_n$ has maximum degree $|B(0, R_n)| - 1$, so greedy coloring partitions $Q_n$ into $C_n \le |B(0, R_n)| \le (n+1)^{R_n} = \exp(O(\log n \log\log n))$ independent sets $I_1, \dots, I_{C_n}$. For a fixed $y \in Q_n$ and color class $I_k$, the random variables $\{X_u : u \in I_k\}$ are mutually independent, with weights $w_u := P_\tau(y, u) \in [0, W_n]$ summing to $\le 1$. Thus $\sum_{u \in I_k} w_u^2 \mathrm{Var}(X_u) \le W_n L \mu_n$ and $|w_u(X_u - \mu_n)| \le L W_n$. By Bernstein's inequality with deviation $t_k := \frac{\varepsilon M}{C_n V}$,
$$
\Pr\!\left(\left|\sum_{u \in I_k} w_u (X_u - \mu_n)\right| > t_k\right) \le 2 \exp\!\left(-\frac{t_k^2 / 2}{W_n L \mu_n + L W_n t_k / 3}\right) \le 2 \exp\!\left(-c' \frac{\varepsilon^2 M / V}{C_n^2 W_n}\right).
$$
Since $M/V = 1/(n T_n^\alpha)$ with $\log T_n \le (\log n)^2$, $C_n^2 = \exp(O(\log n \log\log n))$, and $W_n \le e^{-\frac{1}{4} n^\delta}$, the exponent satisfies
$$
\frac{M / V}{C_n^2 W_n} = \exp\!\left(\tfrac{1}{4} n^\delta - O((\log n)^2)\right) \ge \exp\!\left(\tfrac{1}{8} n^\delta\right) \gg n.
$$
A union bound over all $2^n$ vertices $y$ and $C_n$ color classes gives failure probability $\le 2^{n+1} C_n \exp(-c' \varepsilon^2 e^{\frac{1}{8} n^\delta}) \to 0$. The second assertion follows identically with $t_k = \frac{L_1 M}{C_n n V}$, losing only a factor $n^2$ in the exponent (still $\exp(\frac{1}{8} n^\delta)$) and a factor $n$ in the union bound over $j \in [n]$. $\square$

**Proposition 7.5 (Simultaneous endpoint-to-smoothed comparison in Regime 1).**
*Assume (1) and $\log T_n \le (\log n)^2$. With probability $1 - o(1)$ over the disorder, simultaneously for **every** function $f : Q_n \to \mathbb{R}$, setting $\tilde f := P_{\tau_n} f$ and $m_x := \sum_y p_3^{(x)}(y) f(y)$:*
$$
\sum_{x \in A_3} |m_x - \tilde f(x)|^2 \le \varepsilon_n \, \mathcal{E}(f) \tag{38}
$$
*for a deterministic sequence $\varepsilon_n \to 0$.*

*Proof.*
By Jensen's inequality on $p_3^{(x)}$,
$$
\sum_{x \in A_3} |m_x - \tilde f(x)|^2 \le 2 \underbrace{\sum_{y \in Q_n} W_3(y) |f(y) - \tilde f(y)|^2}_{\mathrm{I}} + 2 \underbrace{\sum_{x \in A_3} \sum_{y \in Q_n} p_3^{(x)}(y) |\tilde f(y) - \tilde f(x)|^2}_{\mathrm{II}},
$$
where $W_3(y) := \sum_{x \in A_3} p_3^{(x)}(y)$.

*Bound on Term I.* Because every endpoint in $B_{\mathrm{end}} = \{W_1 > W_{\max}\}$ was pruned before renormalizing by $\le (1 - 2\varepsilon_0)^{-1}$, we have $W_3(y) \le (1 - 2\varepsilon_0)^{-1} W_{\max}$ deterministically for every $y \in Q_n$. By Lemma 7.3(1), (27), and (35),
$$
\mathrm{I} \le \frac{W_{\max}}{1 - 2\varepsilon_0} \sum_{y \in Q_n} |f(y) - \tilde f(y)|^2 \le \frac{n^{1 - \frac{1}{\alpha} - 2\delta}}{1 - 2\varepsilon_0} \cdot n^{\delta - 1} n^{1/\alpha} \mathcal{E}(f) = \frac{n^{-\delta}}{1 - 2\varepsilon_0} \mathcal{E}(f).
$$

*Bound on Term II.* For each $x \in A_3$ and $y \in L_J(x)$, Cauchy–Schwarz along the path of length $d = r + J$ in $F_1(x)$ gives $|\tilde f(y) - \tilde f(x)|^2 \le d \sum_{e \text{ on path}} |\nabla \tilde f(e)|^2$, hence
$$
\mathrm{II} \le d \sum_{e \in E} U_3(e) |\nabla \tilde f(e)|^2 = \frac{d}{2} \sum_{j=1}^n \sum_{u \in Q_n} U_{3,j}(u) |\nabla_j \tilde f(u)|^2,
$$
where $U_{3,j}(u) := \sum_{x \in A_3} |\theta_3^{(x)}(\{u, u \oplus e_j\})|$. Because $P_{\tau_n}$ commutes with coordinate flips, $\nabla_j \tilde f = P_{\tau_n}(\nabla_j f)$, so Jensen gives $|\nabla_j \tilde f(u)|^2 \le (P_{\tau_n} |\nabla_j f|^2)(u)$. By self-adjointness of $P_{\tau_n}$,
$$
\mathrm{II} \le \frac{d}{2} \sum_{j=1}^n \sum_{z \in Q_n} (P_{\tau_n} U_{3,j})(z) |\nabla_j f(z)|^2.
$$
By pruning of $B_{\mathrm{edge}}$ and disjointness of $\{T_r(x) : x \in A_2\}$, for every edge $e = \{u, u \oplus e_j\}$ we have $U_{3,j}(u) \le (1 - 2\varepsilon_0)^{-1} \sum_{m=0}^J \tilde U_j^{(m)}(u)$, where $\tilde U_j^{(m)}(u) := \min(U_1^{(m)}(\{u, u \oplus e_j\}), 1) \in [0, 1]$. Each $\tilde U_j^{(m)}(u)$ depends only on marks within distance $d + (2r + 1)$ of $u$ (hence dependency radius $R_n = 2d + 4r + 4 = O(\log\log n)$). By full hypercube automorphism symmetry of $F_1(x)$ (Proposition 5.1(1)),
$$
\mathbb{E}[\tilde U_j^{(0)}(u)] \le \frac{r \mathbb{E}[|A|]}{n 2^{n-1}} \le \frac{2 r \eta^{-\alpha} M}{n V}, \qquad \mathbb{E}[\tilde U_j^{(m)}(u)] \le \frac{2 \eta^{-\alpha} M}{n V} \quad (1 \le m \le J).
$$
Applying the second part of Lemma 7.4 (with a union bound over $0 \le m \le J = O(\log\log n)$), with probability $1 - o(1)$, uniformly over all $(z, j) \in Q_n \times [n]$,
$$
(P_{\tau_n} U_{3,j})(z) \le \frac{4 (r + J) \eta^{-\alpha}}{(1 - 2\varepsilon_0) n^2 T^\alpha} \le \frac{8 d \eta^{-\alpha}}{n^2 T^\alpha}.
$$
Since $\frac{1}{2} \sum_{j=1}^n \sum_{z \in Q_n} |\nabla_j f(z)|^2 = \mathcal{E}_{\mathrm{unw}}(f) \le n^{1/\alpha} \mathcal{E}(f)$, we obtain
$$
\mathrm{II} \le \frac{8 d^2 \eta^{-\alpha}}{n^{2 - 1/\alpha} T^\alpha} \mathcal{E}(f) = o(1)\,\mathcal{E}(f).
$$
Combining the bounds on I and II proves (38). $\square$

**Proposition 7.6 (Lower bound on $J(f_n)$ and uniform reference bound (11) in Regime 1).**
*Assume (1) and $\log T_n \le (\log n)^2$. Then:*
1. *$J(f_n) \ge \Phi(\bar f_n) - o_{\Pr}(1)$.*
2. *There exists a deterministic constant $K = K(\alpha) < \infty$ such that with probability $1 - o(1)$ over the disorder, simultaneously for **every** function $f : Q_n \to \mathbb{R}$,*
   $$
   |\bar f|^2 \le K \, \frac{\mathcal{E}(f) + \sum_{x \in Q_n} u_x f(x)^2}{M}. \tag{39}
   $$

*Proof.*
*(1) Lower bound on $J(f_n)$.* Set $h := P_{\tau_n/2} f_n$ and $\tilde f := P_{\tau_n} f_n = P_{\tau_n/2} h$; then $h, \tilde f \in [0, 1]$ and $\bar h = \bar{\tilde f} = \bar f_n$. By Corollary 7.2, minimizing over each $f_n(x)$ separately on $A_3$ yields
$$
J(f_n) \ge \frac{1}{M} \sum_{x \in A_3} w_\lambda\!\left(u_x, \frac{C_{n,r}(x)}{1 + \xi C_{n,r}(x)}\right) (m_x - h_x)^2.
$$
Since $1/w_\lambda(u, c) = 1/(\lambda u) + 1/c$, replacing $C_{n,r}(x)/(1+\xi C_{n,r}(x))$ by $C_{n,r}(x)$ loses at most $\xi (\lambda R)^2 |A_3| / M = O_{\Pr}(\xi)$. By Cauchy–Schwarz, Proposition 7.5, and $\mathcal{E}(f_n) = O_{\Pr}(M)$, replacing $m_x$ by $\tilde f(x)$ loses at most $2 \lambda R \sqrt{|A_3|/M} \sqrt{\varepsilon_n \mathcal{E}(f_n)/M} = o_{\Pr}(1)$. Replacing $A_3$ by the purely radius-$r$ local set $A_0 = \{x \in A : c_0 \le C_{n,r}(x) \le c_1\}$ loses at most $\lambda R |A_0 \setminus A_3| / M \le \lambda R (\gamma \eta^{-\alpha} + o_{\Pr}(1))$.

Now expand on $A_0$:
$$
\frac{1}{M} \sum_{x \in A_0} w_\lambda(u_x, C_{n,r}(x)) (\tilde f(x) - h_x)^2 = \frac{1}{M}\sum_{x \in Q_n} \psi_2(x) \tilde f(x)^2 - \frac{2}{M} \sum_{x \in Q_n} \psi_1(x) \tilde f(x) + \frac{1}{M} \sum_{x \in Q_n} \psi_0(x),
$$
where $\psi_k(x) := w_\lambda(u_x, C_{n,r}(x)) h_x^{2-k} \mathbf{1}_{A_0}(x) \in [0, \lambda R]$ ($k = 0, 1, 2$) has fixed dependency radius $2r$. Write $\mu_{k,n} := \frac{V}{M} \mathbb{E}[\psi_k(x)]$. By Lemma 7.4, with probability $1 - o(1)$, uniformly over all $y \in Q_n$ and $k \in \{0, 1, 2\}$,
$$
\left|\frac{V}{M} (P_{\tau_n/2} \psi_k)(y) - \mu_{k,n}\right| \le \varepsilon.
$$
Using $\tilde f = P_{\tau_n/2} h$ and self-adjointness of $P_{\tau_n/2}$,
$$
\frac{1}{M} \sum_x \psi_1(x) \tilde f(x) = \frac{1}{V} \sum_y \frac{V}{M} (P_{\tau_n/2} \psi_1)(y) h(y) = \mu_{1,n} \bar h + O(\varepsilon).
$$
For the quadratic term, write $\tilde f(x)^2 = P_{\tau_n/2}(h^2)(x) - \mathrm{Var}_{P_{\tau_n/2}(x,\cdot)}(h)$. The first part equals $\frac{1}{V} \sum_y \frac{V}{M} (P_{\tau_n/2} \psi_2)(y) h(y)^2 = \mu_{2,n} \frac{1}{V}\sum_y h(y)^2 + O(\varepsilon)$. For the variance part, Lemma 7.3(2) with $g(y) = \sum_{j=1}^n (h(y \oplus e_j) - h(y))^2$ gives
$$
\begin{aligned}
0 \le \frac{1}{M} \sum_x \psi_2(x) \mathrm{Var}_{P_{\tau_n/2}(x,\cdot)}(h)
&\le p_{\tau_n/2} \frac{1}{M} \sum_x \psi_2(x) (P_{\tau_n/2} g)(x) \\
&= p_{\tau_n/2} \frac{1}{V} \sum_y \frac{V}{M} (P_{\tau_n/2} \psi_2)(y) g(y) \\
&\le (\mu_{2,n} + \varepsilon) \tau_n \frac{2 \mathcal{E}_{\mathrm{unw}}(h)}{V} \le 2(\mu_{2,n} + \varepsilon) \frac{n^{\frac{1}{\alpha} - 2 + \delta}}{T^\alpha} \cdot \frac{\mathcal{E}(f_n)}{M} = o_{\Pr}(1),
\end{aligned}
$$
using $\mathcal{E}_{\mathrm{unw}}(h) \le \mathcal{E}_{\mathrm{unw}}(f_n) \le n^{1/\alpha}\mathcal{E}(f_n)$ and $V = n T^\alpha M$. By Lemma 6.1, $\frac{1}{M}\sum_x \psi_0(x) = \mu_{0,n} + o_{\Pr}(1)$. Combining the three terms and applying Jensen's inequality to the convex quadratic $Q_n(b) := \mu_{2,n} b^2 - 2\mu_{1,n} b + \mu_{0,n} = \frac{V}{M} \mathbb{E}[w_\lambda(u_x, C_{n,r}(x))(b - h_x)^2 \mathbf{1}_{A_0}(x)]$,
$$
\frac{1}{M} \sum_{x \in A_0} w_\lambda(x)(\tilde f(x) - h_x)^2 \ge \frac{1}{V} \sum_{y \in Q_n} Q_n(h(y)) - 4\varepsilon - o_{\Pr}(1) \ge Q_n(\bar h) - 4\varepsilon - o_{\Pr}(1) = Q_n(\bar f_n) - 4\varepsilon - o_{\Pr}(1).
$$
By Proposition 4.1(3), $Q_n(b)$ converges uniformly for $b \in [0,1]$ to $\int_\eta^R \mathbb{E}[w_\lambda(u, C_r)(b - h(u, S))^2 \mathbf{1}_{[c_0, c_1]}(C_r)]\,\mu(du)$. Letting $\varepsilon, \xi, \gamma \downarrow 0$, then $r \to \infty$ (dominated convergence as $C_r \downarrow C$), then $c_0 \downarrow 0, c_1 \uparrow \infty$, and finally $\eta \downarrow 0, R \uparrow \infty$ establishes $J(f_n) \ge \Phi(\bar f_n) - o_{\Pr}(1)$.

*(2) Uniform reference bound (39).* Fix once the anchor window $[\eta, R] = [1, 2]$ (so $u_x \ge 1$ on $A$, with $\mathbb{E}[|A|]/M = c_A := 1 - 2^{-\alpha} > 0$), choose $c_0 > 0, c_1 < \infty$ so that $\Pr(C \in [2c_0, c_1/2]) \ge 3/4$, and take $\gamma = 1/8$, $\xi = 1$, $\varepsilon_0$ small. Then for all large $n$, $\frac{1}{2} c_A \frac{M}{V} \le \Pr(x \in A_3) \le c_A \frac{M}{V}$ by Lemma 7.1. Crucially, the indicator $\mathbf{1}_{A_3}(x)$ is a translation-invariant local functional: $x \in A_1$ depends on $B(x, d)$; $x \in A_2$ depends on $B(x, d + 2r + 1)$; and $D(x), q_{\mathrm{edge}}(x), q_{\mathrm{end}}(x)$ sum only over anchors $x'$ within distance $2d$ of $x$, so $\mathbf{1}_{A_3}(x)$ depends only on $B(x, 3d + 2r + 1)$ and has dependency radius $R_{\mathrm{loc}} = 6d + 4r + 2 = O(\log\log n)$.

By Lemma 7.4, with probability $1 - o(1)$, uniformly over all $y \in Q_n$,
$$
\frac{1}{4} c_A \le \rho_3(y) := \frac{V}{M} (P_{\tau_n/2} \mathbf{1}_{A_3})(y) \le 2 c_A. \tag{40}
$$
Intersect this event with the high-probability event of Proposition 7.5. Now let $f : Q_n \to \mathbb{R}$ be **arbitrary**, and put $h := P_{\tau_n/2} f$, $\tilde f := P_{\tau_n} f = P_{\tau_n/2} h$. Using Jensen's inequality, (40), self-adjointness of $P_{\tau_n/2}$, and Lemma 7.3(2) (Efron–Stein):
$$
\begin{aligned}
\frac{c_A}{4} |\bar f|^2 = \frac{c_A}{4} |\bar h|^2 \le \frac{c_A}{4} \cdot \frac{1}{V} \sum_y h(y)^2
&\le \frac{1}{V} \sum_y \rho_3(y) h(y)^2 = \frac{1}{M} \sum_{x \in A_3} P_{\tau_n/2}(h^2)(x) \\
&= \frac{1}{M} \sum_{x \in A_3} \tilde f(x)^2 + \frac{1}{M} \sum_{x \in A_3} \mathrm{Var}_{P_{\tau_n/2}(x,\cdot)}(h) \\
&\le \frac{1}{M} \sum_{x \in A_3} \tilde f(x)^2 + 2 c_A \tau_n \frac{2 \mathcal{E}_{\mathrm{unw}}(h)}{V} \\
&\le \frac{1}{M} \sum_{x \in A_3} \tilde f(x)^2 + 4 c_A \frac{n^{\frac{1}{\alpha} - 2 + \delta}}{T^\alpha} \frac{\mathcal{E}(f)}{M}.
\end{aligned}
$$
Decomposing $\tilde f(x)^2 \le 3|\tilde f(x) - m_x|^2 + 3|m_x - f(x)|^2 + 3 f(x)^2$ on $A_3$, applying Proposition 7.5, Corollary 7.2 (with $1/C_{n,r}(x) + \xi \le 1/c_0 + 1$), and $u_x \ge 1$ on $A_3$ yields
$$
\frac{c_A}{4} |\bar f|^2 \le \left(4 c_A \frac{n^{\frac{1}{\alpha}-2+\delta}}{T^\alpha} + 3\varepsilon_n + 3(c_0^{-1} + 1)\right)\frac{\mathcal{E}(f)}{M} + \frac{3}{M}\sum_{x \in Q_n} u_x f(x)^2,
$$
proving (39) with deterministic $K = K(\alpha) < \infty$. $\square$

---

### 7.3. Regime 2 ($\log T_n > (\log n)^2$): Disjoint $O(\log\log n)$-balls

**Proposition 7.7 (Lower bound and uniform reference bound in Regime 2).**
*Assume (1) and $\log T_n > (\log n)^2$. Then both $J(f_n) \ge \Phi(\bar f_n) - o_{\Pr}(1)$ and (39) hold.*

*Proof.*
Using the exact same depth-$d$ descent flows $\theta_1^{(x)}$ on $A_1$ ($d = r + J = O(\log\log n)$), let $B_n^{\mathrm{new}} := |B(0, 2d + 2)| \le (n+1)^{2d+2} = \exp(O(\log n \log\log n))$. Since $\log T_n > (\log n)^2$,
$$
B_n^{\mathrm{new}} \frac{M}{V} = \frac{\exp(O(\log n \log\log n))}{n T_n^\alpha} \le \exp\!\left(O(\log n \log\log n) - \alpha (\log n)^2\right) \longrightarrow 0.
$$
Let $A_{\mathrm{iso}} \subseteq A_1$ consist of anchors $x \in A_1$ with no other anchor $x' \neq x$ within Hamming distance $2d + 2$; then $\mathbb{E}[|A_1 \setminus A_{\mathrm{iso}}|] \le B_n^{\mathrm{new}} \frac{M}{V} \eta^{-2\alpha} M = o(M)$. The balls $\{B(x, d) : x \in A_{\mathrm{iso}}\}$ are pairwise disjoint, so the flows $\{\theta_1^{(x)} : x \in A_{\mathrm{iso}}\}$ are pairwise edge-disjoint and their endpoint supports $L_J(x)$ are pairwise disjoint. Putting $m_x := \sum_y p_1^{(x)}(y) f(y)$:
1. Edge-disjointness and (26) immediately yield $\sum_{x \in A_{\mathrm{iso}}} \frac{|f(x) - m_x|^2}{1/C_{n,r}(x) + \xi/2} \le \mathcal{E}(f)$ for all $f$.
2. By Proposition 5.1(3), $\sum_y p_1^{(x)}(y)^2 \le 2 / N_J^- \le 2 c_1(\alpha)^{-1} n^{-1 - 1/\beta}$. By Cauchy–Schwarz, endpoint disjointness, and the unweighted hypercube spectral gap $\sum_z |f(z) - \bar f|^2 \le \frac{1}{2} \mathcal{E}_{\mathrm{unw}}(f) \le \frac{1}{2} n^{1/\alpha} \mathcal{E}(f)$,
   $$
   \sum_{x \in A_{\mathrm{iso}}} |m_x - \bar f|^2 \le \frac{2}{N_J^-} \sum_{z \in Q_n} |f(z) - \bar f|^2 \le \frac{n^{1/\alpha}}{N_J^-} \mathcal{E}(f) \le c_1(\alpha)^{-1} n^{\frac{1}{\alpha} - 1 - \frac{1}{\beta}} \mathcal{E}(f) = o(1)\,\mathcal{E}(f),
   $$
   because $1 + \frac{1}{\beta} > \frac{1}{\alpha}$ by (10).

Combining (1)–(2) with Lemma 6.1 (note $B_n^{\mathrm{new}}/V = \exp(O(\log n \log\log n))/2^n \to 0$) gives both $J(f_n) \ge \Phi(\bar f_n) - o_{\Pr}(1)$ (replacing $m_x$ by $\bar f_n$ directly) and (39) (taking $[\eta, R] = [1, 2]$ so $|A_{\mathrm{iso}}| \ge \frac{1}{2} c_A M$ with probability $1 - o(1)$, and expanding $\bar f = (\bar f - m_x) + (m_x - f(x)) + f(x)$). $\square$

---

## 8. Identification of the Resolvent, Deterministic Ages, and No-Jump Formula

We now complete the proof of Theorem 1 for **every** sequence $(T_n)$ satisfying (1). By subsequence extraction into Regimes 1 and 2, Propositions 6.2, 7.6, and 7.7 hold along every subsequence (hence for the full sequence).

**Step 1: Resolvent convergence.**
For any continuous $h : (0,\infty)^2 \to [0,1]$ compactly supported in $u \in (0,\infty)$ and any $\lambda > 0$:
$$
\Phi(\bar f_n) - o_{\Pr}(1) \le J(f_n) \le \Phi(b_\lambda) + o_{\Pr}(1).
$$
Since $\Phi(b) = \Phi(b_\lambda) + A_\lambda (b - b_\lambda)^2$ with $A_\lambda > 0$, we obtain
$$
\bar f_n \xrightarrow{\;\Pr\;} b_\lambda = \frac{\int_0^\infty \mathbb{E}[w_\lambda(u, C) h(u, S)]\,\mu(du)}{\int_0^\infty \mathbb{E}[w_\lambda(u, C)]\,\mu(du)}. \tag{41}
$$

**Step 2: Deterministic age recovery.**
Endow $Q_n$ with the measure $\pi_x := u_x / M$. In $L^2(\pi)$, the operator $A_n := -G$ is self-adjoint and nonnegative with quadratic form $\langle f, A_n f \rangle_\pi = \mathcal{E}(f) / M$, and the uniform starting distribution has $\pi$-density $g_x := M / (V u_x)$, so $H_n(t) := \frac{1}{V} \sum_x (e^{tG} h)(x) = \langle g, e^{-t A_n} h \rangle_\pi$. The uniform reference-voltage bound (39) states precisely that on an event $\mathcal{G}_n$ of probability $1 - o(1)$, for all $f : Q_n \to \mathbb{R}$,
$$
|\langle g, f \rangle_\pi|^2 = |\bar f|^2 \le K \big(\langle f, A_n f \rangle_\pi + \|f\|_\pi^2\big) = K \|(1 + A_n)^{1/2} f\|_\pi^2.
$$
By duality, $\|(1 + A_n)^{-1/2} g\|_\pi \le \sqrt{K}$ on $\mathcal{G}_n$. Since $h$ is supported on $[\eta_0, R_0]$ and bounded by $1$, $\|h\|_\pi^2 \le \frac{R_0}{M} \#\{x : \eta_0 \le u_x \le R_0\} \le C_h$ on an event of probability $1 - o(1)$. By the spectral theorem, on the intersection event, for every $t > 0$,
$$
|H_n'(t)| = \left|\big\langle (1+A_n)^{-1/2} g,\; A_n (1+A_n)^{1/2} e^{-t A_n} h \big\rangle_\pi\right| \le \sqrt{K C_h} \sup_{x \ge 0} x \sqrt{1+x} \, e^{-t x},
$$
which is uniformly bounded on every compact subinterval of $(0, \infty)$. Moreover $H_n(t) \in [0, 1]$, and $\int_0^\infty \lambda e^{-\lambda t} H_n(t)\,dt = \bar f_n \xrightarrow{\Pr} b_\lambda$ for every $\lambda > 0$.

Compute the Laplace inverse of $b_\lambda / \lambda$. Substituting $u = C v / \lambda$ in the denominator of (41) gives
$$
\int_0^\infty \mathbb{E}[w_\lambda(u, C)]\,\mu(du) = \alpha \lambda^\alpha \mathbb{E}[C^{1-\alpha}] \int_0^\infty \frac{v^{-\alpha}}{v + 1}\,dv = \frac{\alpha \pi}{\sin(\pi\alpha)} \lambda^\alpha Z, \qquad Z := \mathbb{E}[C^{1-\alpha}],
$$
using $\int_0^\infty v^{-\alpha}(1+v)^{-1}\,dv = \Gamma(1-\alpha)\Gamma(\alpha) = \pi/\sin(\pi\alpha)$. Hence
$$
\frac{b_\lambda}{\lambda} = \frac{\sin(\pi\alpha)}{\alpha \pi Z} \int_0^\infty \mathbb{E}\!\left[h(u, S) C \cdot \lambda^{-\alpha} \frac{1}{\lambda + C/u}\right] \mu(du).
$$
Since $\lambda^{-\alpha} = \frac{1}{\Gamma(\alpha)} \int_0^\infty e^{-\lambda y} y^{\alpha-1}\,dy$ and $(\lambda + C/u)^{-1} = \int_0^\infty e^{-\lambda z} e^{-z C / u}\,dz$, Laplace convolution identifies $b_\lambda / \lambda = \int_0^\infty e^{-\lambda t} \mathcal{L}_t h \, dt$ with
$$
\mathcal{L}_t h := \frac{\sin(\pi\alpha)}{\alpha \pi Z \Gamma(\alpha)} \int_0^\infty \mathbb{E}\!\left[h(u, S) C \int_0^t y^{\alpha - 1} e^{-(t-y) C / u}\,dy\right] \mu(du). \tag{42}
$$
Rescaling $y = t v$ and $u = t w$ shows $\mathcal{L}_t h$ is continuous in $t > 0$ (and $\mathcal{L}_t 1 = 1$, using $\int_0^\infty u^{-1-\alpha} e^{-A/u}\,du = \Gamma(\alpha) A^{-\alpha}$ and the beta integral $\int_0^1 v^{\alpha-1}(1-v)^{-\alpha}\,dv = \pi/\sin(\pi\alpha)$).

Given any subsequence of $n$, extract by diagonalization a further subsequence along which equicontinuity on compact subsets of $(0, \infty)$ holds eventually a.s. and $\int_0^\infty \lambda e^{-\lambda t} H_n(t)\,dt \to b_\lambda$ a.s. for all rational $\lambda > 0$. By Arzelà–Ascoli, dominated convergence, continuity of $b_\lambda$ in $\lambda > 0$, and uniqueness of continuous Laplace transforms, every locally uniform limit point of $H_n$ equals $t \mapsto \mathcal{L}_t h$. Thus $H_n(t) \xrightarrow{\Pr} \mathcal{L}_t h$ for every fixed $t > 0$.

**Step 3: Removing compact support in $u$ and inserting $h^{(s)}(u, S) = e^{-s S / u}$.**
Let $\chi_k : (0, \infty) \to [0, 1]$ be continuous, compactly supported cutoffs increasing pointwise to $1$ on $(0, \infty)$, and set $h_k(u, S) := \chi_k(u) e^{-s S / u}$. For the finite system at age $t$,
$$
0 \le P_n(t, s) - \frac{1}{V} \sum_x (e^{tG} h_k)(x) \le 1 - \frac{1}{V} \sum_x (e^{tG} \chi_k)(x).
$$
By Step 2, as $n \to \infty$ the right-hand side converges in probability to $1 - \mathcal{L}_t \chi_k$, and $\frac{1}{V} \sum_x (e^{tG} h_k)(x) \xrightarrow{\Pr} \mathcal{L}_t h_k$. As $k \to \infty$, monotone convergence gives $\mathcal{L}_t \chi_k \uparrow \mathcal{L}_t 1 = 1$ and $\mathcal{L}_t h_k \uparrow \mathcal{L}_t h^{(s)}$. Therefore $P_n(t, s) \xrightarrow{\Pr} \mathcal{L}_t h^{(s)}$.

Finally, evaluating the $u$-integral in $\mathcal{L}_t h^{(s)}$ via $\int_0^\infty \alpha u^{-1-\alpha} e^{-A/u}\,du = \alpha \Gamma(\alpha) A^{-\alpha}$ with $A = (t - y) C + s S$:
$$
\begin{aligned}
\mathcal{L}_t h^{(s)}
&= \frac{\sin(\pi\alpha)}{\alpha \pi Z \Gamma(\alpha)} \mathbb{E}\!\left[C \int_0^t y^{\alpha-1} \left(\int_0^\infty \alpha u^{-1-\alpha} e^{-[(t-y)C + sS]/u}\,du\right) dy\right] \\
&= \frac{\sin(\pi\alpha)}{\pi Z} \mathbb{E}\!\left[C^{1-\alpha} \int_0^t y^{\alpha - 1} \left(t - y + \frac{s S}{C}\right)^{-\alpha} dy\right].
\end{aligned}
$$
Substituting $w = \frac{y}{t + s S / C}$ (so $t - y + s S / C = (t + s S / C)(1 - w)$ and the upper limit becomes $\frac{t}{t + s S / C} = \frac{1}{1 + s S / (t C)}$) cancels $(t + s S / C)^0 = 1$ and yields
$$
\mathcal{L}_t h^{(s)} = \frac{\mathbb{E}\!\left[C^{1-\alpha} H_\alpha\!\left(\frac{s S}{t C}\right)\right]}{\mathbb{E}\!\left[C^{1-\alpha}\right]},
$$
completing the proof of Theorem 1. $\square$
