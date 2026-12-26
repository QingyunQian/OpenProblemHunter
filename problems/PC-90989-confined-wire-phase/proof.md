# Resolution of PC-90989: Limiting Excess Energy of a Long Confined Elastic Wire

**Author:** Qingyun Qian (The Hong Kong University of Science and Technology (Guangzhou))

**Problem:** Physics Commons **PC-90989** (Issue #8885, posed by Xinglang Zhang and Zhiqing Cui).

**Verdict:** **PROVED.** For every phase $d \in [0, 2\pi]$ and every integer $n \ge 1$,
$$
e_n(d) \ge \min\{e_1(d),\, 2(2\pi - d)\},
$$
and consequently
$$
\lim_{n \to \infty} e_n(d) = \min\{e_1(d),\, 2(2\pi - d)\}. \tag{1}
$$

---

## Main Theorem and Proof Overview

For $L > 0$, let $\mathcal{C}(L)$ denote the space of closed unit-speed curves $\gamma \in W^{2,2}(\mathbb{R}/L\mathbb{Z}; \overline{D})$ in the closed unit disk $\overline{D} = \{x \in \mathbb{R}^2 : |x| \le 1\}$ with $|\gamma'(s)| = 1$ almost everywhere. Crossings and repeated traversal are permitted. Define
$$
B(L) := \min_{\gamma \in \mathcal{C}(L)} \int_0^L |\gamma''(s)|^2\,ds, \qquad
E(\gamma) := \int_0^L \bigl(|\gamma''(s)|^2 - 1\bigr)\,ds, \qquad
e_n(d) := B(2\pi n + d) - (2\pi n + d)
$$
for integers $n \ge 1$ and $d \in [0, 2\pi]$.

**Theorem 1.** *For every integer $n \ge 1$ and every $d \in [0, 2\pi]$,*
$$
e_n(d) \ge \min\{e_1(d),\, 2(2\pi - d)\}.
$$
*In particular, combining with the monotonicity $e_{n+1}(d) \le e_n(d)$ and the $(n+1)$-fold circle upper bound $e_n(d) \le 2(2\pi - d) + (2\pi - d)^2/(2\pi n + d)$, equality (1) holds for every $d \in [0, 2\pi]$.*

**Proof strategy.** Fix $d \in (0, 2\pi)$ (the endpoints $d = 0, 2\pi$ are trivial) and $n \ge 2$, and let $\gamma \in \mathcal{C}(L)$ minimize $B(L)$ at $L = 2\pi n + d$ with $E(\gamma) < 2(2\pi - d) < 4\pi$; we must prove $E(\gamma) \ge e_1(d)$.

1. **Normalization and reversal exclusion (§1):** Translating $\gamma$ to touch $\partial D$ and orienting so $p = +1$ at a contact, the reversal bound $2e_A > 4\pi$ (Mugnai [1, §6]; Zhang–Cui [6, §§10–15], independently certified here in `mpmath.iv`) forces $p = +1$ at every point of the contact set $K = \{|\gamma| = 1\}$. Cauchy–Schwarz forces the turning number $W = \frac{1}{2\pi}\int_0^L \kappa\,ds$ to satisfy $|W| \le n$, so $\sum_{i \in I} \alpha(\eta_i) = L - 2\pi W = 2\pi(n-W) + d \ge d > 0$ across the open free interior excursions $\mathbb{R}/L\mathbb{Z} \setminus K = \bigsqcup_{i \in I}(a_i, b_i)$.
2. **Wall-Excisability Lemma (§2):** If the contact set $K$ has Lebesgue measure $|K| \ge 2\pi(n-1)$ (regardless of whether $K$ is connected, disconnected, or a Cantor set), excising a measurable subset $K_0 \subset K$ of measure $2\pi(n-1)$ via the cumulative rotation map $\tilde\gamma(g(s)) = R_{-\psi(s)}\gamma(s)$ produces an admissible closed curve $\tilde\gamma \in \mathcal{C}(2\pi + d)$ with $E(\tilde\gamma) = E(\gamma) \ge e_1(d)$.
3. **Global variational structure and torque conservation (§3):** Using a length-compensating interior variation, we derive the global variational inequality for a single Lagrange multiplier $\Lambda \in \mathbb{R}$, prove $G := (2\kappa N)' + (3\kappa^2 + \Lambda)T \in BV(\mathbb{R}/L\mathbb{Z}; \mathbb{R}^2)$ with $dG = -\gamma\,d\nu$ ($\nu \ge 0$ supported on $K$), deduce global continuity $\kappa \in W^{1,1}(\mathbb{R}/L\mathbb{Z}) \subset C^0(\mathbb{R}/L\mathbb{Z})$, and obtain from the $BV$ product rule the global torque identity $\gamma \times G - 2\kappa \equiv M$. Evaluating on $K$ forces $\kappa \equiv \kappa_c \ge 1$ to be a single constant across all contact points of $\gamma$.
4. **Complete phase-plane classification of free excursions (§4):** Every free excursion $\eta_i$ solves $2\kappa'' + \kappa(\kappa^2 + \Lambda) = 0$ with the same $\Lambda$ and endpoint curvature $\kappa_c \ge 1$. Either $\eta_i$ is a closed free elastica in $\mathbb{R}^2$ (circle or multi-covered figure-8), or it is reflection-symmetric about its midpoint and satisfies the exact tangency identity $\int_0^S (1 - \kappa)(\kappa^2 + \Lambda)\,ds = 0$.
5. **Case I: $\Lambda > 0$ (§5):** Purely elementary calculus yields $\kappa_m > 2.92$ and $E(\eta_i)/L(\eta_i) \ge \kappa_m^2/(2\sqrt{2}) - 1 > 2$ on every free excursion $\eta_i$. Summing over all $i \in I$ gives $L_{\text{free}} < \frac{1}{2}E(\gamma) < 2\pi$, hence $|K| = L - L_{\text{free}} > 2\pi(n-1)$, and the Wall-Excisability Lemma immediately gives $E(\gamma) \ge e_1(d)$.
6. **Case II: $\Lambda \le 0$ (§6):** Since $\sum_i \alpha(\eta_i) \ge d > 0$, at least one free excursion $\eta_*$ has $\alpha(\eta_*) > 0$ and $E(\eta_*) \le E(\gamma) < 4\pi$. We prove that no such excursion exists across all elastica types: circles ($\alpha \le 0$), closed figure-8s (horizontal diameter $\le 2 \implies E > 16.907 > 4\pi$), separatrix ($(2-\kappa_c)\tanh u_c - u_c < 0$), orbit-like curves (exact identity $(1+\Lambda)\alpha/2 = \int_0^S (1-\kappa)^2(1+\kappa)\,ds$ for $\Lambda \le -1$, and exact integral pairing around $\pi/4$ for $-1 < \Lambda < 0$), wavelike `A2m`($m=0$) (exact derivative $F(\phi) = \cot\phi\sqrt{1+\sin^2\phi-2c}$), wavelike `A1p`/`A2p` ($c > c_8 > 0.39475$ plus 1D certified enclosure $E > 12.92 > 4\pi$), and wavelike `A1m`/`A2m` (analytic bound $E > 13.57 > 4\pi$ on $c \ge 0.35$, analytic corner bound $E > 22.13 > 4\pi$ on $u_c \ge 0.998$, and 2D certified enclosure $E > 14.22 > 4\pi$ on $[0, 0.35] \times [0, 0.998]$). Thus $\Lambda \le 0$ is impossible, completing the proof!

---

## 1. Preliminaries, Turning Number, and Reversal Exclusion

Let $J$ denote counterclockwise rotation by $\pi/2$. For a unit-speed curve $\gamma \in \mathcal{C}(L)$, define the moving frame $T = \gamma'$, $N = JT$, signed curvature $\kappa = T' \cdot N = \gamma' \times \gamma'' \in L^2(\mathbb{R}/L\mathbb{Z})$, and support/radial functions
$$
p := \gamma \times T = -\gamma \cdot N, \qquad q := \gamma \cdot T, \qquad p' = \kappa q, \qquad q' = 1 - \kappa p,
$$
where $u \times v := (Ju) \cdot v = u_1 v_2 - u_2 v_1$. Following Mugnai [1, §5] and Zhang–Cui [6, §3], the excess density is
$$
D := \kappa^2 + 1 - 2\kappa p = (\kappa - p)^2 + (1 - p^2) = |\gamma'' + \gamma|^2 + (1 - |\gamma|^2) \ge 0. \tag{2}
$$
Since $D = \kappa^2 - 1 + 2q'$, for any closed curve (or any subarc between points where $q = 0$),
$$
\int (\kappa^2 - 1)\,ds = \int D\,ds \ge 0.
$$
At $d = 0$ and $d = 2\pi$, traversing the unit circle $n$ or $n+1$ times gives $e_n(0) = e_n(2\pi) = 0 = \min\{e_1(d), 2(2\pi-d)\}$. Henceforth fix $d \in (0, 2\pi)$ and $n \ge 2$, and suppose $\gamma \in \mathcal{C}(L)$ minimizes $B(L)$ at $L = 2\pi n + d$ with
$$
E(\gamma) < 2(2\pi - d) < 4\pi. \tag{3}
$$

**Normalization.** Fix any unit vector $v \in \mathbb{S}^1$ and let $t_* := \max\{t \ge 0 : |\gamma(s) + tv| \le 1\ \forall s\}$. Replacing $\gamma$ by $\gamma + t_* v$ preserves admissibility, length, and bending energy while ensuring that the closed contact set
$$
K := \{s \in \mathbb{R}/L\mathbb{Z} : |\gamma(s)| = 1\}
$$
is nonempty. At every $s \in K$, the function $f(s) := \frac{1}{2}(|\gamma(s)|^2 - 1) \in W^{2,2}(\mathbb{R}/L\mathbb{Z})$ attains its global maximum $0$, so $f'(s) = q(s) = 0$ and $p(s) \in \{-1, +1\}$. Reversing the orientation of $\gamma$ if necessary, we may assume $p(s_0) = +1$ at some $s_0 \in K$.

**Lemma 1.1 (Reversal exclusion and turning number).** *Under (3):*
1. *$p(s) = +1$ for every $s \in K$, and $\kappa(s) = 1$ for a.e. $s \in K$.*
2. *The turning number $W := \frac{1}{2\pi}\int_0^L \kappa(s)\,ds \in \mathbb{Z}$ satisfies $|W| \le n$.*
3. *Writing the open complement as $\mathbb{R}/L\mathbb{Z} \setminus K = \bigsqcup_{i \in I} (a_i, b_i)$ and $\eta_i := \gamma|_{[a_i, b_i]}$, we have*
$$
E(\gamma) = \sum_{i \in I} E(\eta_i), \qquad \sum_{i \in I} \alpha(\eta_i) = 2\pi(n - W) + d \ge d > 0, \tag{4}
$$
*where $E(\eta_i) := \int_{a_i}^{b_i}(\kappa^2 - 1)\,ds = \int_{a_i}^{b_i} D\,ds \ge 0$ and $\alpha(\eta_i) := \int_{a_i}^{b_i}(1 - \kappa)\,ds$.*

*Proof.*
1. Let $e_A$ be the infimum of $\int_0^\ell (\kappa^2 - 1)\,ds$ over unit-speed $W^{2,2}$ arcs in $\overline{D}$ (free length $\ell > 0$, free endpoints on $\partial D$) from $p = +1$ to $p = -1$. By the theorem of Zhang–Cui [6, §§10–15] (summarized and independently certified in `mpmath.iv` in the Appendix and `verify_all.py`, Check 1),
   $$
   e_A \in (7.657576826899,\, 7.657576826901) > 2\pi.
   $$
   If $p(s_1) = -1$ at some $s_1 \in K$, cutting $\gamma$ at $s_0$ and $s_1$ splits $\gamma$ into two reversal arcs (reflecting the second), giving $E(\gamma) \ge 2e_A > 15.315 > 4\pi$, contradicting (3). Thus $p \equiv +1$ on $K$. Since $q = f' \in W^{1,2}(\mathbb{R}/L\mathbb{Z})$ vanishes everywhere on $K$, Stampacchia's lemma gives $q' = 1 - \kappa p = 0$ a.e. on $K$, hence $\kappa = 1$ a.e. on $K$.
2. If $|W| \ge n + 1$, Cauchy–Schwarz gives
   $$
   E(\gamma) = \int_0^L \kappa^2\,ds - L \ge \frac{(2\pi W)^2}{L} - L \ge \frac{(2\pi(n+1))^2}{2\pi n + d} - (2\pi n + d) = 2(2\pi - d) + \frac{(2\pi - d)^2}{2\pi n + d} > 2(2\pi - d),
   $$
   contradicting (3). Thus $|W| \le n$, so $n - W \ge 0$.
3. Because $\kappa = 1$ and $D = 0$ a.e. on $K$, both $\kappa^2 - 1 \in L^1$ and $1 - \kappa \in L^1$ vanish a.e. on $K$, and $q(a_i) = q(b_i) = 0$ on every component $(a_i, b_i)$. Summing the integrals over $i \in I$ gives (4). $\square$

---

## 2. The Wall-Excisability Lemma

The following exact surgery works for any closed contact set $K$ of sufficiently large one-dimensional Lebesgue measure $|K|$, without assuming $K$ contains an interval.

**Lemma 2.1 (Wall Excision).** *Let $\gamma \in \mathcal{C}(L)$ with $L = 2\pi n + d$ ($n \ge 2$) satisfy $p \equiv +1$ on $K = \{|\gamma| = 1\}$. If $|K| \ge 2\pi(n - 1)$, then there exists $\tilde\gamma \in \mathcal{C}(2\pi + d)$ with $E(\tilde\gamma) = E(\gamma)$; in particular, $E(\gamma) \ge e_1(d)$.*

*Proof.* Identify $\mathbb{R}^2 \cong \mathbb{C}$, so counterclockwise rotation by angle $\theta$ is multiplication by $e^{i\theta}$ and $J$ is multiplication by $i$. Represent $\gamma$ on $[0, L]$ with $\gamma(0) = \gamma(L)$ and $\gamma'(0) = \gamma'(L)$. Since $s \mapsto |K \cap [0, s]|$ is continuous from $0$ to $|K| \ge 2\pi(n-1)$, choose $s_* \in [0, L]$ with $|K_0| = 2\pi(n-1)$ where $K_0 := K \cap [0, s_*]$. Define
$$
\psi(s) := \int_0^s \mathbf{1}_{K_0}(t)\,dt, \qquad g(s) := s - \psi(s) = \int_0^s \mathbf{1}_{[0, L] \setminus K_0}(t)\,dt \qquad (s \in [0, L]).
$$
Then $g : [0, L] \to [0, 2\pi + d]$ is continuous, nondecreasing, surjective, and $1$-Lipschitz, with $\psi(0) = 0$ and $\psi(L) = 2\pi(n - 1) \in 2\pi\mathbb{Z}$.

Define $\Gamma(s) := e^{-i\psi(s)}\gamma(s)$ and $V(s) := e^{-i\psi(s)}\gamma'(s)$ for $s \in [0, L]$. Since $\gamma \in W^{2,2}([0, L]; \mathbb{C})$ and $\psi \in W^{1,\infty}([0, L])$, both $\Gamma$ and $V$ lie in $W^{1,2}([0, L]; \mathbb{C})$. On $K_0 \subset K$, we have $|\gamma| = 1$, $p = +1 \implies \gamma' = i\gamma$, and $\kappa = 1$ a.e. (by Lemma 1.1) $\implies \gamma'' = i\gamma'$, while $\psi' = 1$ a.e. on $K_0$. Therefore,
$$
\Gamma'(s) = e^{-i\psi(s)}\bigl(\gamma'(s) - i\psi'(s)\gamma(s)\bigr) = \begin{cases} 0 & \text{a.e. on } K_0, \\ V(s) & \text{a.e. on } [0, L] \setminus K_0, \end{cases}
$$
$$
V'(s) = e^{-i\psi(s)}\bigl(\gamma''(s) - i\psi'(s)\gamma'(s)\bigr) = \begin{cases} 0 & \text{a.e. on } K_0, \\ i\kappa(s) V(s) & \text{a.e. on } [0, L] \setminus K_0. \end{cases}
$$

Whenever $g(s_1) = g(s_2)$ with $s_1 < s_2$, we have $|[s_1, s_2] \setminus K_0| = g(s_2) - g(s_1) = 0$, so $\Gamma' = V' = 0$ a.e. on $[s_1, s_2]$ and thus $\Gamma(s_1) = \Gamma(s_2)$ and $V(s_1) = V(s_2)$ by absolute continuity. Consequently, there exist unique functions $\tilde\gamma, \tilde V : [0, 2\pi + d] \to \mathbb{C}$ satisfying $\tilde\gamma(g(s)) = \Gamma(s)$ and $\tilde V(g(s)) = V(s)$ for all $s \in [0, L]$.

For any $0 \le u_1 < u_2 \le 2\pi + d$, picking $s_1, s_2$ with $g(s_j) = u_j$,
$$
|\tilde\gamma(u_2) - \tilde\gamma(u_1)| \le \int_{[s_1, s_2]\setminus K_0} |V(t)|\,dt = g(s_2) - g(s_1) = u_2 - u_1,
$$
$$
|\tilde V(u_2) - \tilde V(u_1)| \le \int_{[s_1, s_2]\setminus K_0} |\kappa(t)|\,dt \le \sqrt{u_2 - u_1}\left(\int_{[s_1, s_2]\setminus K_0} \kappa(t)^2\,dt\right)^{1/2}.
$$
Hence $\tilde\gamma$ is $1$-Lipschitz and $\tilde V$ is absolutely continuous on $[0, 2\pi + d]$. Moreover, by the area formula for the Lipschitz map $g$, the pushforward measure satisfies $g_*(\mathbf{1}_{[0,L]\setminus K_0}\,\mathcal{L}^1) = \mathcal{L}^1|_{[0, 2\pi + d]}$; hence for every $u = g(s) \in [0, 2\pi + d]$,
$$
\tilde\gamma(u) - \tilde\gamma(0) = \int_{[0, s]\setminus K_0} \tilde V(g(t))\,dt = \int_0^u \tilde V(r)\,dr,
$$
so $\tilde\gamma' = \tilde V$ a.e. with $|\tilde\gamma'| = |\tilde V| = 1$ everywhere. Furthermore, for any partition $0 = u_0 < u_1 < \dots < u_m = 2\pi + d$ with $u_j = g(s_j)$,
$$
\sum_{j=1}^m \frac{|\tilde V(u_j) - \tilde V(u_{j-1})|^2}{u_j - u_{j-1}} \le \sum_{j=1}^m \int_{[s_{j-1}, s_j]\setminus K_0} \kappa(t)^2\,dt = \int_{[0, L]\setminus K_0} \kappa(t)^2\,dt,
$$
so by the Riesz characterization of $W^{1,2}$, $\tilde V \in W^{1,2}([0, 2\pi + d]; \mathbb{C})$ (i.e. $\tilde\gamma \in W^{2,2}([0, 2\pi + d]; \mathbb{C})$) with
$$
\int_0^{2\pi + d} |\tilde\gamma''(u)|^2\,du \le \int_{[0, L]\setminus K_0} \kappa(t)^2\,dt.
$$
Finally, $|\tilde\gamma(g(s))| = |\gamma(s)| \le 1$, and because $\psi(L) = 2\pi(n-1) \in 2\pi\mathbb{Z}$, we have $\tilde\gamma(2\pi + d) = e^{-i\psi(L)}\gamma(L) = \gamma(0) = \tilde\gamma(0)$ and $\tilde\gamma'(2\pi + d) = e^{-i\psi(L)}\gamma'(L) = \gamma'(0) = \tilde\gamma'(0)$. Thus $\tilde\gamma \in \mathcal{C}(2\pi + d)$ and
$$
E(\tilde\gamma) = \int_0^{2\pi + d} |\tilde\gamma''|^2\,du - (2\pi + d) \le \int_{[0, L]\setminus K_0} (\kappa^2 - 1)\,dt = \int_0^L (\kappa^2 - 1)\,dt = E(\gamma),
$$
since $\kappa^2 - 1 = 0$ a.e. on $K_0$. (Equality holds because $E(\gamma) \le E(\tilde\gamma)$ by re-inserting $n-1$ unit circles at any contact point.) Therefore $E(\gamma) \ge e_1(d)$. $\square$

---

## 3. Global Variational Structure, $BV$ Regularity, and Torque Conservation

Let $U := \mathbb{R}/L\mathbb{Z} \setminus K = \{s : |\gamma(s)| < 1\}$.

**Lemma 3.1 (Global Euler–Lagrange inequality, regularity, and constant contact curvature).** *Let $\gamma \in \mathcal{C}(L)$ minimize $B(L)$ at $L = 2\pi n + d$ ($d \in (0, 2\pi)$) with $p \equiv +1$ on $K$. Then:*
1. *There exists a single Lagrange multiplier $\Lambda \in \mathbb{R}$ such that the vector-valued distribution*
   $$
   G := (2\kappa N)' + (3\kappa^2 + \Lambda) T
   $$
   *satisfies $G \in BV(\mathbb{R}/L\mathbb{Z}; \mathbb{R}^2)$ with distributional derivative $dG = -\gamma\,d\nu$, where $\nu$ is a nonnegative finite Radon measure supported on $K$.*
2. *The curvature satisfies $\kappa \in W^{1,1}(\mathbb{R}/L\mathbb{Z}) \subset C^0(\mathbb{R}/L\mathbb{Z})$, and on every connected component $(a_i, b_i)$ of $U$, $\gamma \in C^\infty(a_i, b_i)$ solves the Euler elastica equation*
   $$
   F_i := (\kappa^2 + \Lambda) T + 2\kappa' N \equiv \mathrm{const}, \qquad 2\kappa'' + \kappa(\kappa^2 + \Lambda) = 0. \tag{5}
   $$
3. *There is a single global constant $M \in \mathbb{R}$ such that $\gamma \times G - 2\kappa \equiv M$ a.e. on $\mathbb{R}/L\mathbb{Z}$ (and pointwise on every component $(a_i, b_i)$ up to its endpoints $a_i, b_i$).*
4. *There is a single constant $\kappa_c \ge 1$ such that $\kappa(s) = \kappa_c$ for every $s \in K$ (and $M = \kappa_c^2 - 2\kappa_c + \Lambda$).*

*Proof.*
1. **Existence of a length-compensating interior field.** If $U = \emptyset$, then $\gamma$ lies entirely on $\partial D$ with $p = +1$, forcing $L \in 2\pi\mathbb{Z}$, contradicting $d \in (0, 2\pi)$. If $\kappa = 0$ a.e. on $U$, every connected component $(a_i, b_i)$ of $U$ is a straight line segment, which cannot meet $\partial D$ tangentially ($q = 0$) from inside $\overline{D}$. Hence $\kappa \not\equiv 0$ in $L^2(U)$, so there exists $\xi \in C_c^\infty(U; \mathbb{R}^2)$ with first variation of length $\delta L[\xi] := \int_0^L T \cdot \xi'\,ds = -\int_0^L \kappa N \cdot \xi\,ds = 1$.

   For any variation $\gamma_\epsilon = \gamma + \epsilon\eta + o(\epsilon)$ in $W^{2,2}$, the arclength-reparametrized bending energy $B(\gamma_\epsilon) = \int_0^L |\gamma_\epsilon' \times \gamma_\epsilon''|^2 |\gamma_\epsilon'|^{-5}\,ds$ has first variation
   $$
   \delta B[\eta] = \int_0^L \bigl(2\kappa N \cdot \eta'' - 3\kappa^2 T \cdot \eta'\bigr)\,ds.
   $$
   Set $\Lambda := \delta B[\xi] \in \mathbb{R}$ and define the linear functional on $C^\infty(\mathbb{R}/L\mathbb{Z}; \mathbb{R}^2)$,
   $$
   \Lambda_0(\eta) := \delta B[\eta] - \Lambda\,\delta L[\eta] = \int_0^L \bigl(2\kappa N \cdot \eta'' - (3\kappa^2 + \Lambda) T \cdot \eta'\bigr)\,ds.
   $$
   For any $\eta \in C^\infty(\mathbb{R}/L\mathbb{Z}; \mathbb{R}^2)$ satisfying $\eta \cdot \gamma < 0$ everywhere on $K$, the two-parameter family $\gamma_{\epsilon, \tau} := \gamma + \epsilon\eta + \tau\xi$ satisfies $|\gamma_{\epsilon, \tau}| \le 1$ for all sufficiently small $\epsilon \ge 0$ and $|\tau| \le \tau_0$: indeed, $\xi \equiv 0$ on an open neighborhood $V$ of $K$ where $\eta \cdot \gamma \le -c < 0$, so $|\gamma + \epsilon\eta|^2 = |\gamma|^2 + 2\epsilon\eta\cdot\gamma + \epsilon^2|\eta|^2 \le 1$ on $V$ for $\epsilon \le c/\|\eta\|_\infty^2$, while $\sup_{\mathbb{R}/L\mathbb{Z} \setminus V} |\gamma| < 1$. By the Implicit Function Theorem (since $\partial_\tau L(\gamma_{0,0}) = 1$), there is a smooth $\tau(\epsilon)$ with $\tau(0) = 0$ and $\tau'(0) = -\delta L[\eta]$ such that $L(\gamma_{\epsilon, \tau(\epsilon)}) \equiv L$. Minimality of $\gamma$ gives $\frac{d}{d\epsilon}\big|_{\epsilon=0^+} B(\gamma_{\epsilon, \tau(\epsilon)}) = \Lambda_0(\eta) \ge 0$. By density of $\{\eta\cdot\gamma < 0 \text{ on } K\}$ in $\{\eta\cdot\gamma \le 0 \text{ on } K\}$ in $C^\infty$,
   $$
   \Lambda_0(\eta) \ge 0 \qquad \text{for all } \eta \in C^\infty(\mathbb{R}/L\mathbb{Z}; \mathbb{R}^2) \text{ with } \eta \cdot \gamma \le 0 \text{ on } K. \tag{6}
   $$
   In particular, $\Lambda_0(\eta) = 0$ for all $\eta \in C_c^\infty(U; \mathbb{R}^2)$.

   **Radon measure representation.** Choose a smooth vector field $\psi \in C^\infty(\mathbb{R}/L\mathbb{Z}; \mathbb{R}^2)$ with $\psi \cdot \gamma \le -1$ on $K$ (e.g. $\psi = -2\tilde\gamma$ for a smooth approximation $\tilde\gamma$ with $\|\tilde\gamma - \gamma\|_\infty < 1/4$). For any $\eta \in C^\infty(\mathbb{R}/L\mathbb{Z}; \mathbb{R}^2)$, both $\|\eta\|_\infty \psi \pm \eta$ satisfy $(\cdot) \cdot \gamma \le 0$ on $K$, so (6) gives $|\Lambda_0(\eta)| \le \Lambda_0(\psi)\,\|\eta\|_\infty$. By the Riesz–Markov representation theorem, $\Lambda_0$ extends to a vector-valued finite Radon measure $\mu$ on $\mathbb{R}/L\mathbb{Z}$ with $\operatorname{supp}(\mu) \subset K$ and $\int \eta \cdot d\mu \ge 0$ for all $\eta \in C^0(\mathbb{R}/L\mathbb{Z}; \mathbb{R}^2)$ with $\eta \cdot \gamma \le 0$ on $K$. Testing $\eta = \pm\phi J\gamma \in C^0$ (which has $\eta \cdot \gamma \equiv 0$) yields $(J\gamma) \cdot \mu = 0$; testing $\eta = -\phi\gamma \in C^0$ with $\phi \ge 0$ yields $\nu := (-\gamma) \cdot \mu \ge 0$. Since $|\gamma| = 1$ on $\operatorname{supp}(\mu) \subset K$, we conclude $\mu = -\gamma\,d\nu$.

   By definition of the distribution $G = (2\kappa N)' + (3\kappa^2 + \Lambda) T$, we have $\langle G', \eta \rangle = -\langle G, \eta' \rangle = \Lambda_0(\eta) = \int \eta \cdot d\mu$ for all $\eta \in C^\infty$. Thus $dG = -\gamma\,d\nu$, and $G \in BV(\mathbb{R}/L\mathbb{Z}; \mathbb{R}^2)$.

2. **Global continuity of $\kappa$ and free elastica equation.** Since $G \in BV \subset L^\infty$ and $(3\kappa^2 + \Lambda)T \in L^1$, the distributional derivative $(2\kappa N)' = G - (3\kappa^2 + \Lambda)T$ belongs to $L^1(\mathbb{R}/L\mathbb{Z}; \mathbb{R}^2)$, so $2\kappa N \in W^{1,1}(\mathbb{R}/L\mathbb{Z}; \mathbb{R}^2)$. Because $N \in W^{1,2} \subset W^{1,1}$ with $|N| = 1$, we obtain $\kappa = \frac{1}{2}(2\kappa N)\cdot N \in W^{1,1}(\mathbb{R}/L\mathbb{Z}) \subset C^0(\mathbb{R}/L\mathbb{Z})$. Expanding $(2\kappa N)' = 2\kappa' N - 2\kappa^2 T$ gives $G = (\kappa^2 + \Lambda)T + 2\kappa' N$ a.e. On every connected component $(a_i, b_i)$ of $U$, $dG = 0$, so $G \equiv F_i$ is constant; standard ODE bootstrapping yields $\gamma \in C^\infty(a_i, b_i)$ and $0 = F_i' = (2\kappa'' + \kappa(\kappa^2 + \Lambda))N$, proving (5).

3. **Global torque conservation.** Since $\gamma \in C^1(\mathbb{R}/L\mathbb{Z})$, $G \in BV(\mathbb{R}/L\mathbb{Z})$, and $\kappa \in W^{1,1}(\mathbb{R}/L\mathbb{Z})$, the $BV$ product rule gives the distributional derivative on $\mathbb{R}/L\mathbb{Z}$:
   $$
   d(\gamma \times G - 2\kappa) = (\gamma' \times G)\,ds + \gamma \times dG - 2\kappa'\,ds.
   $$
   Here $\gamma \times dG = \gamma \times (-\gamma\,d\nu) = 0$ identically because $\gamma$ is continuous and $\gamma \times \gamma \equiv 0$, while $\gamma' \times G = T \times ((\kappa^2 + \Lambda)T + 2\kappa' N) = 2\kappa'$ a.e. Hence $d(\gamma \times G - 2\kappa) = 0$ on $\mathbb{R}/L\mathbb{Z}$, so $\gamma \times G - 2\kappa \equiv M$ a.e. for a single constant $M \in \mathbb{R}$. Since $G \in BV$ has one-sided limits $G(s^\pm)$ everywhere, and $\gamma, \kappa$ are continuous, $\gamma(s) \times G(s^\pm) - 2\kappa(s) = M$ holds at every $s \in \mathbb{R}/L\mathbb{Z}$.

4. **Constant contact curvature.** Because $\kappa$ is continuous, $f''(s) = q'(s) = 1 - \kappa(s) p(s)$ is continuous on $\mathbb{R}/L\mathbb{Z}$, so $f(s) = \frac{1}{2}(|\gamma(s)|^2 - 1) \in C^2(\mathbb{R}/L\mathbb{Z})$. At every $s \in K$, $f$ attains its maximum $0$, so $f''(s) = 1 - \kappa(s) \le 0$, i.e. $\kappa(s) \ge 1$. Moreover, at $s \in K$ we have $q(s) = 0$ and $p(s) = 1$, hence $\gamma(s) = -N(s)$ and
   $$
   \gamma(s) \times G(s^\pm) = (-N(s)) \times \bigl((\kappa(s)^2 + \Lambda)T(s) + 2\kappa'(s^\pm)N(s)\bigr) = \kappa(s)^2 + \Lambda.
   $$
   Substituting into $\gamma \times G - 2\kappa = M$ gives
   $$
   \kappa(s)^2 - 2\kappa(s) + \Lambda = M \qquad \text{for every } s \in K.
   $$
   Since $x \mapsto x^2 - 2x = (x - 1)^2 - 1$ is strictly increasing on $[1, \infty)$, there is a single constant $\kappa_c \ge 1$ such that $\kappa(s) = \kappa_c$ for all $s \in K$, and $M = \kappa_c^2 - 2\kappa_c + \Lambda$. $\square$

---

## 4. Complete Phase-Plane Classification of Free Interior Excursions

Consider any free interior excursion $\eta = \gamma|_{[a, b]}$ on a connected component $(a, b)$ of $U$, solving (5) with conserved force $F = (\kappa^2 + \Lambda)T + 2\kappa' N$, torque constant $M = \kappa_c^2 - 2\kappa_c + \Lambda$, and endpoint data $|\gamma| = 1$, $p = +1$, $q = 0$, $\kappa = \kappa_c \ge 1$ at $s \in \{a, b\}$.

**Case A ($F = 0$).** Then $\kappa^2 + \Lambda \equiv 0$ and $\kappa' \equiv 0$, so $\kappa \equiv \kappa_c \ge 1$ and $\Lambda = -\kappa_c^2 \le -1$. Since $|\gamma| < 1$ on $(a, b)$, we must have $\kappa_c > 1$, so $\eta$ is a multi-covered circle of radius $1/\kappa_c < 1$ tangent to $\partial D$ at $a = b$. In particular $\alpha(\eta) = \int_a^b (1 - \kappa_c)\,ds < 0$.

**Case B ($F \ne 0$).** Rotate coordinates rigidly so that $F = (0, f)$ with $f := |F| > 0$. Writing $\gamma = (x, y)$, $T = (x', y')$, $N = (-y', x')$, the equations $T \cdot F = \kappa^2 + \Lambda$, $N \cdot F = 2\kappa'$, and $\gamma \times F - 2\kappa = M$ read
$$
y'(s) = \frac{\kappa(s)^2 + \Lambda}{f}, \qquad x'(s) = \frac{2\kappa'(s)}{f}, \qquad x(s) = \frac{2\kappa(s) + M}{f}, \tag{7}
$$
with first integral
$$
4\kappa'(s)^2 + \bigl(\kappa(s)^2 + \Lambda\bigr)^2 = f^2. \tag{8}
$$
At either endpoint $s \in \{a, b\}$, the conditions $x^2 + y^2 = x'^2 + y'^2 = 1$, $p = x y' - y x' = 1$, and $q = x x' + y y' = 0$ uniquely force $(x, y) = (y', -x')$, i.e.,
$$
x(s) = \frac{\kappa_c^2 + \Lambda}{f}, \qquad y(s) = -\frac{2\kappa'(s)}{f} \qquad (s \in \{a^+, b^-\}). \tag{9}
$$
In particular, $4\kappa'(a^+)^2 = f^2 - (\kappa_c^2 + \Lambda)^2 = 4\kappa'(b^-)^2$, so either $\kappa'(a^+) = \kappa'(b^-)$ or $\kappa'(a^+) = -\kappa'(b^-) \ne 0$.

**Subcase B1 (Closed free elastica: $\kappa'(a^+) = \kappa'(b^-)$).** By (9), $\gamma(a) = \gamma(b)$, $T(a) = T(b)$, $\kappa(a) = \kappa(b)$, and $\kappa'(a^+) = \kappa'(b^-)$, so $\eta$ is a smooth closed free elastica in $\mathbb{R}^2$ (closing smoothly across $a = b$) with
$$
\int_a^b (\kappa^2 + \Lambda)\,ds = f\bigl(y(b) - y(a)\bigr) = 0. \tag{10}
$$
In particular, $\Lambda$ must be strictly negative (so $\Lambda > 0$ excludes Subcase B1 immediately).

**Subcase B2 (Reflection-symmetric excursion: $\kappa'(a^+) = -\kappa'(b^-) \ne 0$).** Shift the arclength parameter to $[-S, S]$ with $S := (b - a)/2 > 0$. Because $2\kappa'' + \kappa(\kappa^2 + \Lambda) = 0$ is autonomous and time-reversible ($\kappa(s) \mapsto \kappa(-s)$ preserves the ODE), and every connected component of the level curve (8) in the $(\kappa, \kappa')$-plane is symmetric under $(\kappa, \kappa') \mapsto (\kappa, -\kappa')$, any trajectory from $(\kappa_c, c_0)$ to $(\kappa_c, -c_0)$ ($c_0 \ne 0$) is symmetric about its midpoint $s = 0$: $\kappa(-s) = \kappa(s)$ is even and $\kappa'(0) = 0$. Consequently $y'(s) = (\kappa(s)^2 + \Lambda)/f$ is even, so $y(s) - y(0)$ is odd; since $y(-S) = -y(S)$ by (9), we get $y(0) = 0$. Hence
$$
-\frac{2\kappa'(S)}{f} = y(S) = \frac{1}{f} \int_0^S \bigl(\kappa(s)^2 + \Lambda\bigr)\,ds \quad \Longleftrightarrow \quad \int_0^S \bigl(\kappa(s)^2 + \Lambda\bigr)\,ds + 2\kappa'(S) = 0. \tag{11}
$$
Integrating the ODE $2\kappa'' = -\kappa(\kappa^2 + \Lambda)$ from $0$ to $S$ (using $\kappa'(0) = 0$) gives $2\kappa'(S) = -\int_0^S \kappa(\kappa^2 + \Lambda)\,ds$. Substituting into (11) yields the **exact tangency identity**:
$$
\int_0^S (1 - \kappa)(\kappa^2 + \Lambda)\,ds = 0. \tag{12}
$$

**Exhaustive classification of the level curve (8) ($f > 0$).** Factor (8) as $4\kappa'^2 = (f - \Lambda - \kappa^2)(f + \Lambda + \kappa^2)$. Since $\kappa = \kappa_c \ge 1$ lies on this level set, $f - \Lambda \ge \kappa_c^2 \ge 1$; set $\kappa_m := \sqrt{f - \Lambda} \ge \kappa_c \ge 1$ (so $f = \kappa_m^2 + \Lambda$). According to the sign of $f + \Lambda = \kappa_m^2 + 2\Lambda$, every solution of (8) falls into exactly one of three families:
- **Wavelike** ($\kappa_m^2 + 2\Lambda > 0$): $\kappa$ oscillates periodically in $[-\kappa_m, \kappa_m]$. Parameterizing $\kappa = \kappa_m \sin\phi$ gives $ds = 2\,d\phi / \sqrt{\kappa_m^2(1 + \sin^2\phi) + 2\Lambda}$, with $\phi_c := \arcsin(u_c) \in (0, \pi/2)$ where $u_c := \kappa_c/\kappa_m \in (0, 1)$.
- **Separatrix / borderline** ($\kappa_m^2 + 2\Lambda = 0$): $\Lambda = -\kappa_m^2/2 < 0$, and on the $\kappa > 0$ homoclinic branch $\kappa(s) = \kappa_m \operatorname{sech}(\kappa_m s/2)$.
- **Orbit-like** ($\kappa_m^2 + 2\Lambda < 0$): $\Lambda = -\frac{1}{2}(\kappa_{\min}^2 + \kappa_m^2) < 0$ with $0 < \kappa_{\min} := \sqrt{-(\kappa_m^2 + 2\Lambda)} < \kappa_m$, and $\kappa$ oscillates periodically in $[\kappa_{\min}, \kappa_m]$. Parameterizing $\kappa^2 = \kappa_{\min}^2\cos^2\phi + \kappa_m^2\sin^2\phi$ ($\phi \in [0, \pi/2]$) gives $ds = 2\,d\phi / \kappa(\phi)$, $\kappa^2 + \Lambda = -\frac{1}{2}(\kappa_m^2 - \kappa_{\min}^2)\cos(2\phi)$, and $2|\kappa'(\phi)| = \frac{1}{2}(\kappa_m^2 - \kappa_{\min}^2)\sin(2\phi)$.

---

## 5. Case I: $\Lambda > 0$ (Elementary Proof of $E(\gamma) \ge e_1(d)$)

Suppose the global multiplier of $\gamma$ satisfies $\Lambda > 0$.

**Proposition 5.1.** *If $\Lambda > 0$, then every free interior excursion $\eta_i$ of $\gamma$ satisfies $E(\eta_i) > 2 L(\eta_i)$.*

*Proof.* Since $\Lambda > 0$, we cannot have $F_i = 0$ (as $\kappa^2 + \Lambda > 0$), nor Subcase B1 (by (10), $\int (\kappa^2 + \Lambda)\,ds > 0$), nor the separatrix or orbit-like families (both require $\Lambda < 0$). Hence every free excursion $\eta_i$ is a reflection-symmetric **wavelike** elastica solving (11) and (12) with $\kappa_m > \kappa_c \ge 1$.

Because $\kappa^2 + \Lambda > 0$ everywhere, (11) forces $\kappa'(S) < 0$. Moreover, $\kappa$ cannot remain $\ge \kappa_c \ge 1$ on all of $(0, S)$ (i.e., the monotone descent from $+\kappa_m$ to $\kappa_c$ with no inflections is impossible), since otherwise $(1 - \kappa)(\kappa^2 + \Lambda) < 0$ strictly on $(0, S)$, contradicting (12). Therefore the half-excursion $[0, S]$ consists of $N_{\text{hp}} \ge 1$ full half-periods $[-\pi/2, \pi/2]$ (with $N_{\text{hp}} = 2m + 1$ if $\kappa(0) = -\kappa_m$, or $N_{\text{hp}} = 2m \ge 2$ if $\kappa(0) = +\kappa_m$) together with the terminal descent $\phi \in [\phi_c, \pi/2]$, where $u_c = \kappa_c/\kappa_m = \sin\phi_c \in (0, 1)$.

Set $\tau := \Lambda/\kappa_m^2 > 0$. Evaluating (11) in the variable $\phi$ gives
$$
\kappa_m \left(4 N_{\text{hp}} \int_0^{\pi/2} \frac{\sin^2\phi + \tau}{\sqrt{1 + \sin^2\phi + 2\tau}}\,d\phi + 2 \int_{\phi_c}^{\pi/2} \frac{\sin^2\phi + \tau}{\sqrt{1 + \sin^2\phi + 2\tau}}\,d\phi\right) = \kappa_m^2 \sqrt{(1 - u_c^2)(1 + u_c^2 + 2\tau)}.
$$
Since $1 + \sin^2\phi + 2\tau \le 2(1 + \tau)$ on $[0, \pi/2]$ and $N_{\text{hp}} \ge 1$, bounding the integrals below by replacing the denominator with $\sqrt{2(1+\tau)}$ gives
$$
\kappa_m \ge \frac{\pi(1 + 2\tau) + \bigl(\frac{\pi}{2} - \phi_c\bigr)(1 + 2\tau) + u_c\sqrt{1 - u_c^2}}{\sqrt{2(1+\tau)(1 - u_c^2)(1 + u_c^2 + 2\tau)}} > \frac{\bigl(\frac{3\pi}{2} - \arcsin u_c\bigr)(1 + 2\tau)}{\sqrt{2(1+\tau)(1 - u_c^2)(1 + u_c^2 + 2\tau)}}.
$$
Set $T := 1 + 2\tau > 1$, so $2(1 + \tau) = T + 1$ and $1 + u_c^2 + 2\tau = T + u_c^2$. Then
$$
\frac{T}{\sqrt{(T + 1)(T + u_c^2)}} = \frac{1}{\sqrt{(1 + 1/T)(1 + u_c^2/T)}} > \frac{1}{\sqrt{2(1 + u_c^2)}}.
$$
Hence, uniformly for all $\tau > 0$, $u_c \in (0, 1)$, and $N_{\text{hp}} \ge 1$,
$$
\kappa_m > \frac{\frac{3\pi}{2} - \arcsin u_c}{\sqrt{2(1 - u_c^4)}}. \tag{13}
$$
Splitting $[0, 1)$ into the five intervals $[0, 0.5]$, $[0.5, 0.65]$, $[0.65, 0.80]$, $[0.80, 0.90]$, $[0.90, 1)$ and using monotonicity of the numerator and denominator on each interval (verified in `verify_all.py`, Check 3), we obtain $\kappa_m > 2.92$ everywhere:
- on $[0, 0.5]$: $\ge \frac{4\pi/3}{\sqrt{2}} > 2.96$;
- on $[0.5, 0.65]$: $\ge \frac{3\pi/2 - \arcsin 0.65}{\sqrt{2(1 - 0.5^4)}} > 2.924$;
- on $[0.65, 0.80]$: $\ge \frac{3\pi/2 - \arcsin 0.80}{\sqrt{2(1 - 0.65^4)}} > 2.95$;
- on $[0.80, 0.90]$: $\ge \frac{3\pi/2 - \arcsin 0.90}{\sqrt{2(1 - 0.80^4)}} > 3.30$;
- on $[0.90, 1)$: $\ge \frac{\pi}{\sqrt{2(1 - 0.90^4)}} > 3.78$.

Now bound the average of $\kappa^2$ along $\eta_i$. On each quarter-period $[0, \pi/2]$ with weight $w(\phi) := (1 + \sin^2\phi + 2\tau)^{-1/2}$, we have $w(\phi) \in [(2 + 2\tau)^{-1/2},\, (1 + 2\tau)^{-1/2}]$, so
$$
\frac{\int_0^{\pi/2} \sin^2\phi\,w(\phi)\,d\phi}{\int_0^{\pi/2} w(\phi)\,d\phi} \ge \frac{\sqrt{1 + 2\tau}}{\sqrt{2(1 + \tau)}} \cdot \frac{\int_0^{\pi/2} \sin^2\phi\,d\phi}{\pi/2} = \frac{\sqrt{1 + 2\tau}}{2\sqrt{2(1 + \tau)}} > \frac{1}{2\sqrt{2}},
$$
because $1 + 2\tau > 1 + \tau$ for $\tau > 0$. On the tail $[\phi_c, \pi/2]$, since $\phi \mapsto \sin^2\phi$ is increasing on $[0, \pi/2]$, its $w$-weighted average on $[\phi_c, \pi/2]$ is at least its $w$-weighted average on $[0, \pi/2]$ (as $\mu_{[0, \phi_c]} \le \sin^2\phi_c \le \mu_{[\phi_c, \pi/2]}$). Since $\eta_i$ is a union of $2N_{\text{hp}}$ quarter-periods plus $2$ tails,
$$
\frac{E(\eta_i)}{L(\eta_i)} = \frac{\int_{-S}^S \kappa^2\,ds}{2S} - 1 > \frac{\kappa_m^2}{2\sqrt{2}} - 1 > \frac{2.92^2}{2\sqrt{2}} - 1 > 2.01 > 2. \qquad \square
$$

**Corollary 5.2.** *If $\Lambda > 0$ and (3) holds, then $E(\gamma) \ge e_1(d)$.*

*Proof.* Summing Proposition 5.1 over all free components $i \in I$ and using (3) and (4) gives
$$
L_{\text{free}} := \sum_{i \in I} L(\eta_i) < \frac{1}{2}\sum_{i \in I} E(\eta_i) = \frac{1}{2} E(\gamma) < \frac{1}{2}(4\pi) = 2\pi.
$$
Hence $|K| = L - L_{\text{free}} > (2\pi n + d) - 2\pi = 2\pi(n - 1) + d > 2\pi(n - 1)$. By Lemma 2.1 (Wall Excision), $E(\gamma) \ge e_1(d)$. $\square$

---

## 6. Case II: $\Lambda \le 0$ (Complete Exclusion)

Suppose now that $\Lambda \le 0$ and (3) holds. By Lemma 1.1, $\sum_{i \in I} \alpha(\eta_i) \ge d > 0$, so there exists at least one free interior excursion $\eta = \gamma|_{[a, b]}$ with
$$
\alpha(\eta) > 0 \qquad \text{and} \qquad E(\eta) \le E(\gamma) < 4\pi. \tag{14}
$$
We rule out every possible elastica type from §4 for $\eta$.

### 6.1. Circles ($F = 0$)
By Case A of §4, a circle excursion has $\kappa \equiv \kappa_c > 1$, hence $\alpha(\eta) < 0$, contradicting (14).

### 6.2. Closed free elasticae (Subcase B1)
By (10), a closed free elastica with $F \ne 0$ satisfies $\int_a^b (\kappa^2 + \Lambda)\,ds = 0$.
- It cannot be a **separatrix**, which is non-periodic and has $\kappa > 0$ with only one turning point.
- It cannot be **orbit-like**: over a half-period $\phi \in [0, \pi/2]$, pairing $\phi \in (0, \pi/4)$ with $\pi/2 - \phi \in (\pi/4, \pi/2)$ gives
  $$
  Y_{\text{hp}}^{\text{orb}} := \int_0^{\pi/2} \frac{-(\kappa_m^2 - \kappa_{\min}^2)\cos(2\phi)}{\kappa(\phi)}\,d\phi = -(\kappa_m^2 - \kappa_{\min}^2)\int_0^{\pi/4} \cos(2\phi)\left(\frac{1}{\kappa(\phi)} - \frac{1}{\kappa(\pi/2 - \phi)}\right)d\phi < 0, \tag{15}
  $$
  since $\cos(2\phi) > 0$ and $\kappa(\phi) < \kappa(\pi/2 - \phi)$ on $(0, \pi/4)$. Thus an orbit-like elastica can never satisfy (10).
- Therefore $\eta$ must be a **wavelike** closed elastica traversing $q \ge 1$ full periods, with $c := -\Lambda/\kappa_m^2 \in (0, 1/2)$ solving $Y_{\text{hp}}(c) = 0$, where for $c \in [0, 1/2)$ we define the normalized half-period integrals
  $$
  L_{\text{hp}}(c) := 4\int_0^{\pi/2} \frac{d\phi}{\sqrt{1 + \sin^2\phi - 2c}}, \qquad
  B_{\text{hp}}(c) := 4\int_0^{\pi/2} \frac{\sin^2\phi\,d\phi}{\sqrt{1 + \sin^2\phi - 2c}}, \qquad
  Y_{\text{hp}}(c) := 4\int_0^{\pi/2} \frac{(\sin^2\phi - c)\,d\phi}{\sqrt{1 + \sin^2\phi - 2c}}. \tag{16}
  $$
  Observe the pointwise derivative in $c \in [0, 1/2)$:
  $$
  \frac{\partial}{\partial c}\left(\frac{\sin^2\phi - c}{\sqrt{1 + \sin^2\phi - 2c}}\right) = -\frac{1 - c}{(1 + \sin^2\phi - 2c)^{3/2}} < 0, \tag{17}
  $$
  so $Y_{\text{hp}}(c)$ is strictly decreasing on $[0, 1/2)$ with $Y_{\text{hp}}(0) > 0$ and $\lim_{c \to 1/2^-} Y_{\text{hp}}(c) = -\infty$. Hence there is a unique root $c_8 \in (0, 1/2)$ (the figure-8 elastica modulus), certified in `verify_all.py` (Check 2) to satisfy $c_8 \in [0.394757, 0.394758]$.

  By (7), at the two curvature extrema $\kappa = \pm\kappa_m$, the horizontal separation is
  $$
  x(\kappa_m) - x(-\kappa_m) = \frac{4\kappa_m}{f} = \frac{4\kappa_m}{\kappa_m^2(1 - c_8)} = \frac{4}{\kappa_m(1 - c_8)}.
  $$
  Since $\eta \subset \overline{D}$ has diameter at most $2$, we obtain $\kappa_m \ge \frac{2}{1 - c_8}$. As $E(\eta) = 2q\bigl(\kappa_m B_{\text{hp}}(c_8) - L_{\text{hp}}(c_8)/\kappa_m\bigr)$ is strictly increasing in $\kappa_m > 0$, we obtain for every $q \ge 1$ (certified in Check 2)
  $$
  E(\eta) \ge 2\left(\frac{2}{1 - c_8} B_{\text{hp}}(c_8) - \frac{1 - c_8}{2} L_{\text{hp}}(c_8)\right) > 16.907 > 4\pi,
  $$
  contradicting (14).

### 6.3. Reflection-symmetric separatrix ($2\Lambda = -\kappa_m^2$)
On the $\kappa > 0$ homoclinic branch $\kappa(s) = \kappa_m\operatorname{sech}(\kappa_m s/2)$, the sole turning point is $\kappa(0) = \kappa_m$, so the half-excursion runs from $s = 0$ to $s = S > 0$ where $\kappa(S) = \kappa_c = \kappa_m\operatorname{sech}(u_c)$ ($u_c := \kappa_m S/2 > 0$) and $\kappa'(S) = -\frac{1}{2}\kappa_m \kappa_c \tanh u_c < 0$. Computing (11) directly yields
$$
\frac{1}{\kappa_m}\left(\int_0^S (\kappa^2 + \Lambda)\,ds + 2\kappa'(S)\right)
= 2\int_0^{u_c} \bigl(\operatorname{sech}^2 u - \tfrac{1}{2}\bigr)\,du - \kappa_c\tanh u_c
= (2 - \kappa_c)\tanh u_c - u_c \le \tanh u_c - u_c < 0
$$
for every $\kappa_c \ge 1$ and $u_c > 0$. Thus no separatrix excursion satisfies (11).

### 6.4. Reflection-symmetric orbit-like excursions ($0 < \kappa_{\min} < \kappa_c < \kappa_m$)
Here $\Lambda = -\frac{1}{2}(\kappa_{\min}^2 + \kappa_m^2) < 0$ and $\kappa > 0$ everywhere. We split at $\Lambda = -1$:

- **Subcase $\Lambda \le -1$:** Rewriting the exact tangency identity (12) using $(1 - \kappa)(\kappa^2 + \Lambda) = -(1 - \kappa)^2(1 + \kappa) + (1 + \Lambda)(1 - \kappa)$ gives
  $$
  (1 + \Lambda)\frac{\alpha(\eta)}{2} = \int_0^S (1 - \kappa)^2(1 + \kappa)\,ds > 0, \tag{18}
  $$
  since $\kappa > 0$ everywhere and $\kappa \not\equiv 1$. Because $1 + \Lambda \le 0$, (18) forces $\alpha(\eta) < 0$, contradicting (14).

- **Subcase $-1 < \Lambda < 0$:** Then $\kappa(\pi/4)^2 = \frac{1}{2}(\kappa_{\min}^2 + \kappa_m^2) = -\Lambda < 1 \le \kappa_c^2$, so $\phi_c \in (\pi/4, \pi/2)$ strictly, where $\kappa(\phi_c) = \kappa_c$. Let $A := \frac{1}{2}(\kappa_m^2 - \kappa_{\min}^2) > 0$. There are four possible symmetric modes for the half-excursion $[0, S]$ (plus $m \ge 0$ full periods, each contributing $2 Y_{\text{hp}}^{\text{orb}} < 0$ by (15)):
  1. **Mode `B2m`** ($\kappa(0) = \kappa_m$, $\kappa'(S) < 0$; $2m$ half-periods plus $[\phi_c, \pi/2]$): using $-\sin(2\phi_c) = \int_{\phi_c}^{\pi/2} 2\cos(2\phi)\,d\phi$,
     $$
     \int_{\phi_c}^{\pi/2} (\kappa^2 + \Lambda)\,ds + 2\kappa'(S) = A\int_{\phi_c}^{\pi/2} 2\cos(2\phi)\left(1 - \frac{1}{\kappa(\phi)}\right)d\phi < 0,
     $$
     because on $(\phi_c, \pi/2) \subset (\pi/4, \pi/2)$ we have $\cos(2\phi) < 0$ and $\kappa(\phi) > \kappa_c \ge 1$ strictly. Adding $2m Y_{\text{hp}}^{\text{orb}} \le 0$ keeps the LHS of (11) strictly negative.
  2. **Mode `B1m`** ($\kappa(0) = \kappa_{\min}$, $\kappa'(S) < 0$; $2m + 1$ half-periods plus $[\phi_c, \pi/2]$): equals the `B2m` tail plus $(2m + 1)Y_{\text{hp}}^{\text{orb}} < 0$, hence strictly negative.
  3. **Mode `B1p`** ($\kappa(0) = \kappa_{\min}$, $\kappa'(S) > 0$; $2m$ half-periods plus $[0, \phi_c]$): using $+\sin(2\phi_c) = \int_0^{\phi_c} 2\cos(2\phi)\,d\phi$, split $[0, \phi_c] = [0, \pi/2 - \phi_c] \cup [\pi/2 - \phi_c, \phi_c]$ (valid since $\phi_c > \pi/4$):
     $$
     \begin{aligned}
     \int_0^{\phi_c} (\kappa^2 + \Lambda)\,ds + 2\kappa'(S)
     &= A\int_0^{\pi/2 - \phi_c} 2\cos(2\phi)\left(1 - \frac{1}{\kappa(\phi)}\right)d\phi \\
     &\quad + A\int_{\pi/2 - \phi_c}^{\pi/4} 2\cos(2\phi)\left(\frac{1}{\kappa(\pi/2 - \phi)} - \frac{1}{\kappa(\phi)}\right)d\phi < 0.
     \end{aligned}
     $$
     Indeed, on $(0, \pi/2 - \phi_c) \subset (0, \pi/4)$ we have $\cos(2\phi) > 0$ and $\kappa(\phi) < \kappa(\pi/4) < 1$ so $1 - 1/\kappa(\phi) < 0$; on $(\pi/2 - \phi_c, \pi/4)$ we have $\cos(2\phi) > 0$ and $\kappa(\phi) < \kappa(\pi/2 - \phi)$ so $1/\kappa(\pi/2 - \phi) - 1/\kappa(\phi) < 0$. Adding $2m Y_{\text{hp}}^{\text{orb}} \le 0$ keeps (11) strictly negative.
  4. **Mode `B2p`** ($\kappa(0) = \kappa_m$, $\kappa'(S) > 0$; $2m + 1$ half-periods plus $[0, \phi_c]$): equals the `B1p` tail plus $(2m + 1)Y_{\text{hp}}^{\text{orb}} < 0$, hence strictly negative.

Thus no orbit-like excursion satisfies (11) with $\alpha(\eta) > 0$.

### 6.5. Reflection-symmetric wavelike excursions with $\Lambda \le 0$
Set $c := -\Lambda/\kappa_m^2 \in [0, 1/2)$ and $u_c := \kappa_c/\kappa_m = \sin\phi_c \in (0, 1)$ (note $\kappa_m = \kappa_c/u_c \ge 1/u_c$). For any interval $[a, b] \subset [-\pi/2, \pi/2]$, define the normalized integrals
$$
L(a, b; c) := \int_a^b \frac{2\,d\phi}{\sqrt{1 + \sin^2\phi - 2c}}, \quad
B(a, b; c) := \int_a^b \frac{2\sin^2\phi\,d\phi}{\sqrt{1 + \sin^2\phi - 2c}}, \quad
Y(a, b; c) := \int_a^b \frac{2(\sin^2\phi - c)\,d\phi}{\sqrt{1 + \sin^2\phi - 2c}},
$$
and write $L_{\text{tail}}(c, u_c) := L(\phi_c, \pi/2; c)$, $B_{\text{tail}}(c, u_c) := B(\phi_c, \pi/2; c)$, $Y_{\text{tail}}(c, u_c) := Y(\phi_c, \pi/2; c)$. Note the exact identities
$$
Y_{\text{tot}} = B_{\text{tot}} - c L_{\text{tot}}, \qquad E(\eta) = 2\left(\kappa_m B_{\text{tot}} - \frac{L_{\text{tot}}}{\kappa_m}\right), \tag{19}
$$
and the tangency equation (11):
$$
Y_{\text{tot}} + \sigma\,\kappa_m\sqrt{(1 - u_c^2)(1 + u_c^2 - 2c)} = 0, \qquad \sigma := \operatorname{sgn}(\kappa'(S)) \in \{-1, +1\}. \tag{20}
$$
We first prove an exact upper bound on $Y_{\text{tail}}(c, u_c)$ via a closed-form antiderivative comparison.

**Lemma 6.1 (Exact tail bound).** *For every $c \in [0, 1/2)$ and $u_c = \sin\phi_c \in (0, 1)$,*
$$
Y_{\text{tail}}(c, u_c) < \frac{1}{u_c}\sqrt{(1 - u_c^2)(1 + u_c^2 - 2c)} \le \kappa_m\sqrt{(1 - u_c^2)(1 + u_c^2 - 2c)}. \tag{21}
$$

*Proof.* Define $F(\phi) := \cot\phi\sqrt{1 + \sin^2\phi - 2c}$ on $(0, \pi/2]$. Direct differentiation gives
$$
-F'(\phi) - \frac{2(\sin^2\phi - c)}{\sqrt{1 + \sin^2\phi - 2c}}
= \frac{(1 + \sin^2\phi - 2c) - \sin^2\phi\cos^2\phi - 2\sin^2\phi(\sin^2\phi - c)}{\sin^2\phi\sqrt{1 + \sin^2\phi - 2c}}
= \frac{(1 - \sin^2\phi)(1 + \sin^2\phi - 2c)}{\sin^2\phi\sqrt{1 + \sin^2\phi - 2c}}
= \cot^2\phi\sqrt{1 + \sin^2\phi - 2c} > 0
$$
everywhere on $(0, \pi/2)$. Integrating over $[\phi_c, \pi/2]$ and using $F(\pi/2) = 0$ and $\kappa_m \ge 1/u_c$ yields (21). $\square$

There are four symmetric wavelike modes for the half-excursion $[0, S]$:

#### (a) Mode `A2m` with $m = 0$ ($\kappa(0) = +\kappa_m \to \kappa_c$, $\sigma = -1$, no inflections)
Here $Y_{\text{tot}} = Y_{\text{tail}}(c, u_c)$, so Lemma 6.1 directly yields $Y_{\text{tot}} - \kappa_m\sqrt{(1-u_c^2)(1+u_c^2-2c)} < 0$, violating (20). Thus `A2m` ($m = 0$) has no solutions.

#### Disk-containment lower bound on $\kappa_m$ for all remaining modes
Every remaining wavelike mode (`A1p` with $m \ge 0$, `A2p` with $m \ge 0$, `A1m` with $m \ge 0$, `A2m` with $m \ge 1$) visits $\kappa = -\kappa_m$ at least once. Evaluating $x(\kappa = -\kappa_m)$ in (7) with $f = \kappa_m^2(1 - c) > 0$ and $M = \kappa_c^2 - 2\kappa_c - c\kappa_m^2$, the containment constraint $x(-\kappa_m) \ge -1$ reads
$$
-2\kappa_m + \kappa_c^2 - 2\kappa_c - c\kappa_m^2 \ge -\kappa_m^2(1 - c) \quad \Longleftrightarrow \quad \kappa_m^2(1 - 2c + u_c^2) \ge 2\kappa_m(1 + u_c),
$$
and since $1 - 2c + u_c^2 > 0$,
$$
\kappa_m \ge \kappa_m^{\text{disk}}(c, u_c) := \frac{2(1 + u_c)}{1 - 2c + u_c^2} \ge \frac{2}{1 - c} \ge 2, \tag{22}
$$
where the middle inequality follows immediately from $(1 + u_c)(1 - c) - (1 - 2c + u_c^2) = (1 - u_c)(u_c + c) \ge 0$.

Whenever $c > 0$, substituting $L_{\text{tot}} = (B_{\text{tot}} - Y_{\text{tot}})/c$ and (20) into (19) eliminates $L_{\text{tot}}$ completely (removing the logarithmic divergence of $L_{\text{hp}}(c)$ as $c \to 1/2^-$):
$$
\frac{E(\eta)}{2} = B_{\text{tot}}\left(\kappa_m - \frac{1}{c\kappa_m}\right) - \frac{\sigma}{c}\sqrt{(1 - u_c^2)(1 + u_c^2 - 2c)}. \tag{23}
$$

#### (b) Modes `A1p` ($m \ge 0$) and `A2p` ($m \ge 0$) ($\sigma = +1$)
Here $[0, S]$ consists of $N_{\text{hp}} - 1$ full half-periods plus $[-\pi/2, \phi_c]$, where $N_{\text{hp}} = 2m + 1 \ge 1$ (`A1p`) or $N_{\text{hp}} = 2m + 2 \ge 2$ (`A2p`). Writing $Y_{\text{tot}} = N_{\text{hp}} Y_{\text{hp}}(c) - Y_{\text{tail}}(c, u_c)$, equation (20) with $\sigma = +1$ reads
$$
-N_{\text{hp}}\,Y_{\text{hp}}(c) = \kappa_m\sqrt{(1 - u_c^2)(1 + u_c^2 - 2c)} - Y_{\text{tail}}(c, u_c) > 0
$$
by Lemma 6.1! Hence $Y_{\text{hp}}(c) < 0$, which by strict monotonicity (17) and Check 2 forces
$$
c > c_8 > c_0 := 0.39475.
$$
For all $c \in [c_0, 1/2)$, (22) gives $\kappa_m \ge \kappa_m^{\text{disk}}(c, u_c) \ge 2/(1 - c_0) > 3.30$, so $c\kappa_m > c_0 \cdot 3.30 > 1.30 > 1$. Therefore $\kappa_m - 1/(c\kappa_m) > 0$ is strictly increasing in both $\kappa_m$ and $c$. Since $N_{\text{hp}} \ge 1$, we have $B_{\text{tot}} \ge B(-\pi/2, \phi_c; c) \ge B(-\pi/2, \phi_c; c_0)$, and every term on the right-hand side of (23) (with $\sigma = +1$) is strictly increasing in $c \in [c_0, 1/2)$:
$$
E(\eta) \ge g_{\text{A1p}}(u_c) := 2\left[B(-\pi/2, \phi_c; c_0)\left(\kappa_m^{\text{disk}}(c_0, u_c) - \frac{1}{c_0\,\kappa_m^{\text{disk}}(c_0, u_c)}\right) - \frac{1}{c_0}\sqrt{(1 - u_c^2)(1 + u_c^2 - 2c_0)}\right].
$$
Note that $u \mapsto \kappa_m^{\text{disk}}(c_0, u) = 2(1+u)/(1 - 2c_0 + u^2)$ is unimodal (quasiconcave) on $[0, 1]$, as its derivative numerator $(1 - 2c_0) - 2u - u^2$ changes sign once from positive to negative; hence its minimum on any subinterval is attained at an endpoint. Partitioning $[0, 1]$ into $100$ subintervals in `mpmath.iv` (Check 4 of `verify_all.py`) certifies
$$
E(\eta) \ge \min_{u_c \in [0, 1]} g_{\text{A1p}}(u_c) > 12.921 > 4\pi,
$$
contradicting (14).

#### (c) Modes `A1m` ($m \ge 0$) and `A2m` ($m \ge 1$) ($\sigma = -1$)
Here $[0, S]$ consists of $N_{\text{hp}}$ full half-periods plus $[\phi_c, \pi/2]$, where $N_{\text{hp}} = 2m + 1 \ge 1$ (`A1m`) or $N_{\text{hp}} = 2m \ge 2$ (`A2m`). We split at $c = 0.35$:

- **Subcase $c \in [0.35, 1/2)$:** By (22), $\kappa_m \ge 2/(1 - c) \ge 2/0.65 > 3.07$ and $c\kappa_m \ge 2c/(1 - c) \ge 0.70/0.65 > 1$, so $\kappa_m - 1/(c\kappa_m) \ge \frac{2}{1-c} - \frac{1-c}{2c} \ge \frac{2}{0.65} - \frac{0.65}{0.70} > 2.148$. Since $B_{\text{tot}} \ge B_{\text{hp}}(c) \ge B_{\text{hp}}(0.35)$ and the second term in (23) is nonnegative ($\sigma = -1$), Check 5a of `verify_all.py` certifies
  $$
  E(\eta) \ge 2 B_{\text{hp}}(0.35)\left(\frac{2}{0.65} - \frac{0.65}{0.70}\right) > 13.576 > 4\pi.
  $$

- **Subcase $c \in [0, 0.35]$:** Here $c < c_8$, so $Y_{\text{hp}}(c) \ge Y_{\text{hp}}(0.35) > 0.467 > 0$. Furthermore, for all $c \in [0, 0.35]$ and $\kappa_m \ge 2$, each full half-period has positive excess energy:
  $$
  \kappa_m B_{\text{hp}}(c) - \frac{L_{\text{hp}}(c)}{\kappa_m} \ge 2 B_{\text{hp}}(0) - \frac{L_{\text{hp}}(0.35)}{2} > 0
  $$
  (verified in Check 5). Dropping the $N_{\text{hp}} - 1 \ge 0$ extra half-periods from $E(\eta)$ and using $N_{\text{hp}} Y_{\text{hp}}(c) \ge Y_{\text{hp}}(c)$ in (20) yields
  $$
  \kappa_m \ge \underline{\kappa}(c, u_c) := \max\left\{\kappa_m^{\text{disk}}(c, u_c),\; \frac{Y_{\text{hp}}(c) + Y_{\text{tail}}(c, u_c)}{\sqrt{(1 - u_c^2)(1 + u_c^2 - 2c)}}\right\}
  $$
  and
  $$
  E(\eta) \ge 2\left(\underline{\kappa}(c, u_c)\bigl(B_{\text{hp}}(c) + B_{\text{tail}}(c, u_c)\bigr) - \frac{L_{\text{hp}}(c) + L_{\text{tail}}(c, u_c)}{\underline{\kappa}(c, u_c)}\right). \tag{24}
  $$
  We cover $u_c \in [0, 1)$ in two regions:
  1. **Corner $u_c \in [0.998, 1)$:** On $[\phi_c, \pi/2]$ we have $\sin^2\phi \ge 0.998^2 > 0.35 \ge c$, so $Y_{\text{tail}}(c, u_c) \ge 0$, while $\sqrt{(1 - u_c^2)(1 + u_c^2 - 2c)} \le \sqrt{2(1 - 0.998^2)}$. Hence $\kappa_m \ge Y_{\text{hp}}(0.35)/\sqrt{2(1 - 0.998^2)} > 5.231$, and dropping the nonnegative tail energy $E_{\text{tail}} = 2\int_{\phi_c}^{\pi/2}(\kappa^2 - 1)\,ds \ge 0$ (as $\kappa \ge \kappa_c \ge 1$) gives (Check 5b)
     $$
     E(\eta) \ge 2\left(\kappa_m B_{\text{hp}}(0) - \frac{L_{\text{hp}}(0.35)}{\kappa_m}\right) > 22.133 > 4\pi.
     $$
  2. **Compact box $(c, u_c) \in [0, 0.35] \times [0, 0.998]$:** On each rectangle $[c_{\text{lo}}, c_{\text{hi}}] \times [u_{\text{lo}}, u_{\text{hi}}]$, $B_{\text{hp}}$ and $L_{\text{hp}}$ are increasing in $c$, $Y_{\text{hp}}$ is decreasing in $c$, $B_{\text{tail}}$ and $L_{\text{tail}}$ are increasing in $c$ and decreasing in $u$, and $Y_{\text{tail}}(c, u) \ge Y_{\text{tail}}(c_{\text{hi}}, u_{\text{hi}}) + \min\bigl(0,\, (\arcsin u_{\text{hi}} - \arcsin u_{\text{lo}}) f_Y(u_{\text{lo}}; c_{\text{hi}})\bigr)$ because $\phi \mapsto f_Y(\phi; c) := 2(\sin^2\phi - c)/\sqrt{1 + \sin^2\phi - 2c}$ is strictly increasing on $[0, \pi/2]$ (derivative in $s = \sin^2\phi$ is $(2 - 3c + s)/(1 + s - 2c)^{3/2} > 0$) and decreasing in $c$ by (17). Covering $[0, 0.35] \times [0, 0.998]$ with $364$ rectangles in `mpmath.iv` (Check 5c of `verify_all.py`) certifies
     $$
     E(\eta) > 14.227 > 4\pi.
     $$

Every case with $\Lambda \le 0$ contradicts (14). Therefore $\Lambda \le 0$ is impossible under (3).

---

## 7. Proof of Theorem 1 and Exact Transition Phase

*Proof of Theorem 1.* For $d \in \{0, 2\pi\}$, both sides of (1) vanish. For $d \in (0, 2\pi)$ and $n = 1$, $e_1(d) \ge \min\{e_1(d), 2(2\pi - d)\}$ is tautological. For $n \ge 2$, let $\gamma \in \mathcal{C}(2\pi n + d)$ minimize $B(2\pi n + d)$. If $E(\gamma) \ge 2(2\pi - d)$, we are done. Otherwise (3) holds; normalizing $\gamma$ as in §1, Lemma 3.1 gives a global multiplier $\Lambda \in \mathbb{R}$. Section 6 rules out $\Lambda \le 0$, so $\Lambda > 0$, and Corollary 5.2 yields $E(\gamma) \ge e_1(d)$. Thus $e_n(d) \ge \min\{e_1(d), 2(2\pi - d)\}$ for all $n \ge 1$ and $d \in [0, 2\pi]$. Combining with $e(d) = \lim_{n \to \infty} e_n(d) \le \min\{e_1(d), 2(2\pi - d)\}$ (Zhang–Cui [6, Eq. (3)]) establishes (1). $\square$

**Remark (Exact phase transition $d_*$).** As shown in §5, any minimizer of $B(2\pi n + d)$ with $E(\gamma) < 2(2\pi - d)$ has $\Lambda > 0$ and $|K| > 2\pi(n-1) > 0$, so $\kappa_c = 1$ (since $\kappa = 1$ a.e. on $K$ and $\kappa$ is continuous) and every free excursion belongs to the $\Lambda > 0$ wavelike branch. The single-lobe inward elastica blister (`A1m`, $m = 0$, $\kappa_c = 1$) hits $E = 2(2\pi - d)$ at
$$
\kappa_{m,*} \approx 4.4766631652, \qquad \Lambda_* \approx 75.8616216608, \qquad d_* \approx 0.048028002360, \qquad \Delta\theta_* \approx 1.2821312 < 2\pi,
$$
with $|\gamma| \le 1$ throughout (verified in `verify_all.py`, Check 6), refining Zhang–Cui's lower bound $d_* > 0.035$ to $d_* \approx 0.048028$.

---

## Appendix: Independent Verification of the Reversal Bound $e_A > 2\pi$ and Taylor-Jet Quadrature

For complete self-containedness, we summarize the free reversal bound $e_A > 2\pi$ of Zhang–Cui [6, §§10–15] (solving Mugnai's connector question [1, §6]) and document its independent verification in `verify_all.py` (Check 1):

1. Extending finite reversal arcs by unit-circle tails and grouping alternating threshold crossings of $p = \pm 1/2$ yields an entire minimizer $\gamma_\infty$ attaining $e_\infty \le e_A$ with $p(\pm\infty) = \mp 1$ [6, §11].
2. Free interior variations give $F = (\kappa^2 + 1)T + 2\kappa' N$ constant and $2\kappa'' + \kappa(\kappa^2 + 1) = 0$ on every free interval, forcing $F$-speed $\ge 1/|F|$ and finite free length $\le 2|F|$. Extracting the free arc between the last $p = +1$ contact before the first $p = -1$ contact attains $e_\infty = e_A$ [6, §12].
3. Endpoint rotation $\eta = \chi J\gamma$ yields $\gamma \times F = 2\kappa$, forcing $\kappa(0) = +1$, $\kappa(\ell) = -1$, $f := |F| > 2$, and $\kappa' > 0$ at both endpoints. Setting $x = f - 1 > 1$, $\kappa = \sqrt{x}\sin t$, $t_0 = \arcsin(1/\sqrt{x})$, the phase runs from $t_0$ to $2\pi m - t_0$ ($m \ge 1$), giving $R(x) := \sqrt{(x-1)(x+3)} = 4m A_1(x) - 2 C_1(x)$ and $e_A = 4(2m A_{-1}(x) - C_{-1}(x))$, where $A_j(x) = \int_0^{\pi/2} H_j\,dt$, $C_j(x) = \int_0^{t_0} H_j\,dt$, and $H_j(t, x) = (x\sin^2 t + j)/\sqrt{2 + x(1 + \sin^2 t)}$ [6, §§13–14].
4. Elementary bounds exclude $m \ge 2$ (via $A_1 \ge \frac{\pi(x+2)}{4\sqrt{2(x+1)}}$ on $x \le 10$ and $A_{-1} > 1 \implies e_A > 16 > 3\pi$ on $x > 10$), exclude $x \in (1, 4]$ for $m = 1$, and prove $G'(x) > 0$ on $[4, \infty)$ for $G := R - 4A_1 + 2C_1$ [6, §§14–15]. Every one of these scalar inequalities is re-certified in `mpmath.iv` in Check 1.
5. **Taylor-jet interval quadrature:** To enclose $\int_a^b f(x)\,dx$ rigorously in `mpmath.iv` (38 decimal digits), we reparametrize $x(u) = (1-u)a + u b$ on $u \in [0, 1]$, subdivide $[0, 1]$ into $P$ uniform cells of halfwidth $h = 1/(2P)$, evaluate the truncated Taylor series of even order $K$ at each cell midpoint $x_{\text{mid}}$ and over the whole cell enclosure $x_{\text{cell}}$, and sum $\sum_{i=0, \text{ even}}^{K-2} \frac{2 p_i h^{i+1}}{i+1} + \frac{2 r_K h^{K+1}}{K+1}$ (valid by Taylor's theorem with Lagrange remainder since $(u - u_{\text{mid}})^K \ge 0$). Check 1 certifies $G(6.3157395969458300) < 0 < G(6.3157395969458301)$ and $e_A \in [7.65757682690015, 7.65757682690016]$, hence $2e_A > 15.31515 > 4\pi$.

---

## References

[1] L. Mugnai, *Confined elastic wires of large length: the sharp second-order asymptotics*, arXiv:2609.10605v2 (2026). https://arxiv.org/abs/2609.10605v2

[2] S. Wojtowytsch, *Confined elasticae and the buckling of cylindrical shells*, Adv. Calc. Var. (2019), doi:10.1515/acv-2019-0033; preprint arXiv:1812.05045. https://arxiv.org/abs/1812.05045

[3] S. Conti and P. Dondl, *Logarithmic lower bounds for confined thin elastic sheets*, arXiv:2612.37296v1 (2026). https://arxiv.org/abs/2612.37296v1

[4] S. Conti and P. Dondl, *A logarithmic lower bound for clamped conical sheets*, arXiv:2612.00263 (2026). https://arxiv.org/abs/2612.00263

[5] A. Figalli and C. Mooney, *An obstacle problem for conical deformations of thin elastic sheets*, Arch. Ration. Mech. Anal. 226 (2017), doi:10.1007/s00205-017-1195-z; preprint arXiv:1707.02940. https://arxiv.org/abs/1707.02940

[6] X. Zhang and Z. Cui, *Where does a long confined wire store a fractional turn?*, Physics Commons PC-90989 (Issue #8885) and companion note `wire-phase` (commit `38a237a2d66cb5a2ab35e7f50c8611733930e724`, December 2026). https://github.com/DelicateNorman/wire-phase/tree/38a237a2d66cb5a2ab35e7f50c8611733930e724
