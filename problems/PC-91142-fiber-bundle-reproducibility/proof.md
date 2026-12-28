# Joint survival law for all c > 0 via a tilted comparison bound

The old (26) is withdrawn. The inner weights have degree N−1−i. Combining the operators before expansion gives (24), with no order N^(−3/2) term on constants. The factor 1−N^(−1/4)/2 supplies positive slack even near the diagonal. In Section 7 the large-denominator substitution was in the wrong direction and has been replaced by a direct product bound.

The review identified the varying-degree error near the diagonal. [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/10654#issuecomment-8135043242).

**Author:** Qingyun Qian (The Hong Kong University of Science and Technology (Guangzhou))
**Problem:** Physics Commons **PC-91142** (Proposal issue `#10119`)

---

## 1. Main Theorem and Reduction

Let integer $m \ge 4$ tend to infinity, set $g := m - 3$, $h := \log m$, and $L := \lceil m \sqrt{h} \rceil$. For an anchored interval of $n$ ordinary sites $\{1, \dots, n\}$ flanked by permanent intact anchors at $0$ and $n+1$ with i.i.d. $\mathrm{Uniform}\{1, \dots, m\}$ rank thresholds $\omega = (\omega_1, \dots, \omega_n)$, a surviving fiber with $i$ consecutive broken sites immediately to its left and $j$ immediately to its right bears load $2 + i + j$ (in rank units) and breaks if its rank is at most $2 + i + j$. Let $f(\omega) \in \{0, 1\}$ denote the indicator that all $L$ ordinary sites fail, $p_L := \Pr(f(\omega) = 1)$, and $w_n := s_n m^{-n}$ for $0 \le n \le g + 1$, where $s_0 = 1$ and
$$
s_n = 2n s_{n-1} - \frac{1}{2} \sum_{i+j=n-2} (i - j)^2 s_i s_j \qquad (n \ge 1). \tag{1}
$$
On two rings of size $N_m = \lfloor \sqrt{m} / w_g \rfloor$ with reflected coupled thresholds $U_i$ and $V_i = \operatorname{dist}(U_i + \frac{2c}{m \log m} \xi_i, 2\mathbb{Z})$ ($c > 0$ fixed), let $J_m(c)$ be the probability that both rings survive.

**Theorem 1 (Resolution of PC-91142).** *For every fixed $c > 0$,*
$$
\lim_{m \to \infty} J_m(c) = \exp(-2 + e^{-c}).
$$

### Reduction to the Alternative-Trigger Fraction $\theta_m$

In the proposer's note (`DelicateNorman/fracture-twins`, commit `946125712fa194b039d9edd9e20a8135bc14cf21`, §§5–21), the following results are established:
1. (**Short-segment asymptotics, §§7–8**): Setting $q_n := s_n / n!$ and $v_n := q_n / q_{n-1} = s_n / (n s_{n-1})$,
   $$
   v_n = 1 + n^{-1/2} + \frac{5}{4n} + O(n^{-3/2}), \qquad s_n = C_* n!\, e^{2\sqrt{n}}\, n^{3/4}\bigl(1 + O(n^{-1/2})\bigr) \tag{2}
   $$
   for a constant $C_* > 0$, with $v_n \ge 1 + 1/n$ for all $n \ge 1$.
2. (**Tail convolution bound, §9 Eq. (11)**):
   $$
   \sum_{i=1}^{g} w_i = O(m^{-1}), \qquad \sum_{\substack{0 \le i, j \le g \\ i + j \ge g + 1}} w_i w_j = O(w_g / m), \qquad \sum_{\substack{1 \le i, j \le g - 1 \\ i + j = g}} w_i w_j = O(w_g / m). \tag{3}
   $$
3. (**Intermediate-length failure rate, §12 Eq. (13)**):
   $$
   p_L = (L - g) \frac{w_g}{\sqrt{m}}\bigl(1 + O(m^{-1/2})\bigr) = \bigl(1 + o(1)\bigr) \frac{L w_g}{\sqrt{m}}. \tag{4}
   $$
4. (**Two-forced-site equivalence, §§18–21**): For distinct sites $i, j \in \{1, \dots, L\}$ and background $\omega_{-i,-j}$, hold both $i, j$ intact and run all other deletions to exhaustion; let $a, b \in \{2, \dots, m\}$ be the resulting capped loads on $i, j$. Then delete $j$ alone (holding $i$ intact) to obtain capped load $A \ge a$ on $i$, and delete $i$ alone (holding $j$ intact) to obtain capped load $B \ge b$ on $j$. Define the alternative-trigger event
   $$
   E_{i, j} := \bigl\{\omega_{-i,-j} : f(1_i, 1_j, \omega_{-i,-j}) = 1,\; a < A < m,\; b < B < m\bigr\}
   $$
   and the conditional fraction
   $$
   \theta_m := \frac{\sum_{i \ne j} m^{-2} \Pr(E_{i, j})}{\sum_{i \ne j} m^{-2} \Pr(f(1_i, 1_j) = 1)} = \frac{2 + o(1)}{p_L h^2} \sum_{1 \le i < j \le L} m^{-2} \Pr(E_{i, j}), \tag{5}
   $$
   where the denominator equals $(1 + o(1)) p_L h^2$ by §16 Eq. (19) and ordered pairs are halved by symmetry. By §21 of the proposer's note, Theorem 1 holds for every fixed $c > 0$ if and only if $\lim_{m \to \infty} \theta_m = 0$.

We establish the following quantitative bound, which immediately implies Theorem 1:

**Theorem 2.** *As $m \to \infty$,*
$$
\sum_{1 \le i < j \le L} m^{-2} \Pr(E_{i, j}) = O(p_L \log m), \qquad \text{and hence} \qquad \theta_m = O\!\left(\frac{1}{\log m}\right) \longrightarrow 0.
$$

*(Remark: Exact finite-size Gibbs diagnostics suggest the true scaling is $\theta_m = \Theta((\log m)^{-2})$; our $O((\log m)^{-1})$ upper bound is already one full logarithmic factor tighter than the $o(1)$ threshold required by §21.)*

---

## 2. Structural Decomposition and the Wall-Jump Lemma

Throughout, we take $m$ sufficiently large so that $L = \lceil m\sqrt{\log m}\rceil > 2g + 1$. Fix $1 \le i < j \le L$ and a background configuration $\omega_{-i,-j} \in E_{i, j}$. Let $S_{ij}, S_i, S_j \subseteq \{0, 1, \dots, L+1\}$ denote the terminal sets of surviving sites (always including the permanent anchors $0$ and $L+1$) when:
- $S_{ij}$: both $i$ and $j$ are held permanently intact;
- $S_i$: $i$ is held permanently intact and $\omega_j = 1$;
- $S_j$: $j$ is held permanently intact and $\omega_i = 1$.

**Lemma 2.1 (Gap confinement and bridge geometry).** *For every $\omega_{-i,-j} \in E_{i, j}$:*
1. *Every broken gap between consecutive elements of $S_i$ (respectively $S_j$) has length at most $g = m - 3$. Consequently, neither $[1, i-1]$ nor $[j+1, L]$ contains a self-failing subinterval of length at least $g + 1$.*
2. *Let $u_1 \in S_j$ be the survivor immediately to the left of $j$ in $S_j$, and let $v_1 \in S_i$ be the survivor immediately to the right of $i$ in $S_i$. Then $0 \le u_1 < i < j < v_1 \le L+1$, the anchored interval $I_L := [u_1 + 1, j - 1]$ fails completely when $\omega_i = 1$, and the anchored interval $I_R := [i + 1, v_1 - 1]$ fails completely when $\omega_j = 1$.*
3. *Setting $\alpha := i - u_1 - 1 \ge 0$, $d := j - i - 1 \ge 0$, $\beta := v_1 - j - 1 \ge 0$, $\ell := |I_L| = \alpha + d + 1$, $r := |I_R| = d + \beta + 1$, and $M := |(u_1, v_1)| = \alpha + d + \beta + 2 = \ell + \beta + 1 = r + \alpha + 1$, we have $\ell \le g$, $r \le g$, and $M \le 2g$.*

*Proof.*
(1) Suppose a broken gap $(x, y)$ between consecutive elements of $S_i$ had length $y - x - 1 \ge m - 2$. Since $i \in S_i$ separates $0$ from $L+1$, we cannot have $(x, y) = (0, L+1)$. Any ordinary site $s \in \{x, y\} \setminus \{0, i, L+1\}$ would bear load at least $2 + (m - 2) = m \ge \omega_s$, contradicting its stability in $S_i$. Hence one of $\{x, y\}$ must equal $i$, forcing $i$'s load to satisfy $A \ge 2 + (m - 2) = m$, contradicting $A < m$. The identical argument applies to $S_j$. Because $i$ acts as a permanent anchor on the right of $[1, i-1]$ in $S_i$, any self-failing subinterval of $[1, i-1]$ breaks completely in $S_i$, so its length is at most $g$; symmetrically for $[j+1, L]$ in $S_j$.

(2)–(3) When $i$ is deleted while $j$ is held intact, $j$ separates $[1, j-1]$ from $[j+1, L]$, so $j$'s right survivor in $S_j$ is unchanged from $S_{ij}$. The strict increase $b < B$ therefore forces $j$'s left survivor to move strictly leftward, which occurs only if all sites in $(i, j)$ break in $S_j$, giving $u_1 < i$ and full failure of $I_L = [u_1 + 1, j - 1]$ with anchors $u_1, j$ and $\omega_i = 1$. By (1), $\ell = j - u_1 - 1 \le g$. The statements for $v_1$ and $I_R$ follow symmetrically from $a < A < m$. Clearly $M = \ell + r - d = \alpha + d + \beta + 2 \le 2g$. $\square$

For integers $k \ge 1$ and $\beta \ge 0$, define the $m$-independent integer counts (evaluated for $m > k + \beta + 1$, where no cutoff triggers):
- $f_k(\beta) := m^\beta \Pr\bigl([1, k + \beta]\text{ fails completely when }[1, k]\text{ is pre-broken}\bigr)$, with $f_k(0) = 1$;
- $P_M(a, b) := m^{a+b} \Pr\bigl([1, a + M + b]\text{ fails completely when }[a+1, a+M]\text{ is pre-broken}\bigr)$ for $M \ge 1$ and $a, b \ge 0$, with $P_M(0, 0) = 1$.

Note that assigning rank $1$ to a single site is identical in failure dynamics to pre-breaking that site (since every load is at least $2$). Because $\ell \le g$ and $r \le g$, no load cutoff can occur inside $I_L$ or $I_R$.

**Lemma 2.2 (Wall-Jump Lemma and decoupled upper bound).** *For $1 \le K \le L$ and $0 \le u \le L - K$, let $q_L^{\mathrm{loc}}(K; u)$ be the probability that $[1, L]$ fails completely when $[u+1, u+K]$ is pre-broken AND neither $[1, u]$ nor $[u+K+1, L]$ contains a self-failing subinterval of length at least $g + 1$. Set $\overline{q}_L^{\mathrm{loc}}(K) := \max_{0 \le u \le L - K} q_L^{\mathrm{loc}}(K; u)$. Then for all $m$ with $L > 2g + 1$,*
$$
\sum_{1 \le i < j \le L} m^{-2} \Pr(E_{i, j}) \;\le\; 2 L \sum_{\substack{d \ge 0,\; 0 \le \alpha \le \beta \\ \ell \le g,\; r \le g}} m^{-(M + 1)}\, (\alpha + \beta + 2)\, P_1(\alpha, d)\, f_{d + 1}(\beta)\, \overline{q}_L^{\mathrm{loc}}(M + 1), \tag{6}
$$
*where $\ell = \alpha + d + 1$, $r = d + \beta + 1$, and $M = \alpha + d + \beta + 2$.*

*Proof.* By left-right reflection $x \mapsto L + 1 - x$, the contribution of configurations with $\alpha > \beta$ equals that with $\alpha < \beta$, so restricting to $\alpha \le \beta$ and multiplying by $2$ gives an upper bound. Fix $\omega_{-i,-j} \in E_{i, j}$ with $u_1, v_1, \alpha, d, \beta$ from Lemma 2.1.

Consider the interior event $\mathcal{E}_{\mathrm{in}}(u_1, i, j, v_1)$ that $I_L = (u_1, j)$ fails with $i$ pre-broken and $I_R = (i, v_1)$ fails with $j$ pre-broken. By monotonicity on $I_R$, pre-breaking the entire prefix $[i+1, j]$ of length $d + 1$ can only aid failure, so the right wing $W_R := [j+1, v_1 - 1]$ of length $\beta$ must fail one-sidedly with $d + 1$ pre-broken sites to its left. Since $I_L \setminus \{i\}$ and $W_R$ are disjoint subsets of $(u_1, v_1) \setminus \{i, j\}$,
$$
m^{-2} \Pr\bigl(\mathcal{E}_{\mathrm{in}}(u_1, i, j, v_1)\bigr) \;\le\; m^{-2} \bigl(P_1(\alpha, d) m^{-(\alpha + d)}\bigr) \bigl(f_{d + 1}(\beta) m^{-\beta}\bigr) \;=\; m^{-M} P_1(\alpha, d)\, f_{d + 1}(\beta). \tag{7}
$$

Next, form the candidate survivor set
$$
S_{\mathrm{union}} := \bigl(S_j \cap [1, u_1]\bigr) \cup \bigl(S_i \cap [v_1, L]\bigr) \cup \{0, L+1\}.
$$
Because $v_1 - u_1 = M + 1 \le 2g + 1 < L + 1$, we cannot have both $u_1 = 0$ and $v_1 = L + 1$, so $S_{\mathrm{union}}$ contains at least one ordinary site (either $u_1 \ge 1$ or $v_1 \le L$). Every site $s \in S_j \cap [1, u_1 - 1]$ has the exact same left and right neighbors in $S_{\mathrm{union}}$ as in $S_j$ (since $u_1 \in S_{\mathrm{union}}$) and is therefore stable; similarly every site $s \in S_i \cap [v_1 + 1, L]$ is stable.

Since $f(1_i, 1_j, \omega_{-i,-j}) = 1$, no nonempty ordinary subset can be stable when $\omega_i = \omega_j = 1$. Hence at least one of the two boundary sites $u_1$ or $v_1$ must fail in $S_{\mathrm{union}}$:
- **Left-wall jump:** $u_1 \ge 1$ and $u_1$ breaks in $S_{\mathrm{union}}$. Let $a'$ be the broken gap immediately to the left of $u_1$ in $S_j$. Because $u_1$ survived in $S_j$, no deletion to the right of $u_1$ ever affected $[1, u_1 - 1]$, so $a'$ is determined solely by $\omega_{[1, u_1 - 1]}$ (it is the rightmost broken gap of the anchored interval $[1, u_1 - 1]$). Stability of $u_1$ in $S_j$ gives $\omega_{u_1} > 2 + a' + \ell$, while failure of $u_1$ in $S_{\mathrm{union}}$ gives $\omega_{u_1} \le 2 + a' + M = 2 + a' + \ell + (\beta + 1)$. Furthermore, since $u_1$ and all of $(u_1, v_1)$ break under $(1_i, 1_j, \omega_{-i,-j})$, the exterior configuration $\omega_{[1, u_1 - 1] \cup [v_1, L]}$ must cause $[1, L]$ to fail when $[u_1, v_1 - 1]$ (length $M + 1$) is pre-broken, and by Lemma 2.1(1) neither $[1, u_1 - 1] \subset [1, i - 1]$ nor $[v_1, L] \subset [j + 1, L]$ contains a self-failing subinterval of length $\ge g + 1$.
  Conditioned on $\omega_{[1, u_1 - 1] \cup [v_1, L]}$, the rank $\omega_{u_1}$ is independent $\mathrm{Uniform}\{1, \dots, m\}$, while $a'$ is fixed; hence the probability that $\omega_{u_1} \in (2 + a' + \ell, 2 + a' + M]$ is at most $(\beta + 1)/m$. Since $(u_1, v_1) \setminus \{i, j\}$, $\{u_1\}$, and $[1, u_1 - 1] \cup [v_1, L]$ are pairwise disjoint, multiplying (7) by $\frac{\beta + 1}{m} q_L^{\mathrm{loc}}(M + 1; u_1 - 1)$ bounds the left-wall-jump contribution for fixed $(u_1, \alpha, d, \beta)$.
- **Right-wall jump:** Symmetrically, $v_1 \le L$ and $2 + r + b' < \omega_{v_1} \le 2 + M + b'$ (an interval of width $\alpha + 1$ determined solely by $\omega_{[v_1 + 1, L]}$), while $\omega_{[1, u_1] \cup [v_1 + 1, L]}$ satisfies the local exterior event with $[u_1 + 1, v_1]$ pre-broken, giving factor $\frac{\alpha + 1}{m} q_L^{\mathrm{loc}}(M + 1; u_1)$.

For each $(\alpha, d, \beta)$, there are at most $L$ valid placements $u_1 \in [1, L - M]$ for a left-wall jump and at most $L$ placements $v_1 \in [M + 1, L]$ for a right-wall jump. Summing the two wall-jump bounds and multiplying by $2$ for $\alpha > \beta$ proves (6). $\square$

---

## 3. Exact Generating-Function Identities

To bound $f_k(\beta)$, $P_1(A, B)$, and $q_L^{\mathrm{loc}}(M + 1)$, we derive exact $m$-independent recurrences from the short-range transfer algebra of §6 of the proposer's note.

Take $m$ arbitrarily large so that no load cutoff triggers in the degrees considered. Write $u = x/m$, $v = y/m$, $S(x) = \sum_{j \ge 0} s_j (x/m)^j$, and $D_x = x \frac{d}{dx}$. Recall from §6 of the proposer's note (with $a = 0$, $h = 1 - 2/m$) that the surviving-interval series $A(x)$ and last-gap moment series $B(x) = \sum_{n \ge 0} B_n x^n$ (where $B_n = \sum_{i=0}^n i\, \mathrm{tail}_n(i)$) satisfy $A(x) = (1 - x)^{-1}$ and
$$
A(x) = S(x) + x\bigl(h S(x) - D_x S(x)/m\bigr) A(x) - (x/m) S(x) B(x),
$$
which rearranges to
$$
(1 - x) \frac{x}{m} B(x) S(x) = \left(1 - \frac{2x}{m}\right) S(x) - 1 - \frac{x}{m} D_x S(x). \tag{8}
$$
For any gap length $G \ge 0$, define the single-side holding series (counting either no survivor on that side, or a first survivor holding against an interior gap $G$ and an ordinary outer segment of length $n \ge 0$):
$$
T_x(G) := 1 + x \sum_{n \ge 0} \left(1 - \frac{2 + G + B_n}{m}\right) x^n = 1 + \frac{x}{1 - x}\left(1 - \frac{2 + G}{m}\right) - \frac{x}{m} B(x).
$$
Multiplying by $(1 - x) S(x)$ and substituting (8), the $O(1)$ and $-2x/m$ terms cancel identically, yielding the fundamental operator identity:
$$
(1 - x) S(x)\, T_x(G) = 1 + \frac{x}{m}\bigl(D_x S(x) - G\, S(x)\bigr). \tag{9}
$$

**Proposition 3.1 (Exact short-range recurrences).** *The integer counts $f_k(\beta)$, $P_1(A, B)$, and $g_M(n) := \sum_{a + b = n} P_M(a, b)$ satisfy:*
1. *For all $k \ge 1$ and $\beta \ge 1$ ($f_k(0) = 1$):*
   $$
   f_k(\beta) = s_\beta + \sum_{i + j = \beta - 1} (k + j - i)\, s_i\, f_k(j). \tag{10}
   $$
2. *For all $A, B \ge 0$ with $N := A + B + 1$ ($P_1(0, 0) = 1$):*
   $$
   P_1(A, B) = s_A s_B + \sum_{i=0}^{A-1} (N - 1 - 2i)\, s_i\, P_1(A - 1 - i, B) + \sum_{j=0}^{B-1} (N - 1 - 2j)\, s_j\, P_1(A, B - 1 - j)
   $$
   $$
   -\, \sum_{i=0}^{A-1} \sum_{j=0}^{B-1} (N - 2 - 2i - j)(N - 2 - i - 2j)\, s_i s_j\, P_1(A - 1 - i, B - 1 - j). \tag{11}
   $$
3. *For all $M \ge 1$ and $n \ge 1$ ($g_M(0) = 1$):*
   $$
   g_M(n) = \sum_{i+j=n} s_i s_j + 2 \sum_{k + i = n - 1} (M + k - i)\, s_i\, g_M(k) - \sum_{k + i + j = n - 2} (M + k - i)(M + k - j)\, s_i s_j\, g_M(k). \tag{12}
   $$

*Proof.*
(1) Conditioning on whether an interval of length $k + \beta$ (with leftmost $k$ sites pre-broken) fails completely or has a leftmost survivor at position $k + 1 + j$ ($0 \le j \le \beta - 1$) gives, in generating functions,
$$
\frac{1}{1 - x} = \sum_{j \ge 0} f_k(j) (x/m)^j\, T_x(k + j).
$$
Multiplying both sides by $(1 - x) S(x)$ and applying (9) yields
$$
S(x) = \sum_{j \ge 0} f_k(j) u^j \bigl[1 + u(D_x S(x) - (k + j) S(x))\bigr] \qquad (u = x/m).
$$
Extracting the coefficient of $u^\beta$ gives $s_\beta = f_k(\beta) + \sum_{i + j = \beta - 1} (i - k - j) s_i f_k(j)$, which is (10).

(2) Similarly, on an interval with $A$ sites left of a pre-broken block of length $M$ and $B$ sites right of it, conditioning on the survivor immediately left of the block (if any, leaving gap $a \le A$) and immediately right of the block (if any, leaving gap $b \le B$) gives
$$
\frac{1}{(1 - x)(1 - y)} = \sum_{a, b \ge 0} P_M(a, b) u^a v^b\, T_x(a + M + b)\, T_y(a + M + b).
$$
Multiplying by $(1 - x)(1 - y) S(x) S(y)$ and applying (9) in both $x$ and $y$ yields the factored bilinear identity
$$
S(x) S(y) = \sum_{a, b \ge 0} P_M(a, b) u^a v^b \bigl[1 + u(D_x S(x) - (a + M + b) S(x))\bigr]\bigl[1 + v(D_y S(y) - (a + M + b) S(y))\bigr]. \tag{13}
$$
Setting $M = 1$ and extracting $[u^A v^B]$ (writing $i = A - 1 - a$, $j = B - 1 - b$, so $a + B + 1 = N - 1 - i$, $A + b + 1 = N - 1 - j$, and $a + b + 1 = N - 2 - i - j$) gives (11).

(3) Setting $x = y = z$ ($u = v = z/m$) in (13), the coefficient $a + M + b = M + k$ depends only on $k = a + b$, so (13) closes into the single-variable identity
$$
S(z)^2 = \sum_{k \ge 0} g_M(k) u^k \bigl[1 + u(D_z S(z) - (M + k) S(z))\bigr]^2.
$$
Expanding the square and extracting $[u^n]$ yields (12). $\square$

---

## 4. Lemma A: Exponential Suppression of One-Sided Growth

Set $F_k(\beta) := \frac{(k + \beta + 1)!}{(k + 1)!}$ for $k \ge 1, \beta \ge 0$.

**Lemma A.** *There exists an absolute constant $C_1 > 0$ such that for all integers $k \ge 1$ and $\beta \ge 0$,*
$$
f_k(\beta) \;\le\; C_1 \bigl(F_k(\beta) + s_\beta\bigr). \tag{14}
$$

*Proof.* Recall from (2) that $q_n = s_n / n! \asymp e^{2\sqrt{n}} n^{3/4}$ and $v_n = s_n / (n s_{n-1}) = 1 + n^{-1/2} + \frac{5}{4n} + O(n^{-3/2})$. In (10), every term with $i > k + j$ is nonpositive. We retain the single nonpositive term $j = 0, i = \beta - 1$ (when $\beta > k + 1$) and drop all other terms with $i > k + j$:
$$
f_k(\beta) \;\le\; \bigl(s_\beta + (k - \beta + 1) s_{\beta - 1}\mathbf{1}_{\beta > k + 1}\bigr) + \sum_{\substack{i + j = \beta - 1 \\ i \le k + j}} (k + j - i)\, s_i\, f_k(j). \tag{15}
$$
Note the cancellation of the leading term when $\beta \ge 4 k^2$:
$$
s_\beta - (\beta - 1 - k) s_{\beta - 1} = s_\beta \left(1 - \frac{\beta - 1 - k}{\beta v_\beta}\right) = s_\beta \left(\frac{1}{\sqrt{\beta}} + \frac{k + O(1)}{\beta}\right) \le \frac{2}{\sqrt{\beta}}\, s_\beta \tag{16}
$$
for all sufficiently large $\beta \ge \max(4 k^2, \beta_*)$. Also, for any $B_0 > 0$ and $\beta \ge \max(4 k^2, \beta_*)$, the $s_j$-sum satisfies
$$
\sum_{\substack{i + j = \beta - 1 \\ i \le k + j}} (k + j - i)\, s_i\, s_j = (k + \beta - 1) s_{\beta - 1} + 2(k + \beta - 3) s_{\beta - 2} + \sum_{2 \le i \le (\beta + k - 1)/2} (k + \beta - 1 - 2i) s_i s_{\beta - 1 - i}.
$$
Since $\beta \ge 4 k^2$ gives $k / \beta \le \frac{1}{2\sqrt{\beta}}$, the $i = 0$ term is $\frac{k + \beta - 1}{\beta v_\beta} s_\beta \le (1 - \frac{1}{3\sqrt{\beta}}) s_\beta$; the $i = 1$ term is $O(\beta^{-1}) s_\beta$; and for $i \ge 2$ we have $\frac{(k+\beta-1) s_i s_{\beta-1-i}}{s_\beta} \le C \frac{q_i}{\binom{\beta-1}{i}} \le C \beta^{-2}$ (the same central-binomial estimate as §7 of the proposer's note, since $q_i \le (9/4)^i$). Hence, for all $\beta \ge \max(4 k^2, \beta_*)$,
$$
\sum_{\substack{i + j = \beta - 1 \\ i \le k + j}} (k + j - i)\, s_i\, s_j \;\le\; \left(1 - \frac{1}{4\sqrt{\beta}}\right) s_\beta. \tag{17}
$$

We first establish (14) for all $k \ge k_0$ (choosing $k_0 \ge 20$ sufficiently large so that $4 k_0^2 \ge \beta_*$ and the finite-error bounds below hold). Define the majorant
$$
U_k(\beta) := A_0 \left(1 - \frac{C_0}{k + \beta + 1}\right) F_k(\beta) + B_0\, s_\beta\, \mathbf{1}_{\beta \ge 4 k^2},
$$
with $C_0 := 10$, $A_0 := 10$, and $B_0 := 20$. We prove $f_k(\beta) \le U_k(\beta)$ by strong induction on $\beta \ge 0$.
- **Base case $\beta = 0$:** $f_k(0) = 1 \le A_0(1 - C_0/(k+1)) = U_k(0)$ since $k \ge 20$.
- **Factorial-part contraction ($\beta \ge 1$):** Set $W_k(j) := A_0(1 - \frac{C_0}{k+j+1}) F_k(j)$. We bound
  $$
  \mathcal{S}_F(\beta) := \sum_{\substack{i + j = \beta - 1 \\ i \le k + j}} (k + j - i)\, s_i\, W_k(j)
  $$
  relative to $W_k(\beta)$. Note that for $j = \beta - 1$ ($i = 0$):
  $$
  \frac{1 - C_0/(k+\beta)}{1 - C_0/(k+\beta+1)} = 1 - \frac{C_0}{(k+\beta)(k+\beta+1 - C_0)} \le 1 - \frac{C_0}{(k+\beta+1)^2}.
  $$
  - For $\beta = 1$: only $i = 0, j = 0$ occurs, giving $k W_k(0) = A_0 k (1 - \frac{C_0}{k+1}) \le W_k(1) - A_0 \le W_k(1) - s_1$ (since $s_1 = 2 < A_0 = 10$).
  - For $\beta \ge 2$: the $i = 0$ and $i = 1$ terms together satisfy
    $$
    \frac{(k + \beta - 1) W_k(\beta - 1) + 2(k + \beta - 3) W_k(\beta - 2)}{W_k(\beta)}
    \le \frac{k + \beta - 1}{k + \beta + 1}\left(1 - \frac{C_0}{(k + \beta + 1)^2}\right) + \frac{2(k + \beta - 3)}{(k + \beta + 1)(k + \beta)}
    $$
    $$
    = 1 - \frac{6}{(k+\beta)(k+\beta+1)} - \frac{C_0 (k+\beta-1)}{(k+\beta+1)^3} \le 1 - \frac{6 + C_0 - O(k^{-1})}{(k + \beta + 1)^2}.
    $$
    For $i \ge 2$ (and $i \le (\beta + k - 1)/2$), since $W_k(\beta - 1 - i) / W_k(\beta) \le \frac{(k + \beta - i)!}{(k + \beta + 1)!}$, each summand satisfies
    $$
    \frac{(k + \beta - 1 - 2i)\, s_i\, W_k(\beta - 1 - i)}{W_k(\beta)} \;\le\; \frac{(k + \beta - 1)\, i!\, q_i\, (k + \beta - i)!}{(k + \beta + 1)!} \;\le\; \frac{q_i}{\binom{k + \beta}{i}}.
    $$
    At $i = 2$, $\frac{q_2}{\binom{k+\beta}{2}} = \frac{8}{(k+\beta)(k+\beta-1)}$. For $3 \le i \le (k+\beta)/2$, $q_i \le (9/4)^i$ and consecutive ratios of $(9/4)^i / \binom{k+\beta}{i}$ are convex, so the sum over $i \ge 3$ is $O((k+\beta)^{-3})$. Thus for all $k \ge k_0$ and $\beta \ge 2$ (with $C_0 = 10$, so $6 + C_0 - 8 = 8 > 0$),
    $$
    \mathcal{S}_F(\beta) \;\le\; \left(1 - \frac{7}{(k + \beta + 1)^2}\right) W_k(\beta). \tag{18}
    $$
- **Case $2 \le \beta < 4 k^2$:** Here $U_k(j) = W_k(j)$ for all $j \le \beta$. By (18), we only need $s_\beta \le \frac{7}{(k+\beta+1)^2} W_k(\beta)$. At $\beta = 2$, $s_2 = 8$ while $\frac{7}{(k+3)^2} W_k(2) \ge 35 > 8$. For $3 \le \beta < 4 k^2$, $\frac{s_\beta}{F_k(\beta)} = \frac{q_\beta}{\binom{k + \beta + 1}{\beta}}$. For $3\le\beta\le k$ the tail estimate of Step 3 of Lemma B with $n=k+\beta+1$ bounds $q_\beta/\binom n\beta$ by $O(n^{-3})$. For $k<\beta\le100k$ use $\binom{k+\beta+1}k\ge2^k$ and (2). For $100k<\beta<4k^2$ use $\binom{k+\beta+1}k\ge101^k$ and $q_\beta=O(k^{3/2}e^{4k})$. These prove the required comparison for large $k$.
- **Case $\beta \ge 4 k^2$:** Substituting $U_k(j) = W_k(j) + B_0 s_j \mathbf{1}_{j \ge 4k^2}$ into (15) and combining (16), (17), and (18),
  $$
  f_k(\beta) \le \frac{2}{\sqrt{\beta}}\, s_\beta + W_k(\beta) + B_0 \left(1 - \frac{1}{4\sqrt{\beta}}\right) s_\beta = W_k(\beta) + B_0 \left(1 - \frac{1/4 - 2/B_0}{\sqrt{\beta}}\right) s_\beta \le U_k(\beta),
  $$
  since $B_0 = 20$ gives $1/4 - 2/B_0 = 3/20 > 0$.

Finally, for each of the finitely many $k \in \{1, \dots, k_0 - 1\}$, set $b_0(k) := \max(4 k^2, \beta_*)$. Choose $B_k \ge 20$ large enough that $f_k(\beta) \le B_k s_\beta$ for all $0 \le \beta < b_0(k)$. Then for all $\beta \ge b_0(k)$, (15)–(17) immediately yield $f_k(\beta) \le (\frac{2}{\sqrt{\beta}} + B_k(1 - \frac{1}{4\sqrt{\beta}})) s_\beta \le B_k s_\beta$. Setting $C_1 := \max(A_0, B_0, B_1, \dots, B_{k_0 - 1})$ proves (14) for all $k \ge 1, \beta \ge 0$. $\square$

---

## 5. Lemma B: Rational Super-Solution Bound for $P_1(A, B)$

Define the normalized single-site rank-1 profile $\rho(A, B) := P_1(A, B) / s_{A + B + 1}$ for $A, B \ge 0$ (symmetric: $\rho(A, B) = \rho(B, A)$), and define the explicit rational barrier function
$$
\Psi(A, B) := \frac{1}{N} + 10 \frac{((A + 1)(B + 1))^2}{N^4}, \qquad N := A + B + 1. \tag{19}
$$

**Lemma B.** *There exists an absolute constant $C_2 > 0$ such that for all integers $A, B \ge 0$,*
$$
\rho(A, B) = \frac{P_1(A, B)}{s_{A + B + 1}} \;\le\; C_2\, \Psi(A, B). \tag{20}
$$

*Proof.* For $N \ge 2$ and $0 \le i \le \lfloor (N - 2)/2 \rfloor$, define the strictly positive weights
$$
c(N, i) := (N - 1 - 2i)\, \frac{s_i s_{N - 1 - i}}{s_N} > 0,
$$
and for any function $\phi : \mathbb{Z}_{\ge 0}^2 \to \mathbb{R}$, define the 1D difference operators (with $N = A + B + 1$)
$$
(\mathcal{M}_A \phi)(A, B) := \phi(A, B) - \sum_{i = 0}^{\min(A - 1,\; \lfloor (N - 2)/2 \rfloor)} c(N, i)\, \phi(A - 1 - i, B),
$$
$$
(\mathcal{M}_B \phi)(A, B) := \phi(A, B) - \sum_{j = 0}^{\min(B - 1,\; \lfloor (N - 2)/2 \rfloor)} c(N, j)\, \phi(A, B - 1 - j).
$$
Notice that if $(\mathcal{M}_A \psi)(A, B) \ge 0$ and $\psi(a, B) \ge 0$ for all $0 \le a < A$, then $\psi(A, B) \ge 0$ immediately because all $c(N, i) > 0$; similarly for $\mathcal{M}_B$.

**Step 1 (Boundary bounds at $A \in \{0, 1\}$ and $B \in \{0, 1\}$).**
- At $A = 0$: $P_1(0, B) = f_1(B)$. By Lemma A, $f_1(B) \le C_1((B + 2)!/2 + s_B) = O(s_B)$ (since $q_B \asymp e^{2\sqrt{B}} B^{3/4} \gg B^2$), so $\rho(0, B) = f_1(B)/s_{B+1} = O((B + 1)^{-1})$. Furthermore, dividing (10) at $k = 1$ by $s_{B+1}$, moving the terms $0 \le j \le \lfloor (B - 1)/2 \rfloor$ to the left-hand side, retaining the single nonpositive term $j = B - 1$ (coefficient $-(B - 2) s_{B - 1}$), and dropping all other nonpositive terms yields
  $$
  (\mathcal{M}_B \rho)(0, B) \;\le\; \frac{s_B - (B - 2) s_{B - 1}}{s_{B + 1}} = \frac{1}{(B + 1) v_{B + 1}}\left(1 - \frac{B - 2}{B v_B}\right) = O(B^{-3/2}). \tag{21}
  $$
- At $A = 1$: First, we bound $P_1(1, B)$ directly by splitting on the rank $\omega_1$ of site $1$ (to the left of pre-broken site $2$ in $[1, B + 2]$):
  - If $\omega_1 \le 3$, sites $\{1, 2\}$ break immediately, leaving one-sided failure of $[3, B + 2]$: weight at most $3 f_2(B)$.
  - If $\omega_1 \ge 4$, hold site $1$ intact and run all other deletions on $[2, B + 2]$ (with site $2$ pre-broken) to obtain its leftmost survivor $y \in \{3, \dots, B + 3\}$. If $y = B + 3$, then $[2, B + 2]$ fails (weight $f_1(B)$) and $\omega_1 \le B + 3$. If $3 \le y \le B + 2$ (gap $r = y - 2 \in [1, B]$), then $[2, y - 1]$ fails with site $2$ pre-broken (weight $f_1(r - 1)$), $\omega_1 \le r + 2$, site $y$ must break strictly upon adding $+1$ to its left gap from site $1$ (leaving exactly $1$ admissible rank for $\omega_y$ given $[y + 1, B + 2]$), and $[y + 1, B + 2]$ fails one-sidedly from $[1, y]$ pre-broken (weight $f_{r + 2}(B - r)$).
  Thus
  $$
  P_1(1, B) \;\le\; 3 f_2(B) + (B + 3) f_1(B) + \sum_{r=1}^{B} (r + 2)\, f_1(r - 1)\, f_{r + 2}(B - r).
  $$
  Applying Lemma A gives $3 f_2(B) = O(s_B)$, $(B + 3) f_1(B) = O(B s_B) = O(s_{B+2}/(B+2))$, and
  $$
  \sum_{r=1}^{B} (r + 2) f_1(r - 1) f_{r + 2}(B - r) \le C \sum_{r=1}^{B} (r + 2) s_{r - 1} \left(\frac{(B + 3)!}{(r + 3)!} + s_{B - r}\right) = O\!\left(\frac{s_{B + 2}}{(B + 2)^{3/2}}\right),
  $$
  whence $\rho(1, B) = P_1(1, B) / s_{B + 2} = O((B + 2)^{-1})$.

  Second, setting $A = 1$ ($N = B + 2$) in (11), dividing by $s_{B + 2}$, and moving the positive half $0 \le j \le \lfloor B/2 \rfloor$ of the $P_1(1, \cdot)$ sum to the left-hand side (dropping the negative tail $j > B/2$) gives
  $$
  (\mathcal{M}_B \rho)(1, B) \;\le\; \frac{2 s_B + (B + 1) f_1(B) - \sum_{j=0}^{B-1} (B - j)(B - 2j) s_j f_1(B - 1 - j)}{s_{B + 2}}.
  $$
  Drop terms with $1\le j\le B/2$ from the negative sum and keep $-B^2 f_1(B-1)$ at $j=0$. The positive tail is at most $C B\sum_{r\le B/2}(r+1)s_{B-1-r}s_r=O(s_B)$ by the tail estimate below. From (10) and (21), $f_1(B)-Bf_1(B-1)\le O(s_B/\sqrt B)$, since the remaining positive terms have $j\ge1$ in the shift index and total $O(Bs_{B-1}/B)$. Hence $(B+1)f_1(B)-B^2 f_1(B-1)\le O(\sqrt B\,s_B)$. This gives the one-sided bound
  $$
  (\mathcal{M}_B \rho)(1, B) \le C B^{-3/2}. \tag{22}
  $$
- Meanwhile, using $c(N, 0) = 1 - t - \frac{5}{4} t^2 + O(t^3)$, $c(N, 1) = 2 t^2 + O(t^3)$, and $\sum_{i \ge 2} c(N, i) = O(t^4)$ (where $t := N^{-1/2}$), direct expansion gives $(\mathcal{M}_B \Psi)(A, B) = (1 + O(B^{-1/2})) B^{-3/2}$ for $A \in \{0, 1\}$, so $(\mathcal{M}_B \Psi)(A, B) \ge \frac{1}{2} B^{-3/2}$ for all $B \ge B_0$ ($A \in \{0, 1\}$).

**Step 2 (Exact interior inequality for $\mathcal{M}_A \mathcal{M}_B \rho$).**
For $2 \le A \le B$ ($N = A + B + 1$), expanding $\mathcal{M}_A(\mathcal{M}_B \rho)(A, B)$ and comparing term-by-term with (11) divided by $s_N$, all single-sum terms with $i \le (N-2)/2$ and $j \le (N-2)/2$ cancel identically, while the remaining single-sum terms ($i \ge (N-1)/2$ or $j \ge (N-1)/2$) have nonpositive coefficients $(N - 1 - 2i) \le 0$ and $(N - 1 - 2j) \le 0$. Dropping all nonpositive terms gives
$$
(\mathcal{M}_A \mathcal{M}_B \rho)(A, B) \;\le\; \frac{s_A s_B}{s_N} + \sum_{i = 0}^{A - 1} \sum_{j = 0}^{B - 1} D_+(N, i, j)\, \frac{s_i s_j s_{N - 2 - i - j}}{s_N}\, \rho(A - 1 - i, B - 1 - j), \tag{23}
$$
where $D_+(N, i, j) := \max(0, D(N, i, j))$ with
$$
D(N, i, j) := (N - 1 - 2i)(N - 2 - i - 2j)\mathbf{1}_{2i \le N - 2,\; 2j \le N - 3 - i} - (N - 2 - 2i - j)(N - 2 - i - 2j).
$$
In the principal region $2i \le N - 2, 2j \le N - 3 - i$, this simplifies to $D(N, i, j) = (1 + j)(N - 2 - i - 2j) > 0$.

**Step 3 (A tilted barrier and uniform comparison).**
Use the auxiliary function
$$
 F(A,B)=u_N\Psi(A,B),\qquad u_N=1-\tfrac12 N^{-1/4},\qquad
 x=(A+1)(B+1)/N^2 .
$$
Thus $\Psi/2\le F\le\Psi$. Let $H$ denote $\mathcal M_A\mathcal M_B$ minus the entire double sum operator with $D_+$ on the right of (23). We prove $HF\ge s_A s_B/s_N$ for large $N$, uniformly on $2\le A\le B$. The varying inner degree is essential. We compute with the *combined* operator to keep the cancellation exact.

Here are tail estimates used below. For fixed $r,b\ge0$ and $0<\eta<1$,
$$
 \sum_{r\le k\le(1-\eta)n}(k+1)^b\frac{s_k s_{n-k}}{s_n}=O(n^{-r}).
$$
Indeed the ratio is at most $q_k/\binom nk$ by (2). Up to $\sqrt n$ use $\binom nk\ge(n/k)^k$ and $q_k\le C^k$, separating the finitely many $k\le2r+4$ first. Above $\sqrt n$, $\binom nk\ge(1-\eta)^{-k}$ dominates every polynomial times $q_k$ by (2). In particular $\sum_{i+j=k}s_i s_j=O(s_k)$ by symmetry. These bounds imply $s_A s_B/s_N=O(N^{-3})$.

Write $r_j=s_{N-j}/s_N$, and let $T_A,T_B$ decrease the indicated coordinate by one. In the principal region of (23) the double coefficient in $H$ is exactly $(N-2-2i-j)(N-2-i-2j)s_i s_j r_{2+i+j}$. Retain single shifts with $i$ or $j$ at most one and double shifts with $i+j\le1$. This gives
$$
\begin{aligned}
 H_0={}& I-(N-1)r_1(T_A+T_B)-2(N-3)r_2(T_A^2+T_B^2)\\
 &+(N-2)^2r_2T_AT_B
 +2(N-3)(N-4)r_3(T_A^2T_B+T_AT_B^2).
\end{aligned}\tag{24}
$$
The omitted singles and principal doubles total $O(N^{-2}F)$ in absolute value on $F$. Indeed the shifted degree is at least $N/5$ for large N (in the double case $i+j\le3N/4$), so shifted $F$ is at most a constant times its current value. Apply the tail bound with $r=2$ to $N-1$ or $N-2$, grouping doubles by $i+j$. The factors $Nr_1$ and $N^2r_2$ are bounded.

Outside that region $i\le A-1$ still gives $2i\le N-2$, so $j\ge(N-2-i)/2$. Put $k=N-2-j\ge A\ge2$. Then $k\le 3N/4$ and $D_+\le C N(k+1)$ because $i\le k$ and $N-2-2i-j=k-2i$. Shifted $F$ is bounded absolutely. Summing first in $i$ with $\sum_{i\le k}s_i s_{k-i}=O(s_k)$, then in $k$, bounds this contribution by $O(N r_2 N^{-2})=O(N^{-3})$. In particular the endpoint near $j=N$ needs only a polynomial estimate.

By (1) and the same tail estimate,
$$
 1=2Nr_1-(N-2)^2r_2-2(N-4)^2r_3+O(N^{-2}).
$$
Consequently $H_0 1=2r_1-4Nr_2+2N^2r_3+O(N^{-2})=O(N^{-2})$, since $r_j=N^{-j}(1-jN^{-1/2}+O(N^{-1}))$ for fixed $j$. In particular no positive multiple of $N^{-3/2}$ survives on constants.

Set $\delta_i=I-T_i$ for $i=A,B$. The coefficients of $\delta_A,\delta_B$ in (24) are both $(N-1)r_1-(N-2)^2r_2+O(N^{-1})=N^{-1/2}+O(N^{-1})$. The mixed second difference has bounded coefficient and terms with a squared difference have coefficients $O(N^{-1})$. On our stencil
$$
 |\delta_i F|=O(x/N),\quad |\delta_A\delta_B F|=O(x/N^2),\quad
 |\delta_i^2 F|=O(N^{-2}).
$$
For example, differentiate the smooth formula on the shift rectangles. There $x=O(x(A,B))$, $\partial_i x=O(1/N)$, $\partial_{AB}x=O(1/N^2)$ and $(\partial_A x)(\partial_B x)=O(x/N^2)$ by retaining the two numerator factors. Also $x\ge 3(N-2)/N^2$ at the original point. Mixed differences with a further shift obey the same bound by subtraction. Hence
$$
 HF=N^{-1/2}(\delta_A+\delta_B)F+O(x/N^2).\tag{25}
$$
To bound the sum of first differences put $a=A+1,b=B+1$. Exactly,
$$
(\delta_A+\delta_B)x^2=2x^2-\frac{2a^2b^2-2ab(a+b)+a^2+b^2}{(N-1)^4}
=\frac{2x(1-4x)}N-\frac1{N^2}+O(x/N^2).
$$
Here $a+b=N+1$. Thus
$$
(\delta_A+\delta_B)F
=u_{N-1}\left[\frac{20x(1-4x)}N-\frac{12}{N^2}+O(x/N^2)\right]
+2(u_N-u_{N-1})\Psi.\tag{26}
$$
For $x\le1/8$ the bracket is at least $4x/N$ for all sufficiently large $N$ by the lower bound on $x$. For $x\ge1/8$ it is bounded below by $-C/N^2$ since $x\le(N+1)^2/(4N^2)$. In this latter region $\Psi\ge10/64$ and $u_N-u_{N-1}\ge N^{-5/4}/8$. Thus $HF$ is bounded below by a positive constant times $xN^{-3/2}$ in the first region and $N^{-7/4}$ in the second. Both dominate $O(N^{-3})$. This proves the needed comparison with the modified barrier for any $C_2\ge1$,
$$
 \mathcal M_A\mathcal M_B F
 \ge \frac{s_A s_B}{C_2s_N}
 +\sum_{i=0}^{A-1}\sum_{j=0}^{B-1}D_+(N,i,j)s_i s_j r_{2+i+j}F(A-1-i,B-1-j).
 \tag{27}
$$

For initializing Step 4 we need $\mathcal M_B F>0$ uniformly even for the finitely many intermediate starting levels. For $A\le B$, the shifts with $j=0,1$ change $F$ by $O(F/N)$ since $B+1\ge N/2$. The other weighted shifts total $O(F/N^2)$ by the tail estimate. Thus $(\mathcal M_B F)(A,B)=(N^{-1/2}+O(N^{-1}))F(A,B)$ uniformly for $B$ large. Enlarge $B_0$ accordingly. On $A=0,1$ this is asymptotic to $B^{-3/2}$.

**Step 4 (Closing the 2D positivity induction).**
Choose $N_0 \ge 2 B_0 + 4$ large enough that Step 1 ($B \ge B_0$) and (27) ($N \ge N_0$) hold. Choose $C_2 \ge 1$ large enough that:
1. $\Delta(a, b) := C_2 F(a, b) - \rho(a, b) \ge 0$ for all $a + b + 1 < N_0$ and for all boundary pairs with $\min(a, b) \in \{0, 1\}$;
2. $(\mathcal{M}_B \Delta)(a, b) \ge 0$ for all $a \in \{0, 1\}, b \ge B_0$, and for all $2 \le a \le b$ with $a + b + 1 < N_0$ and $b \ge B_0$.

We prove by strong induction on $N \ge N_0$ that: (I) $(\mathcal{M}_B \Delta)(A, B) \ge 0$ for all $2 \le A \le B$ with $A + B + 1 = N$, and (II) $\Delta(A, B) \ge 0$ for all $A, B \ge 0$ with $A + B + 1 = N$.

At level $N \ge N_0$, fix $2 \le A \le B$ with $A + B + 1 = N$ (so $B \ge (N-1)/2 > B_0$). Since every point $(A - 1 - i, B - 1 - j)$ in (23) has total degree $N - 2 - i - j < N$, the induction hypothesis gives $\rho(A - 1 - i, B - 1 - j) \le C_2 F(A - 1 - i, B - 1 - j)$. Combining (23) and (27) yields
$$
\bigl(\mathcal{M}_A (\mathcal{M}_B \Delta)\bigr)(A, B) \;\ge\; 0.
$$
Unwrapping $\mathcal{M}_A$, every term $(\mathcal{M}_B \Delta)(A - 1 - i, B)$ has $0 \le A - 1 - i < A \le B$, $B > B_0$, and total degree $< N$, hence is $\ge 0$ by the induction hypothesis (or boundary condition $A - 1 - i \in \{0, 1\}$). Because all $c(N, i) > 0$, it follows that $(\mathcal{M}_B \Delta)(A, B) \ge 0$, proving (I). Unwrapping $\mathcal{M}_B$, every term $\Delta(A, B - 1 - j)$ has total degree $< N$, hence is $\ge 0$ by the induction hypothesis, giving $\Delta(A, B) \ge 0$. By symmetry $\Delta(B, A) = \Delta(A, B)$ and the boundary bounds for $\min(A, B) \in \{0, 1\}$, (II) follows for all $A + B + 1 = N$. Using $F\le\Psi$ yields (20). $\square$

---

## 6. Lemma C: Exterior Growth Bound via Exact $g_M(n)$ Riccati Analysis

**Lemma C1 (Bounds on $g_M(n)$).** *There exist absolute constants $C_3 > 0$ and $c_0 > 0$ such that for all integers $M \ge 2$ and $n \ge 0$,*
$$
c_0 \frac{s_{M + n}}{s_M} \;\le\; g_M(n) \;\le\; C_3 \sqrt{M}\, \frac{s_{M + n}}{s_M}, \tag{28}
$$
*and whenever $n \ge \sqrt{M}$,*
$$
0 \;\le\; g_M(n) - (M + n + 1)\, g_M(n - 1) \;\le\; C_3 \sqrt{\frac{M}{M + n}}\, \frac{s_{M + n}}{s_M}. \tag{29}
$$

*Proof.* Set $N := M + n$ and $w_N := \frac{g_M(n)}{N g_M(n - 1)}$ for $n \ge 1$. Appending one fiber of rank $\le N + 1$ to the right of any configuration counted by $g_M(n - 1)$ always yields a configuration counted by $g_M(n)$ (with the same pre-broken block placement), so $g_M(n) \ge (N + 1) g_M(n - 1)$, i.e., $w_N \ge 1 + 1/N > 1$ for all $M \ge 1, n \ge 1$ (this also establishes the left inequality of (29)).

At $n=1$, (12) gives $w_{M+1}=2+2/(M+1)$. For $n\ge3$, retain the single terms with $i=0,1$ and the double terms with $i+j=0,1$ in (12) and divide by $N g_M(n-1)$. This gives, with $y=w_{N-1}, z=w_{N-2}$,
$$
 w_N=R_N(y,z)+O(N^{-2}),\quad
 R_N(y,z)=2-\frac2N-\frac{(N-2)^2-4(N-3)}{N(N-1)y}
 -\frac{4(N-3)(N-4)}{N(N-1)(N-2)yz}.\tag{30}
$$
We justify the uniform remainder first under the induction hypothesis $g_M(n-1)\ge c\,s_{N-1}/s_M$ with fixed $c>0$. The source divided by $N g_M(n-1)$ is at most $C s_n s_M/(c s_N)=O_c(N^{-2})$ by the convolution bound of Step 3, since $M,n\ge2$. For the other terms, when the shift $i$ (single) or $i+j$ (double) is at most half of $N-1$ or $N-2$, use $w_j\ge1$ to bound ratios of $g_M$ by the factorial ratios. This gives an absolute bound
$$
 C\sum_{2\le b\le m'/2} q_b/\binom{m'}b=O(N^{-2}),\qquad m'=N-1\ \text{or}\ N-2,
$$
using $\sum_{i+j=b}s_i s_j=O(s_b)$ and the proof of the tail estimate. For the opposite end we also need an upper estimate of $g_M(k)$ at earlier levels. Inductively suppose $g_M(k)\le C_*\sqrt M\,s_{M+k}/s_M$ for $0\le k<n$. This yields
$$
 O(C_*/c)\sqrt M\sum_{M\le b\le m'/2}\frac{s_b s_{m'-b}}{s_{m'}}=O(C_*/c)N^{-2}
$$
by $M\le b$ and the polynomial-weight tail bound. Here $b=M+k$ and we used only $O(N),O(N^2)$ for the linear and quadratic coefficients before division. The constant $C_*$ in this paragraph denotes a comparison constant unrelated to (2).

Furthermore $v_N=R_N(v_{N-1},v_{N-2})+O(N^{-2})$ by the calculation of $H_0 1$ following (24), multiplying by $v_N$. For $y,z\ge1$ the map $R_N$ is increasing in both arguments at large N. Its $z$ derivative is $O(1/N)$. Its $y$ derivative is at most $(1+C/N)/y^2$. More precisely the difference of the leading $-1/y$ terms when increasing $v=v_{N-1}$ by $a\ge0$ is $a/[v(v+a)]$.

For large $M$ fix $c=1/2$ and a sufficiently large absolute $C_*$ as specified below. Write $d_n=w_{M+n}-v_{M+n}$ and $J=\lfloor\sqrt M\rfloor$. Use the comparison
$$
 -K N^{-3/2}\le d_n\le b_n+K N^{-3/2},\qquad
 b_n=\begin{cases}1/n&n\le J,\\
 J^{-1}\exp[-(\sqrt N-\sqrt{M+J})/2]&n>J .
 \end{cases}\tag{31}
$$
For $n=1,2$, direct substitution in (12) gives $w_{M+n}=1+1/n+O(M^{-1})$, proving both bounds by (2). Assume (31) at previous levels. For the lower bound use monotonicity at both lower endpoints. The $y$ derivative there is at most $1-3/(2\sqrt N)$ for large $M$ and the first derivative with respect to $z$ is bounded by $C/N$. The slack is therefore at least $K/(2N^2)$ before the remainder, sufficient by choosing $K$ large. For the upper bound the two $K$ terms cost the same or less. The extra increments $b_{n-1},b_{n-2}$ cost at most
$$
 \frac{b_{n-1}}{v(v+b_{n-1})}+O(b_{n-1}/N)
$$
since $b_{n-2}\le 2 b_{n-1}$. Up to $J$ the displayed fraction equals $1/[v^2(n-1)+v]\le(1-1/(2\sqrt N))/n$ by (2). After $J$ it is at most $b_{n-1}/v^2$, while $b_n/b_{n-1}=1-1/(4\sqrt N)+O(1/N)$. This closes (31).

There is no circular choice of constants. Multiplying $w_{M+k}/v_{M+k}$ over $k$ gives a lower bound $\prod_{k\ge1}(1-K(M+k)^{-3/2})\ge1/2$ for $M$ sufficiently large depending on $K$. The upper product is at most
$$
 (J+1)\exp\left(\sum_{k>J}b_k+2K/\sqrt M\right)
$$
because $\prod_{k=1}^J(1+1/k)=J+1$. The sum is bounded by an absolute constant by integrating in $\sqrt{M+k}-\sqrt{M+J}$. Take $C_*$ to cover this product divided by $\sqrt M$ assuming $2K/\sqrt M\le1$, then choose $K$ to dominate the remainder, then choose the lower cutoff for $M$. This propagates both hypotheses used in (30) from the initial ratio one.

For each remaining fixed $M$, a direct counting bound removes the need for any upper induction hypothesis in (30). In any successful word of length $N$, the first run to reach length $M$ during one-site deletions has length at most $2M-1$. All its ranks are at most $2M$. Pre-break a block of $M$ sites inside it. Forgetting these ranks and retaining the block location gives
$$
 s_N/(2M)^M\le g_M(n)\le (n+1)s_N .
$$
For the upper bound insert rank one in the pre-broken block at each fixed location. In the opposite-end tail above, replace the factor $O(C_*/c)\sqrt M$ inside the sum by $O_M(b+1)$ using these inequalities at $k$ and $n-1$. This proves (30) with fixed-$M$ constants. Put $e_N=(w_N-v_N)_+$. Monotonicity and the derivative bounds now give
$$
 e_N\le (1-N^{-1/2})\max(e_{N-1},e_{N-2})+O_M(N^{-2}).
$$
Indeed for the upper comparison both arguments can be raised to at least their $v$ values. By induction $e_N\le K_M N^{-3/2}$, choosing the starting index large enough that $(1-N^{-1/2})(N-2)^{-3/2}\le N^{-3/2}-1/(2N^2)$, then $K_M$ to cover the two initial values and the remainder. This summable upper error gives (28) by multiplication, absorbing finitely many constants.

For $n\ge\sqrt M$, (31) gives $b_n=O(N^{-1/2})$ (split at $N=4M$), so in all cases $1\le w_N\le1+O(N^{-1/2})$. Thus (29) follows by multiplying $1-(N+1)/(N w_N)$ by (28). $\square$

**Lemma C2 (Uniform bound on local exterior growth).** *There exists an absolute constant $C_4 > 0$ such that for all sufficiently large $m$ and all $2 \le K \le g$,*
$$
\overline{q}_L^{\mathrm{loc}}(K) \;\le\; C_4 \sqrt{\frac{K}{m}}\, \frac{w_g}{w_K}. \tag{32}
$$

*Proof.* First consider $K \in [g - \lceil\sqrt{g}\rceil, g]$. Since $w_{n-1}/w_n = m/(n v_n) \le 1+O(1/g)$ for $g - \lceil\sqrt{g}\rceil \le n \le g$ (indeed $n v_n \ge (g - \sqrt{g} - 1)(1 + g^{-1/2}) = g - 1 - O(1)$, so $w_{K}/w_g = \prod_{n=K+1}^g \frac{m}{n v_n} \le \exp(O(1))$), we have $w_g / w_K \ge c > 0$ and $\sqrt{K/m} \ge 1/2$, so the trivial bound $\overline{q}_L^{\mathrm{loc}}(K) \le 1$ already implies (32).

Now assume $2 \le K < g - \lceil\sqrt{g}\rceil$. Fix any $u \in [0, L - K]$. Embed $[1, L]$ into a longer anchored interval $[1, 3L]$ by placing $I := [u + 1, u + K]$ at position $L + 1, \dots, L + K$ (adding $L - u$ fresh independent sites to the left and $L + u$ to the right, keeping no self-failing subinterval of length $\ge g + 1$ in $[1, L]$ or $[L + K + 1, 3L]$ — or equivalently, simply note that if the local event holds on $[1, L]$, then by running one-by-one deletions on $[1, L]$ starting from $I$ pre-broken until the first broken run reaches length $\ge g + 1$, that run MUST contain $I$ because neither $[1, u]$ nor $[u + K + 1, L]$ contains a self-failing subinterval of length $\ge g + 1$).

Look at the final deletion at some site $z \notin I$ that first produces a broken run of length $\ge g + 1$. Right before $z$ is deleted, the two broken runs adjacent to $z$ are a run $J_1 \supseteq I$ of length $\ell_1 \in [K, g]$ (failing with $I$ pre-broken) and a disjoint self-failing run $J_2$ of length $\ell_2 \in [0, g]$, with $\ell_1 + \ell_2 \ge g$. Split into two cases:
- **Case 1 ($\ell_2 \ge 1$):** For fixed $\ell_1 \in [K, g]$ and $\ell_2 \in [\max(1, g - \ell_1), g]$, summing over both sides of $J_1$ (factor $2$) and all $\ell_1 - K + 1$ placements of $I$ inside $J_1$ gives total probability at most
  $$
  2 \sum_{\ell_1 = K}^{g} g_K(\ell_1 - K) m^{-(\ell_1 - K)} \sum_{\ell_2 = \max(1, g - \ell_1)}^{g} w_{\ell_2}.
  $$
  By Lemma C1, $g_K(\ell_1 - K) m^{-(\ell_1 - K)} \le C_3 \sqrt{K}\, w_{\ell_1} / w_K$. By (3) (§9 Eq. (11) of the proposer's note), $\sum_{\ell_1 + \ell_2 \ge g,\, \ell_2 \ge 1} w_{\ell_1} w_{\ell_2} = O(w_g / m)$. Thus Case 1 contributes $O(\frac{\sqrt{K}}{m} \frac{w_g}{w_K}) \ll \sqrt{\frac{K}{m}} \frac{w_g}{w_K}$.
- **Case 2 ($\ell_2 = 0$, hence $\ell_1 = g$):** There exists a subinterval $J = [x, x + g - 1] \subseteq [1, L]$ of length $g$ containing $I$ that fails completely when $I$ is pre-broken. Embed $[1, L]$ inside $[1, 3L]$ with $I = [L + 1, L + K]$ (by monotonicity, adding independent sites outside $[1, L]$ can only increase the probability that some $J \subseteq [1, 3L]$ of length $g$ containing $I$ fails with $I$ pre-broken!). Let $J = [x, x + g - 1] \subseteq [1, 3L]$ be the **leftmost** such interval of length $g$ containing $I$. Since $L > g$, we always have $x \ge 2$. There are two subcases:
  - **Subcase 2a ($x + g - 1 = L + K$, i.e., $I$ lies at the right end of $J$):** This single placement has probability $f_K(g - K) m^{-(g - K)}$. By Lemma A, since $g - K \ge \sqrt{g}$,
    $$
    \frac{f_K(g - K) m^{-(g - K)}}{w_g / w_K} = \frac{s_K f_K(g - K)}{s_g} \le C_1 \left(\frac{s_K (g + 1)! / (K + 1)!}{s_g} + \frac{s_K s_{g - K}}{s_g}\right).
    $$
    The first ratio is $O\bigl((g/K)^{1/4} e^{-2(\sqrt{g} - \sqrt{K})}\bigr) \le O(\sqrt{K/g})$ (since $g - K \ge \sqrt{g}$ implies $\sqrt{g} - \sqrt{K} \ge \frac{1}{2}$ and if $K \ll g$ it decays as $e^{-\sqrt{g}}$), and the second ratio is $O\bigl(\binom{g}{K}^{-1} \dots\bigr) = O(g^{-1}) \ll \sqrt{K/g}$.
  - **Subcase 2b ($x + g - 1 > L + K$, so $I \subseteq [x, x + g - 2]$):** Because $J$ is leftmost, $J' := [x - 1, x + g - 2]$ (which also contains $I$) does NOT fail with $I$ pre-broken. Therefore either:
    (i) $[x, x + g - 2]$ fails with $I$ pre-broken AND $\omega_{x - 1} \ge m - 1$ (probability $\frac{2}{m}$ independently of $[x, x + g - 2]$), whose sum over all $a + b = g - K, b \ge 1$ is $\frac{2}{m} g_K(g - 1 - K) m^{-(g - 1 - K)} \le O(\frac{\sqrt{K}}{m} \frac{w_g}{w_K})$ by Lemma C1; or
    (ii) $[x, x + g - 1]$ fails with $I$ pre-broken while $[x, x + g - 2]$ does NOT fail with $I$ pre-broken. For fixed offsets $(a, b)$ ($a + b = g - K, b \ge 1$), the event "$[x, x+g-2]$ fails and $\omega_{x+g-1} \le g + 1$" is a subset of "$[x, x+g-1]$ fails", so the probability of (ii) at $(a, b)$ is at most $P_K(a, b) m^{-(g-K)} - \frac{g+1}{m} P_K(a, b - 1) m^{-(g-1-K)}$. Summing over all $a + b = g - K$ with $b \ge 1$ gives at most
    $$
    m^{-(g - K)} \bigl(g_K(g - K) - (g + 1) g_K(g - 1 - K)\bigr) \;\le\; C_3 \sqrt{\frac{K}{g}}\, \frac{s_g m^{-(g - K)}}{s_K} \;=\; C_3 \sqrt{\frac{K}{g}}\, \frac{w_g}{w_K}
    $$
    by (29) in Lemma C1 (applicable since $g - K \ge \sqrt{g} \ge \sqrt{K}$).

Combining Cases 1 and 2 proves (32). $\square$

---

## 7. Proof of Theorem 2: Evaluation of the Triple Sum

Substitute Lemma A (14), Lemma B (20), and Lemma C2 (32) into the Wall-Jump bound (6) (using $\overline{q}_L^{\mathrm{loc}}(M + 1) \le 1$ whenever $M + 1 > g$), and divide by $p_L = (1 + o(1)) L w_g / \sqrt{m}$ from (4). This gives
$$
\frac{1}{p_L} \sum_{1 \le i < j \le L} m^{-2} \Pr(E_{i, j}) \;\le\; C (\Sigma_{\le} + \Sigma_{>}), \tag{33}
$$
where
$$
\Sigma_{\le} := \sum_{\substack{d \ge 0,\; 0 \le \alpha \le \beta \\ M + 1 \le g}} \Psi(\alpha, d)\, (\alpha + \beta + 2)\, \sqrt{M + 1}\, \frac{s_\ell\, \bigl(F_{d + 1}(\beta) + s_\beta\bigr)}{s_{M + 1}},
$$
$$
\Sigma_{>} := \sum_{\substack{d \ge 0,\; 0 \le \alpha \le \beta \\ \ell \le g,\; r \le g,\; M \ge g}} \Psi(\alpha, d)\, (\alpha + \beta + 2)\, \sqrt{m}\, m^{-(M + 1 - g)}\, \frac{s_\ell\, \bigl(F_{d + 1}(\beta) + s_\beta\bigr)}{s_g}.
$$

**Bounding the overshoot separately.** For $M\ge g$ the denominator in $\Sigma_>$ is $s_g m^{M+1-g}$. Replacing it by the larger $s_{M+1}$ would give the wrong inequality. Instead put $h=g-\ell$. The constraints imply
$$
 0\le h\le\beta+1,\qquad h\ge\beta-\alpha,\qquad M+1=\ell+\beta+2 .
$$
In the factorial part, write the denominator divided by $s_\ell$ as
$$
 (q_g/q_\ell)\prod_{i=1}^{\beta+2}D_i,\qquad
 D_i=\begin{cases}\ell+i&i\le h,\\ m&i>h.\end{cases}
$$
The last two factors are at least $g$. The first $\beta$ face numerator factors $U_i=\ell-\alpha+1+i$. For $i\le h$ the ratio is $1-(\alpha-1)/(\ell+i)$. If $\alpha=0$ their product is at most $(g+1)/(\ell+1)$, which for $\ell\ge g/2$ is bounded and otherwise is absorbed by half of the exponential decay in $q_\ell/q_g\le C e^{-h/\sqrt g}$ from (2). For $i>h$, $U_i\le g+1-(\beta-i)$ by $r\le g$. Thus
$$
 (q_\ell/q_g)\prod_{i\le\beta}U_i/D_i
 \le C\exp\{-h/(2\sqrt g)-c\alpha\beta/g\}.
$$
Indeed for $h\ge\beta/2$ the first part of the product gives the second exponent up to an absolute factor since $\beta\le g$. For $h<\beta/2$ summing $(m-U_i)/m$ over the remaining factors gives at least $c\beta^2/g$. Since $h\ge\beta-\alpha$, $\alpha\le\beta$, the bound is also at most $C' e^{-c'\beta/\sqrt g}$ (split at $\alpha=\beta/2$). For $\ell\ge g/2$ we have $\Psi\le C(1/g+(\beta+1)^2/g^2)$ and there are at most $(\beta+2)^2$ choices of $h,\alpha$ per $\beta$. The resulting sum is
$$
 O\left(g^{-3/2}\sum_{\beta\ge0}(\beta+2)^3
 (g^{-1}+(\beta+1)^2g^{-2})e^{-c'\beta/\sqrt g}\right)=O(g^{-1/2}).
$$
If $\ell<g/2$ then $\beta\ge g/2-1$ and even $\Psi\le11$ suffices.

For the $s_\beta$ part put $k=\min(\ell,\beta)$ and $u=\max(\ell,\beta)$. Then $g-u\le k+1$ and $u\ge(g-1)/2$. By $v_j\ge1$ the denominator divided by $s_u$ is at least $(g/2)^{k+2}$. Thus the ratio including $s_k$ is at most $C g^{-2}q_k\sqrt{k+1}(2/e)^k$ by Stirling and $k\le g$. For fixed $k$ there are at most $2(k+2)^2$ choices, since $g-u\le k+1$ and $\alpha\le k$. The remaining prefactor is $O(g^{3/2})$. By (2) this also sums to $O(g^{-1/2})$.

We are left with $\Sigma_{\le}$. Bound it by $\Sigma^{(1)}+\Sigma^{(2)}$ by dropping $M+1\le g$, keeping denominator $s_{\ell+\beta+2}$ throughout and summing over $1\le\ell\le g$, $0\le\beta\le g$, $0\le\alpha\le\min(\beta,\ell-1)$ with $d=\ell-1-\alpha$. These two sums correspond to the two terms $F_{d+1}(\beta)$ and $s_\beta$. Use $\alpha+\beta+2\le2(\beta+1)$.

### Bound on $\Sigma^{(1)}$ (from $F_{d + 1}(\beta) = \frac{(d + \beta + 2)!}{(d + 2)!}$)

Using $d + 2 = \ell - \alpha + 1$, examine the factorial ratio $\frac{\ell!\, (\ell - \alpha + 1 + \beta)!}{(\ell - \alpha + 1)!\, (\ell + \beta + 2)!}$:
- For $\alpha = 0$: it equals $\frac{1}{(\ell + 1)(\ell + \beta + 2)} \le \frac{1}{\ell(\ell + \beta + 2)}$.
- For $\alpha = 1$: it equals $\frac{1}{(\ell + \beta + 1)(\ell + \beta + 2)} \le \frac{1}{\ell(\ell + \beta + 2)}$.
- For $\alpha \ge 2$: it equals
  $$
  \frac{1}{(\ell + \beta + 2)(\ell + \beta + 1)} \prod_{t = 1}^{\alpha - 1} \frac{\ell - \alpha + 1 + t}{\ell - \alpha + 1 + \beta + t} \;\le\; \frac{1}{\ell(\ell + \beta + 2)} \left(1 - \frac{\beta}{\ell + \beta}\right)^{\alpha - 1} \;\le\; \frac{1}{\ell(\ell + \beta + 2)} \exp\!\left(-\frac{(\alpha - 1)\beta}{\ell + \beta}\right).
  $$
Moreover, $2\sqrt{\ell + \beta + 2} - 2\sqrt{\ell} = \frac{2(\beta + 2)}{\sqrt{\ell + \beta + 2} + \sqrt{\ell}} \ge \frac{\beta}{\sqrt{\ell + \beta + 2}}$. By (2),
$$
(\alpha + \beta + 2) \sqrt{\ell + \beta + 2}\, \frac{s_\ell F_{d + 1}(\beta)}{s_{\ell + \beta + 2}} \;\le\; C\, \frac{\beta + 1}{\ell (\ell + \beta + 2)^{1/2}} \exp\!\left(-\frac{\beta}{\sqrt{\ell + \beta + 2}} - \frac{(\alpha - 1)_+ \beta}{\ell + \beta}\right). \tag{34}
$$
Insert $\Psi(\alpha, d) = \frac{1}{\ell} + 10 \frac{((\alpha + 1)(d + 1))^2}{\ell^4} \le \frac{1}{\ell} + 10 \frac{(\alpha + 1)^2}{\ell^2}$ into (34) and sum for fixed $\ell \in [1, g]$ over $0 \le \beta \le g$ and $0 \le \alpha \le \min(\beta, \ell - 1)$:
1. **Contribution of $\Psi_1 = \frac{1}{\ell}$:**
   - For $0 \le \beta \le \sqrt{\ell}$: at most $\beta + 1$ values of $\alpha$, each contributing $O\bigl(\frac{1}{\ell} \cdot \frac{\beta + 1}{\ell^{3/2}}\bigr)$, giving $\sum_{\beta=0}^{\lfloor\sqrt{\ell}\rfloor} O\bigl(\frac{(\beta + 1)^2}{\ell^{5/2}}\bigr) = O(\ell^{-1})$.
   - For $\sqrt{\ell} < \beta \le \ell$: summing $\exp\bigl(-\frac{(\alpha-1)_+ \beta}{2\ell}\bigr)$ over $\alpha \ge 0$ gives $O(\ell / \beta)$, so the $\beta$-sum is $\sum_{\beta > \sqrt{\ell}} O\bigl(\frac{1}{\ell} \cdot \frac{\ell}{\beta} \cdot \frac{\beta}{\ell^{3/2}} e^{-\beta/(2\sqrt{\ell})}\bigr) = O(\ell^{-1})$.
   - For $\beta > \ell$: $\frac{\beta}{\ell + \beta} \ge \frac{1}{2}$, so the $\alpha$-sum is $O(1)$, and $e^{-\beta / \sqrt{\ell + \beta + 2}} \le e^{-\frac{1}{2}\sqrt{\beta}}$, giving $O(e^{-\frac{1}{2}\sqrt{\ell}})$.
   Summing over $\ell = 1, \dots, g$ yields $O(\log g) = O(\log m)$.
2. **Contribution of $\Psi_2 \le 10 \frac{(\alpha + 1)^2}{\ell^2}$:**
   - For $0 \le \beta \le \sqrt{\ell}$: $\sum_{\alpha = 0}^{\beta} (\alpha + 1)^2 = O((\beta + 1)^3)$, giving $\sum_{\beta=0}^{\lfloor\sqrt{\ell}\rfloor} O\bigl(\frac{(\beta + 1)^4}{\ell^{7/2}}\bigr) = O(\ell^{-1})$.
   - For $\sqrt{\ell} < \beta \le \ell$: $\sum_{\alpha \ge 0} (\alpha + 1)^2 e^{-\frac{(\alpha-1)_+ \beta}{2\ell}} = O\bigl((\ell / \beta)^3\bigr)$, giving $\sum_{\beta > \sqrt{\ell}} O\bigl(\frac{1}{\ell^2} \cdot \frac{\ell^3}{\beta^3} \cdot \frac{\beta}{\ell^{3/2}} e^{-\beta/(2\sqrt{\ell})}\bigr) = O(\ell^{-1/2} \sum_{\beta > \sqrt{\ell}} \beta^{-2}) = O(\ell^{-1})$.
   - For $\beta > \ell$: the $\alpha$-sum is $O(1)$ and $e^{-\frac{1}{2}\sqrt{\beta}}$ yields $O(e^{-\frac{1}{2}\sqrt{\ell}})$.
   Summing over $\ell = 1, \dots, g$ again yields $O(\log m)$.

Thus $\Sigma^{(1)} = O(\log m)$.

### Bound on $\Sigma^{(2)}$ (from $s_\beta$)

Note that $\Psi(\alpha, d) \le 11$ everywhere, and for $\alpha \le 2$ we have $\Psi(\alpha, d) = O(\ell^{-1})$. For fixed $\ell \in [1, g]$ and $\beta \in [0, g]$, there are at most $\min(\beta + 1, \ell)$ choices of $\alpha \le \min(\beta, \ell - 1)$:
- For $\beta \in \{0, 1, 2\}$: $\alpha \le \beta \le 2$, so $\Psi(\alpha, d) = O(\ell^{-1})$ and $\frac{s_\ell s_\beta}{s_{\ell + \beta + 2}} = O(\ell^{-(\beta + 2)})$, yielding $\sum_{\ell=1}^g O(\ell^{-1} \cdot \sqrt{\ell} \cdot \ell^{-2}) = O(1)$.
- For $\ell \in \{1, 2\}$ and $\beta \ge 3$: $\Psi(\alpha, d) = O(1)$ and $\frac{s_\ell s_\beta}{s_{\ell + \beta + 2}} = O(\beta^{-(\ell + 2)}) = O(\beta^{-3})$, so multiplying by $(\alpha + \beta + 2)\sqrt{\ell + \beta + 2} = O(\beta^{3/2})$ gives $\sum_{\beta=3}^g O(\beta^{-3/2}) = O(1)$.
- For $\ell \ge 3$ and $\beta \ge 3$: set $k := \min(\ell, \beta) \ge 3$ and $N_* := \max(\ell, \beta) \ge k$. By (2) and $2\sqrt{k} + 2\sqrt{N_*} - 2\sqrt{k + N_* + 2} \le 2\sqrt{k}$,
  $$
  \frac{s_\ell s_\beta}{s_{\ell + \beta + 2}} \;\le\; C\, \frac{e^{2\sqrt{k}}\, k^{3/4}}{\binom{k + N_*}{k} (N_* + 1)^2}.
  $$
  Multiplying by $\min(\beta + 1, \ell) \cdot \Psi \cdot (\alpha + \beta + 2) \sqrt{\ell + \beta + 2} \le C k N_*^{3/2}$ gives at most $C \frac{k^{7/4} e^{2\sqrt{k}}}{\binom{k + N_*}{k} N_*^{1/2}}$. For $k = 3$ this is $O(N_*^{-7/2})$; for $4 \le k \le N_*$, $\binom{k + N_*}{k}$ grows at least as fast as $(1 + N_*/k)^k$ and at $k = N_*$ is $\binom{2N_*}{N_*} \ge 4^{N_*} / (2N_* + 1)$, so summing over all $3 \le k \le N_*$ yields $O(1)$.

Hence $\Sigma^{(2)} = O(1)$. Substituting $\Sigma_{\le} + \Sigma_{>} = O(\log m)$ into (33) and (5) yields
$$
\theta_m = \frac{2 + o(1)}{h^2} \cdot O(\log m) = O\!\left(\frac{1}{\log m}\right) \longrightarrow 0.
$$
By §21 of the proposer's note, this proves Theorem 1 for every fixed $c > 0$. $\blacksquare$

---

## 8. Verification Summary

The standalone script provides finite checks. The asymptotic arguments above are analytical.
1. **Exact generating-function identities (Proposition 3.1):** Verifies (10), (11), and (12) against enumeration at small sizes.
2. **Lemma A induction closure:** Confirms $f_k(\beta) \le 2.3 (F_k(\beta) + s_\beta)$ across all $1 \le k \le 64, 0 \le \beta \le 180-k$, and verifies that the induction inequality (15) closes strictly ($< 1$) for $k \ge 15$ and for small-$k$ tails.
3. **Lemma B.** The tilted comparison $F$ gives sampled maximum $\rho/F$ about 1.0942 through N = 100. At B = 80 the two boundary ratios are 1.0918 and 0.8741. The ratio of the right to the left side in (27) with $C_2=100$ is below one at N = 100, 150, 200, 300 for every tested A.
4. **Lemma C Riccati bounds and exact cutoff DP:** Confirms $g_M(n) s_M / s_{M+n} \le 0.65 \sqrt{M} + 2$ for $M \in \{2, 4, 8, 16, 32, 64\}$ at $M + n = 150$, and exact cutoff DP confirms $q_L^{\mathrm{pre}}(M) / (\sqrt{M/m}\, w_g/w_M) \le 2.29$ for $M \ge 2$ at $m \in \{16, 24, 32\}$.
5. **Wall-Jump sum.** The script evaluates both parts for m = 16, 32, 64, 128 and 256.
