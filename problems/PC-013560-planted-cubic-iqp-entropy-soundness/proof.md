# Single-Round Entropy Certification and Classical Soundness for Planted Cubic IQP Circuits (`PC-013560`)

## Executive Summary

We resolve **PC-013560** completely by establishing the exact complexity-theoretic and information-theoretic characterization of single-round soundness for planted cubic IQP circuits $f \sim \mathcal{P}_3(n, h)$ with $h = \lfloor \alpha n \rfloor$ ($0 < \alpha < 1/2$), covering **all three pillars** of the single-round protocol:

1. **Classical Soundness via an Exact Parameter- and Space-Preserving Reduction (Theorems 1 & 2 — Unconditionally Affirmative under the Stated Classical Hypotheses):**
   - **Theorem 1 (Universal $\Theta(\sqrt{n})$-Dimensional Independent Subspace & Exact Polynomial-Space $o(2^n)$-Time Gap/XEB Evaluator):** Every cubic Boolean polynomial $f \in \mathbb{F}_2[x_1, \dots, x_n]$ deterministically admits an independent subspace $W \le \mathbb{F}_2^n$ of dimension
     $$r(n) \coloneqq \max\left\{r \in \mathbb{N} : \binom{r}{2} < n\right\} = \left\lfloor \frac{1 + \sqrt{8n - 7}}{2} \right\rfloor > \sqrt{2n} - \frac{1}{2},$$
     constructible in deterministic time $O(n^4)$ and space $O(n^3)$. Combining this with an invertible change of basis $g = f \circ A$ ($O(n^5)$ time, $O(n^3)$ space) and vertex-cover exact quadratic Gauss-sum summation via shared alternating symplectic congruence over $\mathbb{F}_2$ computes $a_f(s_i)$, $p_f(s_i) = a_f(s_i)^2$, and the exact empirical XEB score $\hat{\chi}_f(s_1, \dots, s_\ell)$ for all $\ell = \mathrm{poly}(n)$ strings in deterministic time
     $$O\!\left(n^5 + 2^{n - r(n)}\bigl(r(n)^3 + \ell \, r(n)^2\bigr)\right) = O\!\left(2^{n - \sqrt{2n} + 1/2}\bigl(n^{3/2} + \ell n\bigr)\right) = o(2^n)$$
     and strictly **polynomial space** $O(n^3 + \ell n)$. (This simultaneously improves upon the previously best claimed polynomial-space cubic gap runtime $O(n^2 2^n)$ in Bläser et al., `arXiv:2609.39918`, Section 3.3, by a superpolynomial factor $2^{\sqrt{2n}}$, removing the exponential-space bottleneck of the Dalzell et al. algorithm in the reduction.)
   - **Theorem 2 (Exact Parameter- and Space-Preserving Classical Soundness Reduction):** Composing any randomized classical polynomial-space prover $\mathcal{A}$ of runtime $T(n) = o(2^n)$ with Theorem 1 gives a polynomial-space $o(2^n)$-time classical distinguisher between $\mathcal{P}_3(n, h)$ and $\mathcal{P}_3(n)$ with advantage $|q_{\mathrm{pl}}(n) - q_{\mathrm{un}}(n)|$. Thus under $\mathsf{ExpPlantedIndSp}$ (even restricted to polynomial-space distinguishers), $|q_{\mathrm{pl}}(n) - q_{\mathrm{un}}(n)| = \mathrm{negl}(n)$ with zero loss in $L = 1$, $\ell$, threshold $b = 1$, space, or runtime. Consequently:
     - Under single-round $\mathsf{ExpXEB}(\mathcal{P}_3(n))$ (pass probability $\le 1 - \varepsilon_0$), every randomized polynomial-space classical prover running in time $o(2^{\kappa n})$ passes single-round $\mathsf{XEB}_{1,\ell}(f)$ on $\mathcal{P}_3(n, h)$ with probability $\le 1 - \varepsilon_0 + \mathrm{negl}(n)$ (strictly bounded away from $1$).
     - Under multi-circuit $\mathsf{ExpXEB}_{b',\ell}(\mathcal{P}_3(n))$ at any fixed threshold $b' \in (0, 1)$ (Conjecture 7 of `arXiv:2609.39918` generalized to threshold $b'$, with $\Omega(2^{\kappa n}\cdot\mathrm{poly}(n))$ time lower bound and failure probability $1/\mathrm{poly}(n)$), sequential polynomial-space execution over $L = O(\log n)$ circuits and truncated Hoeffding concentration prove $q_{\mathrm{pl}}(n) \le \frac{1+b'}{2} + o(1) < 1$ (e.g., $\le 3/4 + o(1)$ for $b' = 1/2$). We also prove that lowering $b = 1$ to $b' < 1$ (or stating $\mathsf{ExpXEB}$ for single-round constant failure probability) is black-box necessary when bridging constant single-round failure probability to multi-circuit $1/\mathrm{poly}(n)$ failure probability.

2. **Exact Single-Round Second-Moment Concentration and Honest Completeness for $\mathcal{P}_3(n, h)$ (Theorem 3):**
   - For every cubic Boolean polynomial $f = f^{(3)} + f^{(2)} + f^{(1)}$, we establish the exact algebraic identity
     $$Z_f \coloneqq 2^n \sum_{x \in \mathbb{F}_2^n} p_f(x)^2 = \left(3 - \frac{2}{2^n}\right) + \frac{6}{2^n} \sum_{W \in \mathcal{W}_2(f^{(3)})} (-1)^{c(W) + Q^f(W)},$$
     yielding the exact closed-form mean and variance over $\mathcal{P}_3(n, h)$ for every $n \ge 2$ and $0 \le h \le n$:
     $$\mathbb{E}_{f \sim \mathcal{P}_3(n, h)}[Z_f] = 3 - 2^{1-n}, \qquad \mathrm{Var}_{f \sim \mathcal{P}_3(n, h)}[Z_f] = \frac{36}{2^{2n}}\left[\binom{h}{2}_2 2^{-(n-h)} + \left(\binom{n}{2}_2 - \binom{h}{2}_2\right) 2^{-(n-2)}\right].$$
     For all $0 < \alpha < 1/2$ and $h = \lfloor \alpha n \rfloor$, $\mathrm{Var}_{f \sim \mathcal{P}_3(n, h)}[Z_f] \le 30 \cdot 2^{-n}$, proving that the honest polynomial-time quantum prover passes the single-round test $\mathsf{XEB}_{1, \ell}(f)$ with probability $1 - O(\ell^{-1/2}) = 1 - o(1)$.

3. **Quantum Single-Round Entropy Certification — Sharp Dichotomy (Theorems 4 & 5):**
   - **Theorem 4 (Exact Prover-Black-Box Obstruction under Polynomial-Time — and Even Arbitrary $2^{o(n)}$-Time — Quantum Indistinguishability):** Under the literal wording where quantum indistinguishability of $\mathcal{P}_3(n, h)$ vs $\mathcal{P}_3(n)$ is restricted to **polynomial-time** (or any $T_Q(n) = 2^{o(n)}$-time) quantum algorithms alongside $\mathsf{LLHA}_B(\mathcal{P}_3(n))$ and $o(2^n)$-time classical indistinguishability, **no prover-black-box reduction** can certify $H(s_1, \dots, s_\ell \mid f)_{\mathcal{P}_3(n, h)} = \Omega(n)$. We prove two independent, explicit barriers directly on the concrete ensembles $(\mathcal{P}_3(n), \mathcal{P}_3(n, h))$:
     1. *Adaptive Entropy-Collapse Barrier:* A planted-collapse prover channel $\mathcal{Q}_{\mathrm{coll}}$ passes $\mathsf{XEB}_{1,\ell}(f)$ on both ensembles with the honest probability $1 - o(1)$, has entropy $\le k(n) = 2\log_2 T_Q(n) + \lceil \log_2^2 n \rceil = o(n)$ on $\mathcal{P}_3(n, h)$, is within total variation distance $\binom{q}{2} 2^{-k(n)} = \mathrm{negl}(n)$ of the honest quantum prover $\mathcal{Q}_{\mathrm{honest}}$ for every adaptive $q \le T_Q(n)$-query distinguisher (even computationally unbounded), and is identical to $\mathcal{Q}_{\mathrm{honest}}$ on all $M = 2^{3n}$ circuits of $\mathsf{LLQSV}(\mathcal{P}_3(n))$ outside probability $2^{-\Omega(n^3)}$.
     2. *Zero-Entropy XEB-Transfer Barrier:* Under only polynomial-time quantum indistinguishability, a deterministic zero-entropy prover $\mathcal{Q}_0$ ($H(\mathcal{Q}_0(f) \mid f)_{\mathcal{P}_3(n, h)} = 0$) passes $\mathsf{XEB}_{1,\ell}(f)$ on $\mathcal{P}_3(n, h)$ with probability $1 - o(1)$ while remaining indistinguishable from $\mathcal{Q}_{\mathrm{honest}}$ to every single-instance polynomial-time quantum distinguisher (under $\mathsf{LLHA}_B(\mathcal{P}_3(n))$ + poly-time quantum indistinguishability) and trivially simulatable on $\mathsf{LLQSV}(\mathcal{P}_3(n))$ via an $\ell n$-bit advice key.
   - **Theorem 5 (Complete Single-Round Quantum Entropy Certification under $O(2^{n/2}\mathrm{poly}(n))$-Time Quantum Indistinguishability — Tight Match to Theorem 4):** Upgrading quantum indistinguishability of $\mathcal{P}_3(n, h)$ vs $\mathcal{P}_3(n)$ to **$O(2^{n/2}\mathrm{poly}(n))$-time (polynomial-space)** quantum distinguishers (matching both the $2^{\Omega(n)}$ barrier of Theorem 4 and the exponential quantum hardness conjectured in `arXiv:2609.39918`, Section 2.2) completely removes both barriers. A three-stage polynomial-space reduction — (i) BHMT Quantum Amplitude Estimation (`quant-ph/0005055`, Theorem 12) transferring XEB acceptance to $\mathcal{P}_3(n)$ with threshold shift $1 \to 1 - 6/\log n$ (or zero shift via Theorem 1 under $o(2^n)$-time quantum indistinguishability), (ii) duplicate-safe random-index Aaronson–Hung single-round min-entropy certification on $\mathcal{P}_3(n)$ via $\mathsf{LLHA}_B(\mathcal{P}_3(n))$ (`arXiv:2303.01625`, Section 5.2), and (iii) an $O(2^{B/2}\mathrm{poly}(n))$-time polynomial-space sequential collision-pair distinguisher transferring unplanted min-entropy to planted 2-Rényi entropy — yields, for every fixed $\varepsilon \in (0, 1/2)$ and every polynomial-time quantum prover $\mathcal{Q}$ passing single-round $\mathsf{XEB}_{1,\ell}(f)$ on $\mathcal{P}_3(n, h)$ with probability $\ge 1 - \varepsilon$:
     $$\Pr_{f \sim \mathcal{P}_3(n, h)}\!\left[H_2(\mathcal{Q}(f)) > \frac{B}{2} - 3\log_2 n\right] \ge 1 - 2\varepsilon - o(1), \qquad H(s_1, \dots, s_\ell \mid f)_{\mathcal{P}_3(n, h)} \ge \frac{B}{2}\bigl(1 - 2\varepsilon - o(1)\bigr) = \Omega(n),$$
     recovering the exact leading constant of Corollary 17 of `arXiv:2609.39918` purely from unplanted $\mathsf{LLHA}_B(\mathcal{P}_3(n))$ and planted-space indistinguishability.

---

## 1. Preliminaries and Exact Problem Setup

Let $n \ge 1$ be an integer, fix $0 < \alpha < 1/2$, and set $h = \lfloor \alpha n \rfloor$. We identify every Boolean function $f : \mathbb{F}_2^n \to \mathbb{F}_2$ of degree at most $3$ with $f(0) = 0$ with its unique multilinear normal form in $\mathbb{F}_2[x_1, \dots, x_n] / (x_i^2 - x_i)$:
$$f(x) = f^{(3)}(x) + f^{(2)}(x) + f^{(1)}(x) = \sum_{1 \le i < j < k \le n} F_{ijk} x_i x_j x_k + \sum_{1 \le i < j \le n} F_{ij} x_i x_j + \sum_{1 \le i \le n} F_i x_i \pmod 2.$$

Following Bläser, Gullans, Hangleiter, Liu, and Qiao (`arXiv:2609.39918`, Section 2):
- **Associated Alternating Trilinear Form $T^f$ and Quadratic Matrix $Q^f$:** The alternating trilinear form $T^f : (\mathbb{F}_2^n)^3 \to \mathbb{F}_2$ is defined on the standard basis by $T^f(e_{\pi(i)}, e_{\pi(j)}, e_{\pi(k)}) = F_{ijk}$ for $1 \le i < j < k \le n$ and $\pi \in S_3$, and $0$ whenever two arguments coincide. By Lemma 4 of `arXiv:2609.39918`, for all $u, v, w \in \mathbb{F}_2^n$,
  $$T^f(u, v, w) = f(u + v + w) + f(u + v) + f(u + w) + f(v + w) + f(u) + f(v) + f(w) \pmod 2.$$
  The alternating $n \times n$ matrix $Q^f$ has entries $Q^f_{ij} = Q^f_{ji} = F_{ij}$ for $i < j$ and $Q^f_{ii} = 0$, so $f^{(2)}(u + v) + f^{(2)}(u) + f^{(2)}(v) = u^T Q^f v \pmod 2$.
- **Independent Subspace:** A subspace $W \le \mathbb{F}_2^n$ is an *independent space* of $f$ if $\deg(f|_W) \le 2$, which by Proposition 2 of `arXiv:2609.39918` holds if and only if $T^f|_{W^3} \equiv 0$. We denote the maximum dimension of an independent space of $f$ by $\alpha(f)$.
- **Ensembles $\mathcal{P}_3(n)$ and $\mathcal{P}_3(n, h)$:**
  - $\mathcal{P}_3(n)$ samples all coefficients $F_{ijk}, F_{ij}, F_i$ independently and uniformly from $\mathbb{F}_2$.
  - $\mathcal{P}_3(n, h)$ samples $f \leftarrow \mathcal{P}_3(n)$, zeroes $F_{ijk}$ for all $1 \le i < j < k \le h$ to form $\tilde{f}$, independently samples $A \leftarrow \mathrm{GL}(n, \mathbb{F}_2)$, and outputs the unique multilinear representative of $g = \tilde{f} \circ A$ (whose planted independent space is $V = A^{-1}\operatorname{span}\{e_1, \dots, e_h\}$). As shown in Section 2.2 of `arXiv:2609.39918`, the lower-degree part $(g^{(2)}, g^{(1)})$ is uniformly distributed and independent of $(g^{(3)}, V)$.
- **IQP Circuit and Single-Round XEB Verification:** The $n$-qubit IQP circuit $H^{\otimes n} C_f H^{\otimes n} |0^n\rangle$ (with $C_f|z\rangle = (-1)^{f(z)}|z\rangle$) has output amplitudes and probabilities
  $$a_f(x) = \frac{1}{2^n} \sum_{z \in \mathbb{F}_2^n} (-1)^{f(z) + x \cdot z}, \qquad p_f(x) = a_f(x)^2.$$
  Under an invertible linear change of variables $g = f \circ A$ ($A \in \mathrm{GL}(n, \mathbb{F}_2)$), substituting $z = Ay$ gives
  $$a_f(x) = \frac{1}{2^n} \sum_{y \in \mathbb{F}_2^n} (-1)^{f(Ay) + (A^T x) \cdot y} = a_{f \circ A}(A^T x), \qquad p_f(x) = p_{f \circ A}(A^T x).$$
  In a single round without adversarial side information, given $f$, a prover outputs $S = (s_1, \dots, s_\ell) \in (\mathbb{F}_2^n)^\ell$ with $\ell = \mathrm{poly}(n)$, and the verifier accepts iff
  $$\hat{\chi}_f(s_1, \dots, s_\ell) \coloneqq \frac{1}{\ell} \sum_{i=1}^\ell \bigl(2^n p_f(s_i) - 1\bigr) \ge 1.$$
  We denote this single-circuit test by $\mathsf{XEB}_{1, \ell}(f)$ (and more generally $\mathsf{XEB}_{b, \ell}(f)$ for threshold $b$). For any distribution $D$ over a finite set, we denote its Shannon entropy by $H(D) = -\sum_x D(x)\log_2 D(x)$, its collision probability by $\mathrm{CP}(D) = \sum_x D(x)^2$, its $2$-Rényi entropy by $H_2(D) = -\log_2 \mathrm{CP}(D)$, and its min-entropy by $H_{\min}(D) = -\log_2 \max_x D(x)$. By concavity of $\log_2$ and $\sum_x D(x)^2 \le \max_x D(x)$, every distribution $D$ satisfies
  $$H_{\min}(D) \le H_2(D) \le H(D).$$

---

## 2. Universal $\Theta(\sqrt{n})$-Dimensional Independent Subspace and Exact Polynomial-Space $o(2^n)$-Time XEB Evaluation

We first establish a worst-case deterministic structural theorem for arbitrary cubic Boolean polynomials that eliminates exponential space from exact XEB evaluation.

### Lemma 1 (Exact Quadratic Boolean Gauss Sum via Symplectic Congruence)
Let $q(w) = c_0 + \sum_{1 \le a < b \le r} Q_{ab} w_a w_b + \sum_{a=1}^r L_a w_a \pmod 2$ be a quadratic Boolean polynomial on $\mathbb{F}_2^r$, with associated $r \times r$ alternating matrix $Q$ ($Q_{ab} = Q_{ba}$ for $a < b$, $Q_{aa} = 0$).
1. There is a deterministic algorithm running in $O(r^3)$ time and $O(r^2)$ space that computes $P \in \mathrm{GL}(r, \mathbb{F}_2)$ and $m \in \{0, 1, \dots, \lfloor r/2 \rfloor\}$ such that
   $$P^T Q P = \bigoplus_{j=1}^m \begin{pmatrix} 0 & 1 \\ 1 & 0 \end{pmatrix} \oplus 0_{(r - 2m) \times (r - 2m)}.$$
2. Defining $\tilde{L} \in \mathbb{F}_2^r$ by $\tilde{L}_t = q(P e_t) + c_0 \pmod 2$ ($t = 1, \dots, r$), the exact integer exponential sum equals
   $$\mathrm{gap}(q) \coloneqq \sum_{w \in \mathbb{F}_2^r} (-1)^{q(w)} = \begin{cases} 0 & \text{if } \exists t \in \{2m+1, \dots, r\} \text{ with } \tilde{L}_t = 1, \\ (-1)^{c_0 + \sum_{j=1}^m \tilde{L}_{2j-1} \tilde{L}_{2j}} \cdot 2^{r - m} & \text{otherwise.} \end{cases}$$
3. Moreover, if $q$ is perturbed only by a linear shift $L \mapsto L + u$ ($u \in \mathbb{F}_2^r$), then $P$ and $m$ are unchanged and $\tilde{L} \mapsto \tilde{L} + P^T u \pmod 2$, so $\mathrm{gap}(q + \langle u, \cdot \rangle)$ can be evaluated in $O(r^2)$ time given $(P, m, \tilde{L})$.

**Proof.**
(1) Symplectic Gram–Schmidt over $\mathbb{F}_2$: initialize $B \leftarrow Q$, $P \leftarrow I_r$, and $\mathrm{cur} \leftarrow 1$. While the trailing submatrix $B[\mathrm{cur}..r, \mathrm{cur}..r]$ contains a nonzero off-diagonal entry $B_{ij} = 1$ ($\mathrm{cur} \le i < j \le r$), swap rows/columns $(\mathrm{cur}, i)$ and $(\mathrm{cur}+1, j)$ in $B$ (and the corresponding columns in $P$) so $B_{\mathrm{cur}, \mathrm{cur}+1} = B_{\mathrm{cur}+1, \mathrm{cur}} = 1$. Then for every $k \in \{\mathrm{cur}+2, \dots, r\}$, adding $B_{\mathrm{cur}+1, k}$ times column/row $\mathrm{cur}$ and $B_{\mathrm{cur}, k}$ times column/row $\mathrm{cur}+1$ to column/row $k$ (applying the same column operations to $P$) zeroes out all couplings between $\{\mathrm{cur}, \mathrm{cur}+1\}$ and $\{k \ge \mathrm{cur}+2\}$ while preserving the alternating property ($B_{kk} = 0$ since $x + x = 0$ in $\mathbb{F}_2$ and $B_{ij} + B_{ji} = 0$). Increment $\mathrm{cur} \leftarrow \mathrm{cur} + 2$ and repeat $m$ times until the remaining $(r - 2m) \times (r - 2m)$ block is zero. Each of the $m \le r/2$ stages performs $O(r^2)$ bit operations, taking $O(r^3)$ time and $O(r^2)$ space.

(2) Since $P \in \mathrm{GL}(r, \mathbb{F}_2)$ is a bijection on $\mathbb{F}_2^r$, $\mathrm{gap}(q) = \sum_{y \in \mathbb{F}_2^r} (-1)^{q(Py)}$. The bilinearization of $y \mapsto q(Py)$ is $(P y)^T Q (P y') = y^T (P^T Q P) y' = \sum_{j=1}^m (y_{2j-1} y'_{2j} + y_{2j} y'_{2j-1})$, so the multilinear normal form of $q(Py)$ equals
$$q(Py) = c_0 + \sum_{j=1}^m y_{2j-1} y_{2j} + \sum_{t=1}^r \tilde{L}_t y_t \pmod 2.$$
Evaluating at $y = e_t$ kills every quadratic term $y_{2j-1} y_{2j}$ and yields $\tilde{L}_t = q(P e_t) + c_0 \pmod 2$. The sum therefore factors completely over the $m$ decoupled pairs and $r - 2m$ single variables:
$$\sum_{u, v \in \mathbb{F}_2} (-1)^{uv + a u + b v} = 1 + (-1)^a + (-1)^b - (-1)^{a+b} = 2(-1)^{ab}, \qquad \sum_{u \in \mathbb{F}_2} (-1)^{c u} = 2\,\mathbf{1}[c = 0].$$
Multiplying these factors yields the stated exact formula.

(3) Replacing $q(w)$ by $q(w) + u \cdot w$ leaves $Q$ (hence $P, m$) unchanged and changes $q(Pe_t) + c_0$ by $u \cdot (Pe_t) = (P^T u)_t \pmod 2$, computable in $O(r^2)$ time. $\square$

### Theorem 1 (Universal $\Theta(\sqrt{n})$-Dimensional Independent Subspace & Exact Poly-Space $o(2^n)$-Time XEB Evaluator)
For every integer $n \ge 1$, define
$$r(n) \coloneqq \max\left\{r \in \mathbb{N} : \binom{r}{2} < n\right\} = \left\lfloor \frac{1 + \sqrt{8n - 7}}{2} \right\rfloor.$$
Then $r(n) > \sqrt{2n} - \frac{1}{2}$ for all $n \ge 1$, and:
1. **(Universal Constructive Independent Subspace):** For *every* cubic Boolean polynomial $f \in \mathbb{F}_2[x_1, \dots, x_n]$ with $f(0) = 0$, there is a deterministic algorithm running in time $O(n^4)$ and space $O(n^3)$ that outputs a basis $v_1, \dots, v_{r(n)} \in \mathbb{F}_2^n$ of an $r(n)$-dimensional independent subspace $W \le \mathbb{F}_2^n$ (satisfying $T^f|_{W^3} \equiv 0$, i.e., $\deg(f|_W) \le 2$).
2. **(Exact Polynomial-Space $o(2^n)$-Time Amplitude and XEB Computation):** Given *any* cubic Boolean polynomial $f \in \mathbb{F}_2[x_1, \dots, x_n]$ and *any* $\ell$ bitstrings $s_1, \dots, s_\ell \in \mathbb{F}_2^n$, there is a deterministic algorithm computing $a_f(s_1), \dots, a_f(s_\ell)$, $p_f(s_1), \dots, p_f(s_\ell)$, and $\hat{\chi}_f(s_1, \dots, s_\ell)$ **exactly** in time
   $$O\!\left(n^5 + 2^{n - r(n)}\bigl(r(n)^3 + \ell \, r(n)^2\bigr)\right) = O\!\left(2^{n - \sqrt{2n} + 1/2}\bigl(n^{3/2} + \ell n\bigr)\right)$$
   and space $O(n^3 + \ell n)$. For every $\ell = \mathrm{poly}(n)$, the runtime is $o(2^n)$ and the space is strictly polynomial.

**Proof.**
First verify the arithmetic formula for $r(n)$: for integer $r \ge 1$,
$$\binom{r}{2} < n \iff r(r - 1) \le 2n - 2 \iff (2r - 1)^2 \le 8n - 7 \iff r \le \frac{1 + \sqrt{8n - 7}}{2},$$
so $r(n) = \lfloor (1 + \sqrt{8n - 7})/2 \rfloor$. By maximality of $r = r(n)$, $\binom{r+1}{2} \ge n$, whence $(r + \frac{1}{2})^2 = r(r+1) + \frac{1}{4} \ge 2n + \frac{1}{4} > 2n$, giving $r(n) > \sqrt{2n} - \frac{1}{2}$ for all $n \ge 1$.

**(1) Greedy Independent Subspace Construction:**
Set $v_1 = e_1$ (and if $r(n) \ge 2$, $v_2 = e_2$). Inductively, suppose for $2 \le t < r(n)$ we have constructed linearly independent vectors $v_1, \dots, v_t \in \mathbb{F}_2^n$ such that $T^f(v_i, v_j, v_k) = 0$ for all $1 \le i < j < k \le t$. Because $T^f$ is trilinear and alternating, $T^f$ vanishes identically on $W_t^3$ where $W_t = \operatorname{span}\{v_1, \dots, v_t\}$. Consider the system of $\binom{t}{2}$ homogeneous linear equations in $x \in \mathbb{F}_2^n$:
$$T^f(v_i, v_j, x) = 0 \qquad (1 \le i < j \le t).$$
Let $M^{(t)} \in \mathbb{F}_2^{\binom{t}{2} \times n}$ be the coefficient matrix of this linear system, whose row indexed by $(i, j)$ has $k$-th entry $T^f(v_i, v_j, e_k)$. Since $M^{(t)}$ has $\binom{t}{2}$ rows,
$$\dim\bigl(\ker M^{(t)}\bigr) \ge n - \binom{t}{2}.$$
Because $t + 1 \le r(n)$, we have $\binom{t+1}{2} = \binom{t}{2} + t < n$, and therefore
$$\dim\bigl(\ker M^{(t)}\bigr) \ge n - \binom{t}{2} > t = \dim(W_t).$$
(In fact $W_t \subseteq \ker M^{(t)}$ by the alternating property and inductive hypothesis.) Computing a basis of $\ker M^{(t)}$ by Gaussian elimination over $\mathbb{F}_2$ takes $O(\binom{t}{2} n^2) = O(n^3)$ time and $O(n^2)$ space, and must yield at least one basis vector $v_{t+1} \in \ker M^{(t)} \setminus W_t$. Then $v_1, \dots, v_{t+1}$ are linearly independent and $T^f(v_i, v_j, v_{t+1}) = 0$ for all $1 \le i < j \le t$. By alternating symmetry and trilinearity of $T^f$, $T^f$ vanishes identically on $(\operatorname{span}\{v_1, \dots, v_{t+1}\})^3$.

Iterating $t = 2, \dots, r(n) - 1$ performs $r(n) = O(\sqrt{n})$ stages. Forming each new row $T^f(v_i, v_j, \cdot)$ takes $O(n^2)$ operations given the $n \times n$ matrix slices $T^f_{v_i}$ (each built once in $O(n^3)$ when $v_i$ is added), so total preprocessing across all $r(n) = O(\sqrt{n})$ vectors takes $O(r(n) \cdot n^3) = O(n^{3.5}) \subseteq O(n^4)$ time and $O(n^3)$ space.

**(2) Exact Polynomial-Space Amplitude and XEB Evaluation:**
Extend $\{v_1, \dots, v_r\}$ ($r = r(n)$) to a basis of $\mathbb{F}_2^n$ in $O(n^3)$ time and form $A \in \mathrm{GL}(n, \mathbb{F}_2)$ whose first $r$ columns are $v_1, \dots, v_r$. Compute the unique multilinear normal form of $g = f \circ A$:
- The cubic coefficients $G_{abc} = T^g(e_a, e_b, e_c) = T^f(Ae_a, Ae_b, Ae_c)$ ($1 \le a < b < c \le n$) are computed by three tensor-matrix contractions in $O(n^4)$ time and $O(n^3)$ space. Because $W = \operatorname{span}\{Ae_1, \dots, Ae_r\}$ is an independent space of $f$, $G_{abc} = 0$ for all $1 \le a < b < c \le r$.
- The linear coefficients $G_a = g(e_a) = f(Ae_a)$ ($1 \le a \le n$) and quadratic coefficients $G_{ab} = g(e_a + e_b) + g(e_a) + g(e_b)$ ($1 \le a < b \le n$) are computed by $O(n^2)$ evaluations of $f$, taking $O(n^5)$ time and $O(n^2)$ space.

Let $C = \{r+1, \dots, n\}$ ($|C| = n - r$) and $C^c = \{1, \dots, r\}$. For each $i \in [\ell]$, compute $x'^{(i)} = A^T s_i \in \mathbb{F}_2^n$ and split $x'^{(i)} = (x'^{(i)}_w, x'^{(i)}_c) \in \mathbb{F}_2^r \times \mathbb{F}_2^{n-r}$. By the vertex-cover decomposition (Lemma 12 of `arXiv:2609.39918`),
$$2^n a_f(s_i) = 2^n a_g(x'^{(i)}) = \sum_{z \in \mathbb{F}_2^{n-r}} (-1)^{x'^{(i)}_c \cdot z} \sum_{w \in \mathbb{F}_2^r} (-1)^{g_z(w) + x'^{(i)}_w \cdot w},$$
where for every fixed $z \in \mathbb{F}_2^{n-r}$, $g_z(w) \coloneqq g(w, z)$ is a quadratic polynomial on $\mathbb{F}_2^r$ (since no cubic monomial of $g$ is supported inside $C^c$).

Iterate over $z \in \mathbb{F}_2^{n-r}$ in Gray-code order (flipping one bit of $z$ per step):
- Maintaining the $r \times r$ alternating matrix $Q_z$, linear vector $L_z \in \mathbb{F}_2^r$, and constant $c_0(z) \in \mathbb{F}_2$ of $g_z$ takes $O(r^2 + n) = O(n)$ time per Gray-code step (and $O(r^2)$ space).
- Invoke Lemma 1(1)–(2) **once** per coset $z$ on $(Q_z, L_z, c_0(z))$ to obtain $(P_z, m_z, \tilde{L}^{(0)}_z)$ in $O(r^3)$ time and $O(r^2)$ space.
- For each target $i = 1, \dots, \ell$, invoke Lemma 1(3) with linear shift $u = x'^{(i)}_w$ to obtain $\mathrm{gap}(g_z + \langle x'^{(i)}_w, \cdot \rangle)$ in $O(r^2)$ time and accumulate $(-1)^{x'^{(i)}_c \cdot z} \mathrm{gap}(g_z + \langle x'^{(i)}_w, \cdot \rangle)$ into an $O(n)$-bit exact integer accumulator for $2^n a_f(s_i)$.

After all $2^{n-r}$ cosets, compute $p_f(s_i) = (2^n a_f(s_i))^2 / 2^{2n}$ and $\hat{\chi}_f(s_1, \dots, s_\ell)$ in exact rational arithmetic (comparing $\sum_{i=1}^\ell (2^n a_f(s_i))^2 \ge 2\ell \cdot 2^n$ with zero rounding error!). The total runtime is $O(n^5 + 2^{n - r(n)}(r(n)^3 + \ell r(n)^2)) = O(2^{n - \sqrt{2n} + 1/2}(n^{3/2} + \ell n))$ and the working space is $O(n^3 + \ell n)$. $\square$

**Remark 1 (Tightness and Improvement over Prior Polynomial-Space Gap Algorithms).**
Lemma 6 of `arXiv:2609.39918` proves that a uniformly random cubic polynomial $f \sim \mathcal{P}_3(n)$ has $\alpha(f) \le \lfloor \sqrt{6n} \rfloor$ with probability $1 - 2^{-3n}$. Theorem 1(1) proves the matching deterministic lower bound $\alpha(f) \ge r(n) > \sqrt{2n} - 1/2$ for *every* cubic polynomial (tight up to $\sqrt{3}$ on random instances, and exact at $n = 3$ where $f(x) = x_1 x_2 x_3$ has $\alpha(f) = 2 = r(3)$). Theorem 1(2) also strictly improves upon the previously best claimed polynomial-space gap algorithm $O(n^2 2^n)$ in Section 3.3 of `arXiv:2609.39918` by a superpolynomial factor $2^{\sqrt{2n}}$ (e.g., at $n = 100$, $r(100) = 14$, giving a $2^{14} = 16{,}384\times$ reduction in cosets while using only polynomial space).

---

## 3. Exact Parameter- and Space-Preserving Classical Soundness Reduction

We now resolve the classical soundness half of **PC-013560** completely.

### Theorem 2 (Parameter- and Space-Preserving Classical Soundness for $\mathcal{P}_3(n, h)$)
Fix $0 < \alpha < 1/2$, $h = \lfloor \alpha n \rfloor$, $\ell = \mathrm{poly}(n)$, and $\kappa \in (1 - \alpha, 1]$. Assume $\mathsf{ExpPlantedIndSp}$ even restricted to polynomial-space distinguishers: no randomized polynomial-space classical algorithm running in time $o(2^n)$ distinguishes $\mathcal{P}_3(n, h)$ from $\mathcal{P}_3(n)$ with nonnegligible advantage.

1. **(Exact Single-Round Planted-to-Unplanted Transfer):** For *every* randomized classical prover $\mathcal{A}$ running in time $T(n) = o(2^n)$ and space $S(n) = \mathrm{poly}(n)$ outputting $\ell$ strings in $\mathbb{F}_2^n$, and *every* threshold $b \in \mathbb{R}$ (in particular $b = 1$), let
   $$q_{\mathrm{pl}}(n) \coloneqq \Pr_{f \sim \mathcal{P}_3(n, h),\, \mathcal{A}}\!\bigl[\hat{\chi}_f(\mathcal{A}(f)) \ge b\bigr], \qquad q_{\mathrm{un}}(n) \coloneqq \Pr_{f \sim \mathcal{P}_3(n),\, \mathcal{A}}\!\bigl[\hat{\chi}_f(\mathcal{A}(f)) \ge b\bigr].$$
   Then
   $$\bigl|q_{\mathrm{pl}}(n) - q_{\mathrm{un}}(n)\bigr| = \mathrm{negl}(n).$$
2. **(Single-Round Classical Soundness — Direct Parameter-Preserving Case):** Assume single-round $\mathsf{ExpXEB}(\mathcal{P}_3(n))$: there exists a constant $\varepsilon_0 \in (0, 1)$ such that every randomized polynomial-space classical prover running in time $o(2^{\kappa n})$ satisfies $q_{\mathrm{un}}(n) \le 1 - \varepsilon_0$ for all sufficiently large $n$ at threshold $b = 1$. Then every randomized polynomial-space classical prover $\mathcal{A}$ running in time $o(2^{\kappa n})$ satisfies
   $$q_{\mathrm{pl}}(n) \le 1 - \varepsilon_0 + \mathrm{negl}(n)$$
   (strictly bounded away from $1$, preserving $L = 1$, $\ell$, $b = 1$, exact runtime $T(n) = o(2^{\kappa n})$, polynomial space, and failure probability up to $\mathrm{negl}(n)$).
3. **(Bridging from Multi-Circuit Inverse-Polynomial-Failure $\mathsf{ExpXEB}$):** Suppose instead we only assume multi-circuit $\mathsf{ExpXEB}_{b', \ell}(\mathcal{P}_3(n))$ for some fixed threshold $b' \in (0, 1)$ (Conjecture 7 of `arXiv:2609.39918` at threshold $b'$, e.g. $b' = 1/2$): every randomized polynomial-space classical algorithm solving $\mathsf{XEB}_{b', \ell}(f_1, \dots, f_L)$ on $L = \mathrm{poly}(n)$ i.i.d. circuits from $\mathcal{P}_3(n)$ with failure probability at most $1/\mathrm{poly}(n)$ requires time $\Omega(2^{\kappa n} \cdot \mathrm{poly}(n))$. Then every randomized polynomial-space classical prover $\mathcal{A}$ running in time $o(2^{\kappa n})$ satisfies
   $$q_{\mathrm{pl}}(n) \le \frac{1 + b'}{2} + o(1) < 1$$
   for the single-round test $\mathsf{XEB}_{1, \ell}(f)$ on $f \sim \mathcal{P}_3(n, h)$ (e.g., $q_{\mathrm{pl}}(n) \le 3/4 + o(1)$ for $b' = 1/2$, bounded strictly away from $1$).

**Proof.**
**(1)** Given an input cubic polynomial $f$, define the classical distinguisher $\mathcal{D}_{\mathcal{A}}(f)$:
1. Run $\mathcal{A}(f)$ in time $T(n) = o(2^n)$ and space $S(n) = \mathrm{poly}(n)$ to obtain $S = (s_1, \dots, s_\ell)$.
2. Run the deterministic exact evaluator of Theorem 1(2) on $(f; s_1, \dots, s_\ell)$ in time $O(2^{n - \sqrt{2n} + 1/2}(n^{3/2} + \ell n)) = o(2^n)$ and space $O(n^3 + \ell n)$ to decide exactly whether $\hat{\chi}_f(S) \ge b$.
3. Output $1$ if $\hat{\chi}_f(S) \ge b$ and $0$ otherwise.

Then $\mathcal{D}_{\mathcal{A}}$ runs in total time $T(n) + o(2^n) = o(2^n)$ and strictly polynomial space $S(n) + O(n^3 + \ell n) = \mathrm{poly}(n)$. Its distinguishing advantage between $\mathcal{P}_3(n, h)$ and $\mathcal{P}_3(n)$ is exactly
$$\bigl|\Pr_{f \sim \mathcal{P}_3(n, h)}[\mathcal{D}_{\mathcal{A}}(f) = 1] - \Pr_{f \sim \mathcal{P}_3(n)}[\mathcal{D}_{\mathcal{A}}(f) = 1]\bigr| = \bigl|q_{\mathrm{pl}}(n) - q_{\mathrm{un}}(n)\bigr|.$$
By polynomial-space $\mathsf{ExpPlantedIndSp}$, $|q_{\mathrm{pl}}(n) - q_{\mathrm{un}}(n)| = \mathrm{negl}(n)$.

**(2)** Immediate from (1) since $T(n) = o(2^{\kappa n}) \subseteq o(2^n)$ (for $\kappa \le 1$), yielding $q_{\mathrm{pl}}(n) \le q_{\mathrm{un}}(n) + \mathrm{negl}(n) \le 1 - \varepsilon_0 + \mathrm{negl}(n)$.

**(3)** Fix any $\varepsilon \in (0, \frac{1 - b'}{2})$ and suppose for contradiction that along infinitely many $n$, a polynomial-space classical prover $\mathcal{A}$ of runtime $T(n) = o(2^{\kappa n})$ satisfies $q_{\mathrm{pl}}(n) \ge 1 - \varepsilon$ on $\mathsf{XEB}_{1, \ell}(f)$ for $f \sim \mathcal{P}_3(n, h)$. By (1), $q_{\mathrm{un}}(n) \ge 1 - \varepsilon - \mathrm{negl}(n)$ along the same sequence of $n$. Set $\Delta \coloneqq (1 - 2\varepsilon - b')/2 > 0$ and $L \coloneqq \lceil 4 \Delta^{-2} \ln n \rceil = O(\log n)$.

Construct the multi-circuit prover $\mathcal{B}(f_1, \dots, f_L)$ that sequentially invokes $\mathcal{A}(f_j)$ for $j = 1, \dots, L$ (reusing the same $S(n)$-bit working space) and outputs the $L$ tuples $S^{(1)}, \dots, S^{(L)}$. Its total runtime is $L \cdot T(n) = O(\log n \cdot T(n)) = o(2^{\kappa n} \cdot \mathrm{poly}(n))$ (and if the hardness bound is $\Omega(2^{\kappa n})$ without a $\mathrm{poly}(n)$ factor, the same holds for every $\kappa' \in (1 - \alpha, \kappa)$), and its total space is $S(n) + O(L \ell n) = \mathrm{poly}(n)$.

For each $j \in [L]$, let $Z_j \coloneqq \hat{\chi}_{f_j}(S^{(j)}) \ge -1$ (since $p_{f_j}(s) \ge 0$), and define the truncated variable $\tilde{Z}_j \coloneqq \min(Z_j, 1) \in [-1, 1]$. Then $\tilde{Z}_1, \dots, \tilde{Z}_L$ are i.i.d. in $[-1, 1]$ with $Z_j \ge \tilde{Z}_j$ everywhere, and
$$\mathbb{E}[\tilde{Z}_j] \ge q_{\mathrm{un}}(n) \cdot 1 + \bigl(1 - q_{\mathrm{un}}(n)\bigr) \cdot (-1) = 2 q_{\mathrm{un}}(n) - 1 \ge 1 - 2\varepsilon - 2\,\mathrm{negl}(n) \ge b' + \Delta$$
for all sufficiently large $n$ in the subsequence. By Hoeffding's inequality for bounded i.i.d. random variables in $[-1, 1]$ (width $2$),
$$\Pr\left[\frac{1}{L} \sum_{j=1}^L Z_j < b'\right] \le \Pr\left[\frac{1}{L} \sum_{j=1}^L \tilde{Z}_j < \mathbb{E}[\tilde{Z}_1] - \Delta\right] \le \exp\!\left(-\frac{2 L \Delta^2}{2^2}\right) = \exp\!\left(-\frac{L \Delta^2}{2}\right) \le \frac{1}{n^2},$$
contradicting multi-circuit $\mathsf{ExpXEB}_{b', \ell}(\mathcal{P}_3(n))$. Hence $\limsup_{n \to \infty} q_{\mathrm{pl}}(n) \le 1 - \frac{1 - b'}{2} = \frac{1 + b'}{2} < 1$. $\square$

**Remark 2 (Black-Box Sharpness of the Threshold Shift $b = 1 \to b' < 1$).**
Multi-circuit $\mathsf{ExpXEB}_{1, \ell}(\mathcal{P}_3(n))$ strictly at threshold $b = 1$ with failure probability $1/\mathrm{poly}(n)$ (Conjecture 7 of `arXiv:2609.39918` verbatim) cannot black-box rule out a single-round prover $\mathcal{A}$ passing $\mathsf{XEB}_{1, \ell}(f)$ with probability $1 - \varepsilon$ (or even $1 - 1/\log n$): a prover that outputs a tuple achieving exact score $\hat{\chi}_f = 1$ on a $(1 - \varepsilon)$-fraction of circuits (e.g., determined by a $\mathrm{GL}(n, \mathbb{F}_2)$-invariant partition of cubic forms so orbit rerandomization cannot escape the failing set) and score $\hat{\chi}_f = -1$ on the remaining $\varepsilon$-fraction has multi-circuit average $\frac{1}{L}\sum_{j=1}^L Z_j = 1 - 2\varepsilon + O(L^{-1/2}) < 1$ with probability $1 - e^{-\Omega(\varepsilon^2 L)}$. Thus either stating $\mathsf{ExpXEB}$ directly for single-round constant failure probability (Part 2) or allowing a constant threshold $b' < 1$ in multi-circuit $\mathsf{ExpXEB}$ (Part 3) is strictly necessary and sufficient.

---

## 4. Exact Single-Round Second-Moment Concentration and Honest Completeness

In `arXiv:2609.39918` (Lemma 10), completeness of the honest quantum prover was proved only for the multi-circuit average ($L \gg 1$, $\ell = 1$). Because pure quadratic IQP circuits ($h = n$) fail single-round concentration ($\Pr[\chi(p_g, p_g) = 0] \approx 0.4194$ for even $n$), establishing single-round completeness for planted cubic IQP circuits $f \sim \mathcal{P}_3(n, h)$ requires proving concentration of the single-circuit second moment $Z_f \coloneqq 2^n \sum_{x \in \mathbb{F}_2^n} p_f(x)^2 = \chi(p_f, p_f) + 1$.

### Theorem 3 (Exact Second-Moment Identity, Closed-Form Variance, and Single-Round Completeness)
Let $f = f^{(3)} + f^{(2)} + f^{(1)} \in \mathbb{F}_2[x_1, \dots, x_n]$ be any cubic Boolean polynomial with $f(0) = 0$. Define the set of $2$-dimensional radical subspaces of $T^f$,
$$\mathcal{W}_2(f^{(3)}) \coloneqq \bigl\{W \le \mathbb{F}_2^n : \dim W = 2 \text{ and } T^f(\cdot, W, W) \equiv 0\bigr\},$$
and for each $W = \{0, u, v, u+v\} \in \mathcal{W}_2(f^{(3)})$, set $c(W) \coloneqq f^{(3)}(u) + f^{(3)}(v) + f^{(3)}(u+v) \in \mathbb{F}_2$ and $Q^f(W) \coloneqq u^T Q^f v \in \mathbb{F}_2$ (both independent of the choice of ordered basis $(u, v)$ of $W$). Then:
1. **(Exact Algebraic Identity):**
   $$Z_f \coloneqq 2^n \sum_{x \in \mathbb{F}_2^n} p_f(x)^2 = \left(3 - \frac{2}{2^n}\right) + \frac{6}{2^n} \sum_{W \in \mathcal{W}_2(f^{(3)})} (-1)^{c(W) + Q^f(W)}.$$
2. **(Exact Closed-Form Mean and Variance on $\mathcal{P}_3(n, h)$):** For every $n \ge 2$ and every $0 \le h \le n$ (with $\binom{m}{2}_2 = \frac{(2^m - 1)(2^{m-1} - 1)}{3}$ for $m \ge 2$, and $0$ for $m < 2$),
   $$\mathbb{E}_{f \sim \mathcal{P}_3(n, h)}[Z_f] = 3 - 2^{1-n}, \qquad \mathrm{Var}_{f \sim \mathcal{P}_3(n, h)}[Z_f] = \frac{36}{2^{2n}} \left[\binom{h}{2}_2 2^{-(n - h)} + \left(\binom{n}{2}_2 - \binom{h}{2}_2\right) 2^{-(n - 2)}\right].$$
   In particular, for every fixed $0 < \alpha < 1/2$ and $h = \lfloor \alpha n \rfloor$, $\mathrm{Var}_{f \sim \mathcal{P}_3(n, h)}[Z_f] \le 30 \cdot 2^{-n}$.
3. **(Single-Round Completeness):** For $f \sim \mathcal{P}_3(n, h)$ ($0 < \alpha < 1/2$) and $\ell$ i.i.d. samples $s_1, \dots, s_\ell \sim p_f$ from the honest polynomial-time quantum prover $\mathcal{Q}_{\mathrm{honest}}$,
   $$\Pr_{f \sim \mathcal{P}_3(n, h),\, s_1, \dots, s_\ell \sim p_f}\!\bigl[\hat{\chi}_f(s_1, \dots, s_\ell) \ge 1\bigr] \ge 1 - O(\ell^{-1/2}) - O(2^{-n}).$$
   Hence for any growing $\ell = \mathrm{poly}(n)$ (or sufficiently large constant $\ell \ge C/\varepsilon^2$), $\mathcal{Q}_{\mathrm{honest}}$ passes the single-round test with probability $\ge 1 - \varepsilon$ (and $1 - o(1)$ for $\ell = \omega(1)$).

**Proof.**
**(1)** Expanding $p_f(x)^2 = a_f(x)^4$ and summing over $x \in \mathbb{F}_2^n$ enforces $z_1 + z_2 + z_3 + z_4 = 0$:
$$Z_f = 2^{-3n} \sum_{x \in \mathbb{F}_2^n} \sum_{z_1, z_2, z_3, z_4 \in \mathbb{F}_2^n} (-1)^{\sum_{t=1}^4 f(z_t) + x \cdot \sum_{t=1}^4 z_t} = 2^{-2n} \sum_{a, u, v \in \mathbb{F}_2^n} (-1)^{f(a) + f(a+u) + f(a+v) + f(a+u+v)},$$
where we substituted $z_1 = a$, $z_2 = a + u$, $z_3 = a + v$, $z_4 = a + u + v$. By Lemma 4 of `arXiv:2609.39918` (and $f(0) = 0$),
$$f(a) + f(a+u) + f(a+v) + f(a+u+v) = T^f(a, u, v) + f(u) + f(v) + f(u+v) \pmod 2.$$
Moreover, $f^{(1)}(u) + f^{(1)}(v) + f^{(1)}(u+v) = 0$ and $f^{(2)}(u) + f^{(2)}(v) + f^{(2)}(u+v) = u^T Q^f v$. Because $a \mapsto T^f(a, u, v)$ is a linear functional on $\mathbb{F}_2^n$, summing over $a \in \mathbb{F}_2^n$ gives $2^n\,\mathbf{1}[T^f(\cdot, u, v) \equiv 0]$. Thus
$$Z_f = 2^{-n} \sum_{\substack{u, v \in \mathbb{F}_2^n \\ T^f(\cdot, u, v) \equiv 0}} (-1)^{f^{(3)}(u) + f^{(3)}(v) + f^{(3)}(u+v) + u^T Q^f v}.$$
- *Linearly dependent pairs $(u, v)$:* There are $2^n$ pairs with $u = 0$, $2^n - 1$ pairs with $v = 0, u \neq 0$, and $2^n - 1$ pairs with $u = v \neq 0$. On every such pair, $T^f(\cdot, u, v) \equiv 0$, $f^{(3)}(u) + f^{(3)}(v) + f^{(3)}(u+v) = 0$, and $u^T Q^f v = 0$ (as $Q^f$ is alternating). Their combined contribution is $(3 \cdot 2^n - 2)/2^n = 3 - 2^{1-n}$.
- *Linearly independent pairs $(u, v)$:* Each $2$-dimensional subspace $W \in \mathcal{W}_2(f^{(3)})$ has exactly $(2^2 - 1)(2^2 - 2) = 6$ ordered bases $(u, v)$. For all six ordered bases of $W$, $\{u, v, u+v\} = W \setminus \{0\}$ (so $c(W)$ is well-defined) and $u \wedge v \in \bigwedge^2 \mathbb{F}_2^n$ is invariant (so $u^T Q^f v = \langle Q^f, u \wedge v \rangle = Q^f(W)$ is well-defined). Summing over $W \in \mathcal{W}_2(f^{(3)})$ yields (1).

**(2)** Condition on $(f^{(3)}, V)$. As proved in Section 2.2 of `arXiv:2609.39918`, $Q^f$ is uniformly random over alternating $n \times n$ binary matrices and independent of $(f^{(3)}, V)$. For every $W \in \mathcal{W}_2(f^{(3)})$, $u \wedge v \neq 0$ in $\bigwedge^2 \mathbb{F}_2^n$, so $\mathbb{E}_{Q^f}[(-1)^{Q^f(W)}] = 0$, giving $\mathbb{E}_{Q^f}[Z_f \mid f^{(3)}] = 3 - 2^{1-n}$ identically. Moreover, distinct $2$-dimensional subspaces $W \neq W'$ have distinct nonzero wedge products $u \wedge v \neq u' \wedge v'$ over $\mathbb{F}_2$, so $\mathbb{E}_{Q^f}[(-1)^{Q^f(W) + Q^f(W')}] = 0$. Therefore,
$$\mathrm{Var}_{Q^f}\bigl[Z_f \mid f^{(3)}\bigr] = \frac{36}{2^{2n}} \bigl|\mathcal{W}_2(f^{(3)})\bigr|.$$
Since $\mathbb{E}_{Q^f}[Z_f \mid f^{(3)}]$ is constant, the law of total variance gives $\mathrm{Var}_{f \sim \mathcal{P}_3(n, h)}[Z_f] = \frac{36}{2^{2n}} \mathbb{E}_{f^{(3)}}[|\mathcal{W}_2(f^{(3)})|]$.

To evaluate $\mathbb{E}_{f^{(3)}}[|\mathcal{W}_2(f^{(3)})|]$, fix the planted subspace $V$ of dimension $h$ (by $\mathrm{GL}(n, \mathbb{F}_2)$-symmetry, $T^f$ is uniform among alternating trilinear forms vanishing on $V^3$). Fix any $2$-dimensional subspace $W = \operatorname{span}\{u, v\}$:
- If $W \subseteq V$ ($\binom{h}{2}_2$ subspaces): extend $\{u, v\}$ to a basis $w_1, \dots, w_h$ of $V$ and then to a basis $w_1, \dots, w_n$ of $\mathbb{F}_2^n$. Then $T^f(w_k, u, v) = 0$ holds automatically for $k \le h$, while $\{T^f(w_k, u, v)\}_{k = h+1}^n$ are $n - h$ independent uniform bits, giving $\Pr[W \in \mathcal{W}_2(f^{(3)})] = 2^{-(n - h)}$.
- If $W \not\subseteq V$ ($\binom{n}{2}_2 - \binom{h}{2}_2$ subspaces): pick $u \notin V$, extend $W \cap V$ to a basis $w_1, \dots, w_h$ of $V$, set $w_{h+1} = u$, and extend (including $v$ if $W \cap V = \{0\}$) to a basis $w_1, \dots, w_n$ of $\mathbb{F}_2^n$. Because $u = w_{h+1}$ lies outside $V$, none of the $n - 2$ triples $\{w_k, u, v\}$ ($w_k \notin \{u, v\}$) lies inside $V$, so $\{T^f(w_k, u, v)\}_{w_k \notin \{u, v\}}$ are $n - 2$ independent uniform bits, giving $\Pr[W \in \mathcal{W}_2(f^{(3)})] = 2^{-(n - 2)}$.

Linearity of expectation yields the exact variance formula. For $h = \lfloor \alpha n \rfloor$ with $0 < \alpha < 1/2$, we have $\binom{h}{2}_2 \le 2^{2h}/6$, $\binom{n}{2}_2 \le 2^{2n}/6$, and $3(n - h) > \frac{3}{2}n > n$, so
$$\mathrm{Var}_{f \sim \mathcal{P}_3(n, h)}[Z_f] \le 6 \cdot 2^{-3(n - h)} + 24 \cdot 2^{-n} \le 30 \cdot 2^{-n}.$$

**(3)** By (2) and Chebyshev's inequality, for $n \ge 4$ (so $3 - 2^{1-n} \ge 2.75$),
$$\Pr_{f \sim \mathcal{P}_3(n, h)}[\chi(p_f, p_f) < 1.5] = \Pr[Z_f < 2.5] \le \frac{30 \cdot 2^{-n}}{(0.25)^2} = O(2^{-n}).$$
Furthermore, by Lemma 5 of `arXiv:2609.39918`, $\mathbb{E}_{f \sim \mathcal{P}_3(n, h)}[2^{2n}\sum_x p_f(x)^3] = 2^{3n}\mathbb{E}[p_f(0)^3] = 15 + o(1)$. By Markov's inequality, $\Pr_f[2^{2n}\sum_x p_f(x)^3 > \sqrt{\ell}] \le (15 + o(1))\ell^{-1/2}$. Conditioned on a circuit $f$ satisfying both $\chi(p_f, p_f) \ge 1.5$ and $\mathrm{Var}_{X \sim p_f}[2^n p_f(X) - 1] \le 2^{2n}\sum_x p_f(x)^3 \le \sqrt{\ell}$, Chebyshev's inequality on the empirical average $\hat{\chi}_f(s_1, \dots, s_\ell)$ gives
$$\Pr_{s_1, \dots, s_\ell \sim p_f}[\hat{\chi}_f(s_1, \dots, s_\ell) < 1 \mid f] \le \frac{\sqrt{\ell}/\ell}{(0.5)^2} = 4\ell^{-1/2}.$$
A union bound yields $\Pr[\hat{\chi}_f(s_1, \dots, s_\ell) \ge 1] \ge 1 - (19 + o(1))\ell^{-1/2} - O(2^{-n})$. $\square$

---

## 5. Quantum Single-Round Entropy Certification: Sharp Dichotomy

We now resolve the quantum entropy half of **PC-013560**, establishing BOTH (i) why the literal hypothesis of **polynomial-time** (or any $2^{o(n)}$-time) quantum indistinguishability is provably insufficient for any prover-black-box reduction (Theorem 4), and (ii) a complete, constant-tight derivation of $H(s_1, \dots, s_\ell \mid f)_{\mathcal{P}_3(n, h)} = \Omega(n)$ once quantum indistinguishability holds up to $O(2^{n/2}\mathrm{poly}(n))$ quantum time (Theorem 5).

### 5.1 Formal Prover-Black-Box Obstruction under $2^{o(n)}$-Time Quantum Indistinguishability

A *prover-black-box reduction* from single-round entropy certification on $\mathcal{P}_3(n, h)$ to $\mathsf{LLHA}_B(\mathcal{P}_3(n))$, $\mathsf{ExpXEB}(\mathcal{P}_3(n))$, classical $o(2^n)$-time indistinguishability, and $T_Q(n)$-time quantum indistinguishability takes classical-input/classical-output oracle access to any quantum prover channel $\mathcal{Q} : f \mapsto S \in (\mathbb{F}_2^n)^\ell$ passing $\mathsf{XEB}_{1,\ell}(f)$ on $\mathcal{P}_3(n, h)$ with probability $\ge 1 - \varepsilon$ and low entropy $H(\mathcal{Q}(f) \mid f)_{\mathcal{P}_3(n, h)} = o(n)$, and uses $\mathcal{Q}$ to construct either:
- (R1) a $\mathsf{QCAMTIME}(2^B n^{O(1)})/\mathsf{q}(2^B n^{O(1)})$ protocol $\mathcal{R}_1^{\mathcal{Q}}$ solving $\mathsf{LLQSV}(\mathcal{P}_3(n))$ (instance-preserving, i.e., querying $\mathcal{Q}$ on the $M = 2^{3n}$ input circuits $f_i$ of the $\mathsf{LLQSV}$ list, as in Aaronson–Hung `arXiv:2303.01625`), or
- (R2) a quantum distinguisher $\mathcal{R}_2^{\mathcal{Q}}$ running in time $T_Q(n)$ (making at most $q \le T_Q(n)$ queries to $\mathcal{Q}$) that distinguishes $\mathcal{P}_3(n, h)$ from $\mathcal{P}_3(n)$ with nonnegligible advantage.

*(Note: Classical reductions for $\mathsf{ExpXEB}$ or $o(2^n)$-time classical indistinguishability cannot execute a general polynomial-time quantum prover $\mathcal{Q}$ on $\mathrm{poly}(n)$ qubits; formally, gating $\mathcal{Q}(f)$ behind a $3n$-bit Simon's problem $g_f$ makes $\mathcal{Q}$ executable in $O(n^3)$ quantum time while any $o(2^n)$-time classical algorithm finds the secret period $s_f$ with probability at most $O(2^{2n}/2^{3n}) = O(2^{-n})$.)*

### Theorem 4 (Exact Prover-Black-Box Obstruction for $T_Q(n) = 2^{o(n)}$)
Fix $0 < \alpha < 1/2$, $h = \lfloor \alpha n \rfloor$, $\ell = \mathrm{poly}(n)$ growing with $n$, and $B = \Theta(n) < n$. Assume $\mathsf{LLHA}_B(\mathcal{P}_3(n))$ and $T_Q(n)$-time quantum indistinguishability of $\mathcal{P}_3(n, h)$ vs $\mathcal{P}_3(n)$.
1. **(Adaptive Entropy-Collapse Barrier for ALL $T_Q(n) = 2^{o(n)}$):** Let $T_Q(n) = 2^{o(n)}$ be any subexponential time bound (in particular $T_Q(n) = \mathrm{poly}(n)$), and set $k(n) \coloneqq 2\lceil \log_2 T_Q(n) \rceil + \lceil \log_2^2 n \rceil = o(n)$. Then there exists a prover channel $\mathcal{Q}_{\mathrm{coll}}$ such that:
   - $\Pr_{f \sim \mathcal{P}_3(n, h)}[\hat{\chi}_f(\mathcal{Q}_{\mathrm{coll}}(f)) \ge 1] \ge 1 - O(\ell^{-1/2}) = 1 - o(1)$,
   - $H(\mathcal{Q}_{\mathrm{coll}}(f) \mid f)_{\mathcal{P}_3(n, h)} \le k(n) = o(n)$ (in fact $H(\mathcal{Q}_{\mathrm{coll}}(f)) \le k(n)$ pointwise for every $f \in \mathrm{supp}(\mathcal{P}_3(n, h))$),
   - for *every* (even adaptive, computationally unbounded) algorithm $\mathcal{R}_2$ making at most $q \le T_Q(n)$ queries to the prover channel,
     $$\mathrm{TV}\!\left(\mathrm{out}(\mathcal{R}_2^{\mathcal{Q}_{\mathrm{coll}}}),\, \mathrm{out}(\mathcal{R}_2^{\mathcal{Q}_{\mathrm{honest}}})\right) \le \binom{q}{2} 2^{-k(n)} \le \frac{1}{2 \, n^{\log_2 n}} = \mathrm{negl}(n),$$
     so no $T_Q(n)$-time quantum distinguisher $\mathcal{R}_2^{\mathcal{Q}_{\mathrm{coll}}}$ achieves nonnegligible advantage between $\mathcal{P}_3(n, h)$ and $\mathcal{P}_3(n)$, and
   - for *every* instance-preserving $\mathsf{QCAMTIME}(2^B n^{O(1)})/\mathsf{q}(2^B n^{O(1)})$ reduction $\mathcal{R}_1^{\mathcal{Q}}$ on $\mathsf{LLQSV}(\mathcal{P}_3(n))$, replacing $\mathcal{Q}_{\mathrm{coll}}$ with the standalone polynomial-time quantum circuit $\mathcal{Q}_{\mathrm{honest}}$ changes the acceptance probability by at most $2^{-\Omega(n^3)}$, so $\mathcal{R}_1^{\mathcal{Q}_{\mathrm{coll}}}$ cannot solve $\mathsf{LLQSV}(\mathcal{P}_3(n))$ under $\mathsf{LLHA}_B(\mathcal{P}_3(n))$.
2. **(Zero-Entropy XEB-Transfer Barrier under Polynomial-Time Quantum Indistinguishability):** When $T_Q(n) = \mathrm{poly}(n)$, there exists a deterministic prover channel $\mathcal{Q}_0$ with **zero entropy** $H(\mathcal{Q}_0(f) \mid f)_{\mathcal{P}_3(n, h)} = 0$ that passes $\mathsf{XEB}_{1, \ell}(f)$ on $\mathcal{P}_3(n, h)$ with probability $1 - o(1)$, yet neither breaks $\mathsf{LLHA}_B(\mathcal{P}_3(n))$ via any instance-preserving $\mathsf{QCAMTIME}(2^B n^{O(1)})/\mathsf{q}(2^B n^{O(1)})$ reduction nor yields a single-instance polynomial-time quantum distinguisher (querying $\mathcal{Q}_0$ any polynomial number of times on the challenge $f$) between $\mathcal{P}_3(n, h)$ and $\mathcal{P}_3(n)$.

**Proof.**
**(1) Construction and Analysis of $\mathcal{Q}_{\mathrm{coll}}$:**
Sample a random codebook family $\mathcal{C} \sim \mathcal{D}_{\mathrm{coll}}$ by independently drawing, for each cubic polynomial $f$ with $\alpha(f) \ge h$, a list $\mathcal{C}_f = (Y_{f, 1}, \dots, Y_{f, 2^{k(n)}})$ of $2^{k(n)}$ i.i.d. tuples from $p_f^{\otimes \ell}$. Given $\mathcal{C}$, define the randomized prover channel $\mathcal{Q}_{\mathrm{coll}}(\mathcal{C})$ on input $f$:
- If $\alpha(f) \ge h$: draw $j \leftarrow \{1, \dots, 2^{k(n)}\}$ uniformly at random and output $Y_{f, j}$.
- If $\alpha(f) < h$: output a fresh sample $Y \leftarrow p_f^{\otimes \ell}$ (identical to $\mathcal{Q}_{\mathrm{honest}}(f)$).

*Pass probability and entropy:* Every $f \in \mathrm{supp}(\mathcal{P}_3(n, h))$ satisfies $\alpha(f) \ge h$, so $\mathcal{Q}_{\mathrm{coll}}(\mathcal{C})(f)$ is supported on at most $2^{k(n)}$ outcomes, whence $H(\mathcal{Q}_{\mathrm{coll}}(\mathcal{C})(f)) \le \log_2(2^{k(n)}) = k(n) = o(n)$ pointwise for every $\mathcal{C}$. Averaged over $\mathcal{C} \sim \mathcal{D}_{\mathrm{coll}}$, the marginal output distribution on each $f$ is $p_f^{\otimes \ell}$, so by Theorem 3(3), $\mathbb{E}_{\mathcal{C}}[q_{\mathrm{coll}}(\mathcal{C})] = q_{\mathrm{honest}}(n) \ge 1 - O(\ell^{-1/2})$. By Hoeffding's inequality over the $2^{k(n)}$ i.i.d. draws in each $\mathcal{C}_f$, $\Pr_{\mathcal{C}}[q_{\mathrm{coll}}(\mathcal{C}) < q_{\mathrm{honest}}(n) - 2^{-k(n)/4}] \le 2^{-\Omega(2^{k(n)/2})}$.

*Indistinguishability from $\mathcal{Q}_{\mathrm{honest}}$:* Fix any (possibly adaptive, computationally unbounded) algorithm $\mathcal{R}_2$ making at most $q \le T_Q(n)$ queries $f'_1, \dots, f'_q$ to the prover channel. Couple $\mathcal{R}_2^{\mathcal{Q}_{\mathrm{coll}}(\mathcal{C})}$ (averaged over $\mathcal{C} \sim \mathcal{D}_{\mathrm{coll}}$) with $\mathcal{R}_2^{\mathcal{Q}_{\mathrm{honest}}}$ by lazily sampling $Y_{f', j} \sim p_{f'}^{\otimes \ell}$ the first time index $j \in [2^{k(n)}]$ is drawn on polynomial $f'$ (when $\alpha(f') \ge h$). Let $E_{\mathrm{coll}}$ be the event that two queries to the same polynomial $f'$ (with $\alpha(f') \ge h$) draw the same index $j \in [2^{k(n)}]$. Because each draw is uniform on $[2^{k(n)}]$ and independent of all previous draws and outputs, a union bound over all $\binom{q}{2}$ pairs of queries gives
$$\Pr[E_{\mathrm{coll}}] \le \binom{q}{2} 2^{-k(n)} \le \frac{T_Q(n)^2}{2 \cdot T_Q(n)^2 \, n^{\log_2 n}} = \frac{1}{2 \, n^{\log_2 n}} = \mathrm{negl}(n).$$
Conditioned on $\neg E_{\mathrm{coll}}$, every returned tuple is a fresh independent sample from $p_{f'}^{\otimes \ell}$, identically distributed to $\mathcal{Q}_{\mathrm{honest}}$ regardless of how $f'_1, \dots, f'_q$ were chosen. Hence $\mathrm{TV}(\mathrm{out}(\mathcal{R}_2^{\mathcal{Q}_{\mathrm{coll}}}), \mathrm{out}(\mathcal{R}_2^{\mathcal{Q}_{\mathrm{honest}}})) \le \Pr[E_{\mathrm{coll}}] = \mathrm{negl}(n)$. Because $\mathcal{Q}_{\mathrm{honest}}$ is implementable in polynomial quantum time, any $T_Q(n)$-time quantum distinguisher $\mathcal{R}_2^{\mathcal{Q}_{\mathrm{honest}}}$ has negligible advantage under $T_Q(n)$-time quantum indistinguishability, and therefore $\mathcal{R}_2^{\mathcal{Q}_{\mathrm{coll}}}$ also has negligible advantage. By Markov's inequality and Borel–Cantelli over countably many Turing machines (or for any given finite family of reductions), there exists a fixed codebook $\mathcal{C}$ achieving both high pass probability and negligible distinguishing advantage.

*Impossibility of breaking $\mathsf{LLHA}_B(\mathcal{P}_3(n))$:* In an $\mathsf{LLQSV}(\mathcal{P}_3(n))$ instance $\{(f_1, s_1), \dots, (f_M, s_M)\}$ with $M = 2^{3n}$ and $f_i \stackrel{\text{i.i.d.}}{\sim} \mathcal{P}_3(n)$, the union bound of Lemma 6 of `arXiv:2609.39918` gives, for $h = \lfloor \alpha n \rfloor$,
$$\Pr_{f \sim \mathcal{P}_3(n)}[\alpha(f) \ge h] \le 2^{h(n - h) + 2 - \binom{h}{3}} = 2^{-\Omega(n^3)}.$$
By a union bound over $M = 2^{3n}$ circuits, with probability at least $1 - 2^{3n} \cdot 2^{-\Omega(n^3)} = 1 - 2^{-\Omega(n^3)}$, **every** $f_i$ in the $\mathsf{LLQSV}(\mathcal{P}_3(n))$ list satisfies $\alpha(f_i) < h$, on which $\mathcal{Q}_{\mathrm{coll}}(\mathcal{C})(f_i) \equiv \mathcal{Q}_{\mathrm{honest}}(f_i)$ identically! Replacing oracle calls to $\mathcal{Q}_{\mathrm{coll}}$ with the polynomial-time quantum circuit $\mathcal{Q}_{\mathrm{honest}}$ converts any instance-preserving $\mathsf{QCAMTIME}(2^B n^{O(1)})/\mathsf{q}(2^B n^{O(1)})$ protocol $\mathcal{R}_1^{\mathcal{Q}_{\mathrm{coll}}}$ into a standalone protocol solving $\mathsf{LLQSV}(\mathcal{P}_3(n))$ with the same time and advice (up to a $\mathrm{poly}(n)$ factor), contradicting $\mathsf{LLHA}_B(\mathcal{P}_3(n))$.

**(2) Construction and Analysis of $\mathcal{Q}_0$:**
Sample $K \leftarrow \{0,1\}^{\ell n}$ uniformly and, for each $f$ with $\alpha(f) \ge h$, independently sample $X^*(f) \leftarrow p_f^{\otimes \ell}$. Define the deterministic channel $\mathcal{Q}_0(f) = X^*(f)$ if $\alpha(f) \ge h$ and $\mathcal{Q}_0(f) = K$ if $\alpha(f) < h$.
- Pointwise on every $f \in \mathrm{supp}(\mathcal{P}_3(n, h))$, $\mathcal{Q}_0(f)$ is deterministic, so $H(\mathcal{Q}_0(f) \mid f)_{\mathcal{P}_3(n, h)} = 0$, while passing $\mathsf{XEB}_{1, \ell}(f)$ with expected probability $q_{\mathrm{honest}}(n) \ge 1 - O(\ell^{-1/2})$.
- On $\mathsf{LLQSV}(\mathcal{P}_3(n))$, outside probability $2^{-\Omega(n^3)}$, every list circuit $f_i$ has $\alpha(f_i) < h$, so $\mathcal{Q}_0(f_i) = K$ identically. Supplying the $\ell n$-bit string $K$ as classical advice ($O(\ell n) \ll 2^B n^{O(1)}$) allows any instance-preserving $\mathsf{QCAMTIME}(2^B n^{O(1)})/\mathsf{q}(2^B n^{O(1)})$ protocol $\mathcal{R}_1^{\mathcal{Q}_0}$ to run without $\mathcal{Q}_0$, contradicting $\mathsf{LLHA}_B(\mathcal{P}_3(n))$.
- For any single-instance polynomial-time quantum distinguisher $\mathcal{R}_2^{\mathcal{Q}_0}(f)$ (making any $\mathrm{poly}(n)$ queries on the challenge $f$, which all return the same cached value), consider three hybrids:
  - *Hybrid 0:* $f \sim \mathcal{P}_3(n, h)$, cached answer $X^*(f) \sim p_f^{\otimes \ell}$.
  - *Hybrid 1:* $f \sim \mathcal{P}_3(n)$, cached answer $X^*(f) \sim p_f^{\otimes \ell}$.
  - *Hybrid 2:* $f \sim \mathcal{P}_3(n)$, cached answer $K \sim U_n^{\otimes \ell}$.
  Hybrids 0 and 1 are indistinguishable to $\mathcal{R}_2$ under polynomial-time quantum indistinguishability of $\mathcal{P}_3(n, h)$ vs $\mathcal{P}_3(n)$, because a polynomial-time quantum distinguisher can itself run $H^{\otimes n} C_f H^{\otimes n}|0^n\rangle$ $\ell$ times to generate and cache $X^*(f)$. Hybrids 1 and 2 are indistinguishable to $\mathcal{R}_2$ under $\mathsf{LLHA}_B(\mathcal{P}_3(n))$: if $\mathcal{R}_2$ achieved nonnegligible advantage $\delta(n) = 1/\mathrm{poly}(n)$ between $(f, p_f^{\otimes \ell})$ and $(f, U_n^{\otimes \ell})$, a standard $\ell$-step hybrid (replacing one coordinate $j \in [\ell]$ at a time while generating the remaining ideal coordinates via $C_f$ in polynomial quantum time) would yield a polynomial-time quantum distinguisher between $(f, s \sim p_f)$ and $(f, u \sim U_n)$ with advantage $\ge \delta(n)/\ell$; repeating $O(\ell^2 \delta^{-2})$ times on fresh entries of an $\mathsf{LLQSV}(\mathcal{P}_3(n))$ list would place $\mathsf{LLQSV}(\mathcal{P}_3(n)) \in \mathsf{BQP} \subseteq \mathsf{QCAMTIME}(2^B n^{O(1)})/\mathsf{q}(2^B n^{O(1)})$, contradicting $\mathsf{LLHA}_B(\mathcal{P}_3(n))$. $\square$

---

### 5.2 Complete Single-Round Quantum Entropy Certification under $O(2^{n/2}\mathrm{poly}(n))$-Time Quantum Indistinguishability

Theorem 4 proves that **genuinely exponential $2^{\Omega(n)}$-time quantum indistinguishability** is black-box necessary to certify linear entropy $H(s_1, \dots, s_\ell \mid f)_{\mathcal{P}_3(n, h)} = \Omega(n)$. We now prove that $O(2^{n/2}\mathrm{poly}(n))$-time (polynomial-space) quantum indistinguishability — matching the exponential quantum hardness of $\mathsf{PlantedIndSp}$ conjectured in Section 2.2 of `arXiv:2609.39918` — is **completely sufficient** and recovers the exact leading constant $\frac{B}{2}(1 - 2\varepsilon - o(1))$ without assuming $\mathsf{LLHA}_B(\mathcal{P}_3(n, h))$.

### Lemma 2 (Duplicate-Safe Single-Round Min-Entropy on $\mathcal{P}_3(n)$ from $\mathsf{LLHA}_B(\mathcal{P}_3(n))$)
Assume $\mathsf{LLHA}_B(\mathcal{P}_3(n))$ with $B = \Theta(n) < n$. Let $b(n) \in [1/2, 1]$ (possibly $b(n) = 1 - o(1)$), and let $\mathcal{Q}$ be any polynomial-time quantum prover that, given $f \sim \mathcal{P}_3(n)$, outputs $S = (s_1, \dots, s_\ell) \in (\mathbb{F}_2^n)^\ell$ ($\ell = \mathrm{poly}(n)$, duplicates permitted) satisfying $\hat{\chi}_f(S) \ge b(n)$ with probability at least $q(n)$. Then
$$\Pr_{f \sim \mathcal{P}_3(n)}\!\bigl[H_{\min}(\mathcal{Q}(f)) \ge B/2\bigr] \ge \frac{(b(n) + 1) q(n) - 1}{b(n)} - n^{-\omega(1)}.$$

**Proof.**
We refine Section 5.2 of Aaronson–Hung (`arXiv:2303.01625`, Theorem 5.8 and Corollary 5.9) with uniform random-index selection to handle arbitrary duplicate bitstrings in $S = (s_1, \dots, s_\ell)$. Let $G_\tau(f) \coloneqq \mathbf{1}[\max_d \Pr[\mathcal{Q}(f) = d] \ge \tau \cdot 2^{-B/2}]$, $p(\tau) \coloneqq \Pr_{f \sim \mathcal{P}_3(n)}[G_\tau(f)]$, and $V_b(f, O) \coloneqq \mathbf{1}[\frac{1}{\ell}\sum_{j=1}^\ell 2^n p_f(O_j) \ge b + 1]$. For $f \sim \mathcal{P}_3(n)$, $O \sim \mathcal{Q}(f)$, $j \leftarrow [\ell]$ uniform, and $s \in \mathbb{F}_2^n$ (drawn from $p_f$ in the YES case and $U_n$ in the NO case), define
$$\mu_1(\tau) \coloneqq \Pr_{f, O, j, s \sim p_f}\bigl[G_\tau(f) \wedge (s = O_j)\bigr], \qquad \mu_0(\tau) \coloneqq \Pr_{f, O, j, s \sim U_n}\bigl[G_\tau(f) \wedge (s = O_j)\bigr].$$
- In the NO case, $s \sim U_n$ is independent of $(f, O, j)$, so $\Pr_{s \sim U_n}[s = O_j \mid f, O, j] = 2^{-n}$ identically (even when $O$ contains duplicates), giving $\mu_0(\tau) = 2^{-n} p(\tau)$.
- In the YES case, conditioned on $G_\tau(f) \wedge V_b(f, O)$,
  $$\Pr_{s \sim p_f,\, j \sim [\ell]}[s = O_j \mid f, O] = \frac{1}{\ell} \sum_{j=1}^\ell p_f(O_j) \ge \frac{b + 1}{2^n},$$
  regardless of whether $O_1, \dots, O_\ell$ are distinct! By a union bound, $\Pr[G_\tau(f) \wedge V_b(f, O)] \ge p(\tau) + q - 1$, giving $\mu_1(\tau) \ge \frac{b + 1}{2^n}(p(\tau) + q - 1)$.

Hence for every $\tau \in [0, 1]$,
$$\frac{\mu_1(\tau)}{\mu_0(\tau)} \ge (b + 1)\frac{p(\tau) + q - 1}{p(\tau)} \ge (b + 1)\frac{p(1) + q - 1}{p(1)},$$
where monotonicity of $(p(\tau) + q - 1)/p(\tau)$ follows because $p(\tau)$ is non-increasing in $\tau$ (Lemma 5.4 of `arXiv:2303.01625`). If $p(1) > \frac{b+1}{b}(1 - q) + \delta$ for some $\delta = 1/\mathrm{poly}(n)$, then $\frac{\mu_1(\tau)}{\mu_0(\tau)} \ge 1 + \frac{b}{p(1)}\delta \ge 1 + \frac{\delta}{2}$ (since $b(n) \ge 1/2$). By the telescoping discretization (Lemma 5.5 of `arXiv:2303.01625`), for $T = \lceil 16\delta^{-1}\ln(2^n/\delta) \rceil = \mathrm{poly}(n)$ there exists $j^* \in [T]$ with $\tau^* = \frac{1}{2} + \frac{j^*}{T}$ satisfying $\mu_1(\tau^*) \ge (1 + \delta/4)\mu_0(\tau^* - 1/T)$.

In the resulting $\mathsf{QCAMTIME}(2^B n^{O(1)})/O(n)$ protocol for $\mathsf{LLQSV}(\mathcal{P}_3(n))$ on $M = 2^{3n}$ tuples $(f_i, s_i)$, Arthur receives $(T, j^*, R)$ as $O(n)$-bit advice, sends a pairwise-independent hash $h : [M] \to [R]$ and $y \leftarrow [R]$, receives $(i, d)$ from Merlin, draws $K + 1$ independent samples $d_1, \dots, d_K, O \leftarrow \mathcal{Q}(f_i)$ (with $K = \lceil 4 T^2 2^B n \rceil$) and uniform $j \leftarrow [\ell]$, and accepts iff $\frac{1}{K}|\{t : d_t = d\}| \ge (\tau^* - \frac{1}{2T})2^{-B/2}$, $s_i = O_j$, and $h(i) = y$. Because $M \mu_0(\tau^*)^2 = 2^{3n} (2^{-n} p(\tau^*))^2 = 2^n p(\tau^*)^2 \ge 2^n \delta^2 / 4$, the Hoeffding and Goldwasser–Sipser bounds (Lemmas 5.6–5.7 and Theorem 5.8 of `arXiv:2303.01625`) hold verbatim with error $2^{-\Omega(2^n)}$, solving $\mathsf{LLQSV}(\mathcal{P}_3(n))$ in $\mathsf{QCAMTIME}(2^B n^{O(1)})/O(n)$ and contradicting $\mathsf{LLHA}_B(\mathcal{P}_3(n))$. Hence $p(1) \le \frac{b+1}{b}(1 - q) + n^{-\omega(1)}$, so $\Pr[H_{\min}(\mathcal{Q}(f)) \ge B/2] = 1 - p(1) \ge \frac{(b+1)q - 1}{b} - n^{-\omega(1)}$. $\square$

### Theorem 5 (Single-Round Quantum Entropy Certification for $\mathcal{P}_3(n, h)$)
Fix $0 < \alpha < 1/2$, $h = \lfloor \alpha n \rfloor$, $\ell = \mathrm{poly}(n)$, and $\varepsilon \in (0, 1/2)$. Assume:
1. $\mathsf{LLHA}_B(\mathcal{P}_3(n))$ for $B = \Theta(n) < n$, and
2. **Sub-Grover Quantum Indistinguishability:** no polynomial-space quantum algorithm running in time $O(2^{n/2}\mathrm{poly}(n))$ distinguishes $\mathcal{P}_3(n, h)$ from $\mathcal{P}_3(n)$ with nonnegligible advantage.

Then for *every* polynomial-time quantum prover $\mathcal{Q}$ that, given $f \sim \mathcal{P}_3(n, h)$, outputs $S = (s_1, \dots, s_\ell)$ passing single-round $\mathsf{XEB}_{1, \ell}(f)$ with probability at least $1 - \varepsilon$:
$$\Pr_{f \sim \mathcal{P}_3(n, h)}\!\left[H_2(\mathcal{Q}(f)) > \frac{B}{2} - 3\log_2 n\right] \ge 1 - 2\varepsilon - o(1),$$
and consequently
$$H(s_1, \dots, s_\ell \mid f)_{\mathcal{P}_3(n, h)} \ge \frac{B}{2}\bigl(1 - 2\varepsilon - o(1)\bigr) = \Omega(n).$$

**Proof.**
We execute a three-stage polynomial-space reduction.

**Stage 1 (XEB Transfer $\mathcal{P}_3(n, h) \to \mathcal{P}_3(n)$ via Quantum Amplitude Estimation).**
Set $\eta \coloneqq 1/\ln n$ (for $n \ge e^{12}$, so $0 < \eta \le 1/12$) and $M \coloneqq \lceil 4\pi \cdot 2^{n/2} / \eta \rceil = O(2^{n/2} \log n)$. Define the quantum distinguisher $\mathcal{D}_{\mathrm{XEB}}(f)$:
1. Run $\mathcal{Q}(f)$ in $\mathrm{poly}(n)$ quantum time to obtain $S = (s_1, \dots, s_\ell)$.
2. For each $i \in [\ell]$, run the Brassard–Høyer–Mosca–Tapp Quantum Amplitude Estimation algorithm (`quant-ph/0005055`, Theorem 12) with $M$ Grover iterates on the state-preparation unitary $U_f = H^{\otimes n} C_f H^{\otimes n}$ and target indicator $\mathbf{1}[x = s_i]$, independently $t = \lceil 40 n \rceil$ times, and let $\tilde{p}_i$ be the median estimate.
3. Compute $\tilde{P} \coloneqq \frac{1}{\ell} \sum_{i=1}^\ell 2^n \tilde{p}_i$ and output $1$ iff $\tilde{P} \ge 2 - 3\eta$.

Each call to $U_f$ and $U_f^\dagger$ uses $O(n^3)$ gates and $O(n)$ qubits, so $\mathcal{D}_{\mathrm{XEB}}$ runs in quantum time $O(\ell \cdot n \cdot M \cdot n^3) = O(2^{n/2}\mathrm{poly}(n))$ and polynomial space $O(n + \log M + \ell n) = \mathrm{poly}(n)$.

By BHMT Theorem 12 (`quant-ph/0005055`, $k = 1$), each individual run yields an estimate $\hat{p}$ of $p_i = p_f(s_i)$ satisfying
$$|\hat{p} - p_i| \le \frac{2\pi \sqrt{p_i(1 - p_i)}}{M} + \frac{\pi^2}{M^2} \le \frac{2\pi \sqrt{p_i}}{M} + \frac{\pi^2}{M^2}$$
with probability at least $8/\pi^2 > 0.81$. By Hoeffding's inequality over $t = \lceil 40 n \rceil$ independent runs, the median $\tilde{p}_i$ satisfies the same bound with probability at least $1 - \exp(-2t(8/\pi^2 - 1/2)^2) \ge 1 - 2^{-2n}$. Multiplying by $2^n$, using $M \ge 4\pi \cdot 2^{n/2}/\eta$ and the AM–GM inequality $\sqrt{2^n p_i} \le \frac{1}{2}(2^n p_i + 1)$, we obtain for every $i \in [\ell]$:
$$2^n |\tilde{p}_i - p_i| \le \frac{\eta}{2}\sqrt{2^n p_i} + \frac{\eta^2}{16} \le \frac{\eta}{4}(2^n p_i + 1) + \frac{\eta}{16} \le \eta\bigl(2^n p_i + 1\bigr).$$
Let $E_{\mathrm{QAE}}$ be the event that this bound holds for all $i \in [\ell]$; by a union bound, $\Pr[E_{\mathrm{QAE}}] \ge 1 - \ell \cdot 2^{-2n}$. Setting $\bar{P} \coloneqq \frac{1}{\ell}\sum_{i=1}^\ell 2^n p_i = \hat{\chi}_f(S) + 1 \ge 0$, on $E_{\mathrm{QAE}}$ we have $|\tilde{P} - \bar{P}| \le \eta(\bar{P} + 1)$, which implies:
- If $\hat{\chi}_f(S) \ge 1$ (so $\bar{P} \ge 2$), then $\tilde{P} \ge (1 - \eta)\bar{P} - \eta \ge 2 - 3\eta$, so $\mathcal{D}_{\mathrm{XEB}}$ outputs $1$.
- If $\mathcal{D}_{\mathrm{XEB}}$ outputs $1$ ($\tilde{P} \ge 2 - 3\eta$), then $(1 + \eta)\bar{P} + \eta \ge 2 - 3\eta$, so $\bar{P} \ge \frac{2 - 4\eta}{1 + \eta} \ge 2 - 6\eta$ (since $(2 - 6\eta)(1 + \eta) = 2 - 4\eta - 6\eta^2 \le 2 - 4\eta$), hence $\hat{\chi}_f(S) \ge 1 - 6\eta$.

Therefore, on $f \sim \mathcal{P}_3(n, h)$, $\Pr[\mathcal{D}_{\mathrm{XEB}}(f) = 1] \ge 1 - \varepsilon - \ell \cdot 2^{-2n}$. By $O(2^{n/2}\mathrm{poly}(n))$-time quantum indistinguishability, $\Pr_{f \sim \mathcal{P}_3(n)}[\mathcal{D}_{\mathrm{XEB}}(f) = 1] \ge 1 - \varepsilon - \mathrm{negl}(n)$, and therefore
$$q_{\mathrm{un}} \coloneqq \Pr_{f \sim \mathcal{P}_3(n),\, S \leftarrow \mathcal{Q}(f)}\!\bigl[\hat{\chi}_f(S) \ge 1 - 6\eta\bigr] \ge 1 - \varepsilon - \mathrm{negl}(n).$$
*(Note: Under $o(2^n)$-time quantum indistinguishability, replacing Step 2 with Theorem 1's deterministic evaluator achieves exact $b = 1$ with $\eta = 0$ in time $O(2^{n - \sqrt{2n} + 1/2}(n^{3/2} + \ell n))$ and polynomial space.)*

**Stage 2 (Unplanted Min-Entropy Bound on $\mathcal{P}_3(n)$).**
Applying Lemma 2 to $\mathcal{Q}$ on $\mathcal{P}_3(n)$ with $b(n) = 1 - 6\eta \in [1/2, 1]$ and $q(n) = q_{\mathrm{un}} \ge 1 - \varepsilon - \mathrm{negl}(n)$ yields
$$\Pr_{f \sim \mathcal{P}_3(n)}\!\bigl[H_{\min}(\mathcal{Q}(f)) \ge B/2\bigr] \ge \frac{(2 - 6\eta)(1 - \varepsilon - \mathrm{negl}(n)) - 1}{1 - 6\eta} - n^{-\omega(1)} = 1 - 2\varepsilon - O(\eta) - o(1) = 1 - 2\varepsilon - o(1).$$

**Stage 3 (Collision-Pair Entropy Transfer $\mathcal{P}_3(n) \to \mathcal{P}_3(n, h)$).**
Set $m \coloneqq \lceil 2^{B/2} / n^2 \rceil$ and define the sequential polynomial-space quantum distinguisher $\mathcal{D}_{\mathrm{coll}}(f)$:
1. For $t = 1, \dots, m$: run $\mathcal{Q}(f)$ twice independently to obtain $d_1^{(t)}, d_2^{(t)} \in (\mathbb{F}_2^n)^\ell$; if $d_1^{(t)} = d_2^{(t)}$, halt and output $1$.
2. Output $0$.

Since $B < n$, $\mathcal{D}_{\mathrm{coll}}$ runs in quantum time $O(m \cdot \mathrm{poly}(n)) = O(2^{B/2}\mathrm{poly}(n)) \subseteq O(2^{n/2}\mathrm{poly}(n))$ and strictly polynomial space (storing only two tuples at a time).
- **On $f \sim \mathcal{P}_3(n)$:** Whenever $H_{\min}(\mathcal{Q}(f)) \ge B/2$, we have $\mathrm{CP}(\mathcal{Q}(f)) \le 2^{-H_{\min}(\mathcal{Q}(f))} \le 2^{-B/2}$. By a union bound over the $m$ independent pairs, $\Pr[\mathcal{D}_{\mathrm{coll}}(f) = 1 \mid f] \le m \cdot 2^{-B/2} \le 2/n^2$. Combining with Stage 2:
  $$\Pr_{f \sim \mathcal{P}_3(n)}[\mathcal{D}_{\mathrm{coll}}(f) = 1] \le \Pr_{f \sim \mathcal{P}_3(n)}\bigl[H_{\min}(\mathcal{Q}(f)) < B/2\bigr] + \frac{2}{n^2} \le 2\varepsilon + o(1).$$
- **On $f \sim \mathcal{P}_3(n, h)$:** Whenever $H_2(\mathcal{Q}(f)) \le \frac{B}{2} - 3\log_2 n$, we have $\mathrm{CP}(\mathcal{Q}(f)) = 2^{-H_2(\mathcal{Q}(f))} \ge n^3 2^{-B/2}$, so
  $$\Pr[\mathcal{D}_{\mathrm{coll}}(f) = 1 \mid f] = 1 - \bigl(1 - \mathrm{CP}(\mathcal{Q}(f))\bigr)^m \ge 1 - \exp\!\bigl(-m \cdot n^3 2^{-B/2}\bigr) \ge 1 - e^{-n}.$$
  Therefore,
  $$\Pr_{f \sim \mathcal{P}_3(n, h)}\!\left[H_2(\mathcal{Q}(f)) \le \frac{B}{2} - 3\log_2 n\right] \le \frac{\Pr_{f \sim \mathcal{P}_3(n, h)}[\mathcal{D}_{\mathrm{coll}}(f) = 1]}{1 - e^{-n}}.$$

By $O(2^{n/2}\mathrm{poly}(n))$-time quantum indistinguishability,
$$\Pr_{f \sim \mathcal{P}_3(n, h)}[\mathcal{D}_{\mathrm{coll}}(f) = 1] \le \Pr_{f \sim \mathcal{P}_3(n)}[\mathcal{D}_{\mathrm{coll}}(f) = 1] + \mathrm{negl}(n) \le 2\varepsilon + o(1),$$
whence
$$\Pr_{f \sim \mathcal{P}_3(n, h)}\!\left[H_2(\mathcal{Q}(f)) > \frac{B}{2} - 3\log_2 n\right] \ge 1 - \frac{2\varepsilon + o(1)}{1 - e^{-n}} = 1 - 2\varepsilon - o(1).$$
Finally, since $H(D) \ge H_2(D) \ge 0$ for every discrete distribution $D$,
$$H(s_1, \dots, s_\ell \mid f)_{\mathcal{P}_3(n, h)} = \mathbb{E}_{f \sim \mathcal{P}_3(n, h)}\bigl[H(\mathcal{Q}(f))\bigr] \ge \left(\frac{B}{2} - 3\log_2 n\right)(1 - 2\varepsilon - o(1)) = \frac{B}{2}\bigl(1 - 2\varepsilon - o(1)\bigr) = \Omega(n). \quad \square$$

---

## 6. Summary Table of Assumptions and Results

| Component of `PC-013560` | Hypotheses Used | Exact Quantitative Result |
| :--- | :--- | :--- |
| **Worst-Case Poly-Space Exact XEB Evaluator** (Theorem 1) | None (unconditional) | Deterministic $r(n) > \sqrt{2n} - 1/2$ independent subspace in $O(n^4)$ time; exact $a_f(s_i), p_f(s_i), \hat{\chi}_f$ in $O(2^{n - \sqrt{2n} + 1/2}(n^{3/2} + \ell n)) = o(2^n)$ time and $O(n^3 + \ell n)$ space |
| **Classical Single-Round Soundness** (Theorem 2) | Poly-space $\mathsf{ExpPlantedIndSp}$ + single-round $\mathsf{ExpXEB}(\mathcal{P}_3(n))$ (or multi-circuit $\mathsf{ExpXEB}_{b',\ell}$ for $b' \in (0, 1)$) | Exact space- and parameter-preserving transfer $|q_{\mathrm{pl}} - q_{\mathrm{un}}| = \mathrm{negl}(n)$; every $o(2^{\kappa n})$-time poly-space classical prover passes with prob $\le 1 - \varepsilon_0 + \mathrm{negl}(n)$ (or $\le \frac{1+b'}{2} + o(1) < 1$) |
| **Single-Round Completeness** (Theorem 3) | None (unconditional) | Exact closed-form $\mathbb{E}[Z_f] = 3 - 2^{1-n}$ and $\mathrm{Var}_{\mathcal{P}_3(n,h)}[Z_f] \le 30 \cdot 2^{-n}$ for $\alpha < 1/2$; honest quantum prover passes single-round $\mathsf{XEB}_{1,\ell}$ w.p. $1 - O(\ell^{-1/2})$ |
| **Quantum Entropy Obstruction** (Theorem 4) | $\mathsf{LLHA}_B(\mathcal{P}_3(n))$ + $2^{o(n)}$-time (incl. $\mathrm{poly}(n)$-time) quantum indistinguishability | Prover-black-box impossibility of certifying $H = \Omega(n)$ (and even $H > 0$ under $\mathrm{poly}(n)$-time quantum indistinguishability) |
| **Quantum Entropy Certification** (Theorem 5) | $\mathsf{LLHA}_B(\mathcal{P}_3(n))$ ($B = \Theta(n)$) + $O(2^{n/2}\mathrm{poly}(n))$-time poly-space quantum indistinguishability | $\Pr_{f \sim \mathcal{P}_3(n,h)}[H_2(\mathcal{Q}(f)) > B/2 - 3\log_2 n] \ge 1 - 2\varepsilon - o(1)$ and $H(s_1, \dots, s_\ell \mid f)_{\mathcal{P}_3(n, h)} \ge \frac{B}{2}(1 - 2\varepsilon - o(1)) = \Omega(n)$ |

---

## 7. Verified References

1. M. Bläser, M. Gullans, D. Hangleiter, Y. Liu, and Y. Qiao, *Verifiable quantum advantage based on polynomials with planted structures*, `https://arxiv.org/abs/2609.39918` (2026).
2. D. Hangleiter, *Has quantum advantage been achieved?*, `https://arxiv.org/abs/2603.09901` (2026).
3. S. Aaronson and S.-H. Hung, *Certified Randomness from Quantum Supremacy*, `https://arxiv.org/abs/2303.01625` (2023).
4. G. Brassard, P. Høyer, M. Mosca, and A. Tapp, *Quantum Amplitude Amplification and Estimation*, `https://arxiv.org/abs/quant-ph/0005055` (2000/2002).
