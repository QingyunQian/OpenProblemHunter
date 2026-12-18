# Research Log — PC-004517

## Problem
Determine whether the stabilizer fidelity $F(\psi) = \max_{\phi \in \mathrm{Stab}_n} |\langle \phi | \psi \rangle|^2$ is multiplicative under tensor products for all Clifford magic states $|V\rangle = V|+\rangle^{\otimes n}$ ($V$ diagonal at the third level of the Clifford hierarchy): does $F(|V\rangle \otimes |W\rangle) = F(|V\rangle) F(|W\rangle)$ always hold?

## Investigation Summary

1. **Literature Verification:**
   - Opened and read Bravyi et al. (Quantum 3, 181, 2019), Liu & Winter (PRX Quantum 3, 020333, 2022), Rubboli, Takagi & Tomamichel (Quantum 8, 1492, 2024), Heimendahl et al. (Quantum 5, 400, 2021), and Sberlo & Shpilka (`arXiv:1811.12447`).
   - Confirmed from Bravyi et al. (Theorem 5, Lemma 10, Corollary 3, Corollary 4, and Sec. 6.3 p. 41) that:
     - All $n \le 3$-qubit states and all states with $F(\psi) \ge 1/4$ are stabilizer-aligned (forcing multiplicativity).
     - Any non-stabilizer-aligned Clifford magic state $|V\rangle$ refutes multiplicativity via $|V\rangle \otimes |V^*\rangle$; in particular, any real cubic phase state $|V_f\rangle$ ($f \in \mathrm{RM}(3, n)$, so $V_f^* = V_f$) with $F(|V_f\rangle) < 2^{-n/2}$ immediately yields $F(|V_f\rangle \otimes |V_f\rangle) \ge |\langle \Phi^{+\otimes n} | (|V_f\rangle \otimes |V_f\rangle)\rangle|^2 = 2^{-n} > F(|V_f\rangle)^2$.
     - Confirmed that Heimendahl et al. (2021) addressed Haar-random pure states for stabilizer extent, leaving Clifford magic states open.

2. **Small-$n$ Exploratory Diagnostics ($n = 3, 4, 5, 6$):**
   - Computed exact stabilizer fidelities for pure-$CCZ$ states ($n = 3, 4, 5, 6$) and general complex diagonal $\mathcal{C}_3$ ($T + CS + CCZ$) states ($n = 4, 5, 6$), as well as $F_{n-1}$ and $F_{n-2}$ upper bounds at $n = 6$:
     - Pure $CCZ$: $n = 3$ gives $9/16 = 0.5625$; $n = 4$ exhaustive min is $9/16$; $n = 5$ sampled min is $25/64 = 0.390625$; $n = 6$ (including $\mathrm{Tr}_{\mathbb{F}_{2^6}/\mathbb{F}_2}(x^7)$ and random cubics) gave $\ge 0.28125$, always with a $k = 4$ affine subspace attaining $2^{4-6} = 1/4$.
     - Complex diagonal $\mathcal{C}_3$ ($T + CS + CCZ$): $n = 4$ sampled min $0.379902 > 0.25$; $n = 5$ sampled min $0.281020 > 0.176777$; $n = 6$ sampled min $0.197266$ (below $1/4$, though still above $F_6 = 0.125$, with $F_5 \approx 0.1105$ and $F_4 \le 0.1094$).
   - **Structural explanation of the small-$n$ obstruction:**
     - Even for Haar-random $n$-qubit states, $\frac{\ln |\mathrm{Stab}_n|}{2^n} \approx \frac{\ln 2}{2} n^2 2^{-n}$ does not fall below $2^{-n/2}$ until $n \ge 11$.
     - For pure cubic phase states $|V_f\rangle$, isotropic subspaces $K$ of the alternating trilinear form $T_f$ yield stabilizer overlap $2^{\dim K - n}$. Since $\dim \mathrm{Gr}(k, n) = k(n - k) \ge \binom{k}{3}$ at $k = \lceil n/2 \rceil$ for all $n \le 15$, pure-$CCZ$ counterexamples via $F(|V_f\rangle) < 2^{-n/2}$ cannot appear until $n \ge 16$.

3. **Analytic Attempts & Breakthrough:**
   - First analyzed single-derivative rank bounds (Carlet's recursive bound via $D_a f$ and Gauss-sum bounds for $T/CS/CCZ$ layers): these get to within a constant factor ($\sqrt{2} \cdot 2^{-n/2}$ or $2^{-n/2} + 2^{-n}$) because taking absolute values inside $\mathbb{E}_a$ discards phase cancellations.
   - Analyzed the exact reduction of $F(|V_f\rangle)$ to real quadratic-phase affine subspaces (Lemma 4), where each pair $(A, q)$ ($\dim A = k$) restricts a uniform $f \in \mathrm{RM}(3, n)$ to a uniform $g \in \mathrm{RM}(3, k)$, reducing the problem to bounding $\Pr_{g \sim \mathrm{RM}(3, k)}[|\mathrm{bias}(g)| \ge 2^{(d-k)/2}]$.
   - Adapted the pairwise-independent derivative-majority decoding argument (Kaufman–Lovett–Porat / Sberlo–Shpilka Sec. 3.4.1 & App. B) specifically to $r = 3$:
     - Since $\mathrm{RM}(3, k)$ has minimum relative distance $2^{-3} = 1/8$ (Lemma 5), choosing $2^t = 16 \varepsilon_k^{-2} = 2^{k - d + 4}$ yields Chebyshev decoding error strictly below $1/16$ (unique decoding without recursion!).
     - Crucially, $k - t_k = d - 4$ is **independent of $k$**, so the ANF kernel dimension of $\Phi_{y_1, \dots, y_t}$ is at least $\binom{d - 4}{\le 3} \sim d^3/6$ uniformly across all $k \in \{d+1, \dots, n\}$, overwhelmingly beating the $O(n^2)$ union-bound cost over all stabilizer states and direction tuples.
   - This yielded a completely self-contained, elementary, non-asymptotic proof establishing:
     - **Theorem 1:** Strict super-multiplicativity $F(|V_f\rangle \otimes |V_f\rangle) \ge 2^{-n} > F(|V_f\rangle)^2$ for more than a $1 - 2^{-16}$ fraction of $f \in \mathrm{RM}(3, n)$ for every $n \ge 74$ (and $> 1 - 2^{-207}$ at $n = 74$).
     - **Theorem 2:** For every $n \ge 116$ with $d = \lceil (10 n^2)^{1/3} \rceil + 5 < n/2$, $F(|V_f\rangle) < 2^{-n + d}$ with probability $> 1 - 2^{-n^2/6}$, yielding an exponential multiplicativity gap $> 2^{n - O(n^{2/3})}$, refuting stabilizer alignment for almost all Clifford magic states (resolving Bravyi et al. 2019, Sec. 6.3, p. 41), and proving exponential sub-multiplicativity of stabilizer extent $\xi$ for Clifford magic states via Bravyi et al. Proposition 2.

4. **Independent Verification:**
   - Implemented `verify_all.py` (Python 3 standard library only, zero external dependencies, runs under `python3 -I`) verifying Lemmas 1–7 exhaustively at small dimensions and certifying the exact rational Master Bound (Theorem 3) and all algebraic inequalities of Theorems 1 and 2 via `fractions.Fraction`.
