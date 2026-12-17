# Technical Solution Review: Physics Commons #2035 (`PC-90153`)

- **Reviewed solution issue:** [OpenRSI-Foundation/physics-commons#2035](https://github.com/OpenRSI-Foundation/physics-commons/issues/2035)
- **Reviewed repository & pinned commit:** [`DelicateNorman/pc-90153` at `2288ff9e6e4f333c9d845723521d15fda1b1e45f`](https://github.com/DelicateNorman/pc-90153/tree/2288ff9e6e4f333c9d845723521d15fda1b1e45f)
- **Problem issue:** [OpenRSI-Foundation/physics-commons#1756](https://github.com/OpenRSI-Foundation/physics-commons/issues/1756) (`PC-90153`, baseline notes at [`DelicateNorman/pc-open-questions-20261216` commit `6a9e9aca95d0d7fcb07c6bc106178c30889755ea/qaoa`](https://github.com/DelicateNorman/pc-open-questions-20261216/tree/6a9e9aca95d0d7fcb07c6bc106178c30889755ea/qaoa))
- **Verdict:** **Confirmed correct**

---

## 1. Problem vs. Solution Alignment (`#1756` vs. `#2035`)

We verified the exact statement in `#1756` against both the submission `#2035` and the cited source Khan, Boulebnane, Larson, and Shaydulin (KBLS, [arXiv:2612.19258v1](https://arxiv.org/pdf/2612.19258v1)):

1. **Hamiltonian and tuple convention:** `#1756` defines
   $$C_n = \frac{1}{\sqrt{q\,n^{q-1}}}\sum_{i_1,\ldots,i_q=1}^n J_{i_1\ldots i_q} Z_{i_1}\cdots Z_{i_q}, \qquad B_n = \sum_{i=1}^n X_i,$$
   with independent standard Gaussian couplings $J_{i_1\dots i_q}$ for **all ordered tuples, including repeated indices**, matching KBLS Section II A (Eq. (5)).
2. **Parameter quantifiers:** `#1756` asks to prove or disprove $v_n(\theta_*) \le v_\infty(\theta_*)$ **"for every $q \ge 2$, $p \ge 1$, $n \ge 1$ above and every $\theta_* \in \operatorname{argmax}_{\theta\in\mathbb R^{2p}} v_\infty(\theta)$."** There is no restriction $n \ge q$.
   - In KBLS Supplement S1 (p. 21, opening paragraph), $n \ge q_{\max}$ is mentioned only as a conjectured condition for absolute convergence of the asymptotic $1/n$ expansion at arbitrary $\gamma$, while Section S1.1 explicitly takes $n, p \ge 1$, Section II H derives the exact $p=1$ formula (Eqs. (56)–(57)) for arbitrary finite $n \ge 1$, and Section IV A states the conjecture without restricting $n \ge q$.
   - Solution `#2035` uses $p = 1$, $q = 10^8$, $n = 120000$ ($n < q$) in the exact ordered-tuple model with repetitions, and explicitly states in `proof.md` (lines 30–35), `README.md` (lines 27–32), and `#2035` (`### Notes`) that no claim is made for $n \ge q$ or a distinct-indices Hamiltonian.
3. **Sign and normalization convention:** Both `#1756` and `#2035` use the maximization convention, $U_1 = e^{-i\beta B_n} e^{-i\gamma C_n}$, and $|\theta\rangle = U_1|+\rangle^{\otimes n}$ with $X|+\rangle = |+\rangle$.

**Alignment conclusion:** The counterexample sits squarely inside the exact model and quantifier domain of `#1756`.

---

## 2. Line-by-Line Audit of `proof.pdf` / `proof.md`

We extracted the full text of `proof.pdf` (`pdftotext`) and verified that it matches `proof.md` (lines 1–264). Every analytical step was checked line-by-line:

### Section 1: Bounded Expectation for Scaled Energy (`proof.md` lines 45–99, Eqs. (1)–(3))
- **Eq. (1):** Writing $C_n = b \sum_{u\in[n]^q} J_u Z_{A(u)}$ where $b = 1/\sqrt{q n^{q-1}}$ and $A(u) \subseteq [n]$ is the set of sites with odd multiplicity in $u$, Gaussian integration by parts $\mathbb E[J_u f(J)] = \mathbb E[\partial_{J_u} f(J)]$ applies rigorously because $f_u(J) = \langle\psi|O_{A(u)}|\psi\rangle$ is smooth and bounded ($|f_u|\le 1$, $|\partial_{J_u} f_u|\le 2|\gamma|b$), with $[C_n, Z_A] = 0$.
  - Using $e^{i\beta X_i} Z_i e^{-i\beta X_i} = c Z_i + s Y_i$ ($\theta = 2\beta, c = \cos\theta, s = \sin\theta$) and $Z_i Y_i = -i X_i$, one obtains $Z_A O_A = \prod_{i\in A}(c I - i s X_i)$ and $O_A Z_A = (Z_A O_A)^\dagger = \prod_{i\in A}(c I + i s X_i)$.
  - Combining the prefactor $(b/n)\cdot i\gamma b \cdot n^q = i\gamma/q$ with $\langle \sigma_X|(Z_A O_A - O_A Z_A)|\sigma_X\rangle = -2i \sin(\theta\sum_{i\in A}\sigma_i)$ yields Eq. (1) with the exact sign, including the empty-set case $A=\emptyset$ (where $[Z_\emptyset, O_\emptyset] = 0$ and $\sin(0) = 0$) and arbitrary $\gamma, \beta \in \mathbb R$.
- **Eq. (2):** Computing $\langle\psi|X_D|\psi\rangle = 2^{-n}\sum_{z\in\{\pm 1\}^n} e^{i\gamma(C_n(z^D)-C_n(z))}$ in the computational basis, where $z^D$ flips the $d=|D|$ spins in $D$, gives overlap $1 - 2d/n$. Thus $\operatorname{Var}(C_n(z^D)-C_n(z)) = \frac{2n}{q}[1-(1-2d/n)^q]$, and the Gaussian characteristic function yields Eq. (2) independently of $z$.
- **Eq. (3):** Taking $n\to\infty$ at fixed $q$ (including $q = 10^8$), the collision probability is $O(q^2/n)\to 0$, and for $d \le q$, Eq. (2) converges to $a^d$ with $a = e^{-2\gamma^2}$. Expanding $\Im\prod_{i\in A}(c + is\sigma_i)$ on the event $|A|=q$ gives $v_\infty = \frac{2\gamma}{q}\Im(c+ias)^q$.

### Section 2: Global Thermodynamic Optimality (`proof.md` lines 101–155)
- **Symmetry reduction and attainment (lines 105–111):** Under $\gamma\mapsto-\gamma$, $s\mapsto-s$, or $c\mapsto-c$, $|v_\infty|$ is invariant (expanding $\Im(c+ias)^q$ in odd powers of $s$ gives factors $s^d c^{q-d}$ with $d$ odd). Every term in $\Im(c+ias)^q$ has at least one factor of $a = e^{-t/2}$, giving uniform decay $|v_\infty| \le \frac{2\gamma}{q}\min(1, 2^q e^{-2\gamma^2}) \to 0$ as $\gamma\to 0^+$ or $\gamma\to\infty$. Since positive values exist, $\max_{\mathbb R^2} v_\infty = \max_{\mathbb R^2}|v_\infty| > 0$ is attained on $(0,\infty)\times[0,\pi/2]$. Note also that the same reflections preserve $|v_n|$ by Eq. (1) and $|A|\equiv q\pmod 2$, so every global maximizer in $\mathbb R^2$ gives the same $v_n$ and $v_\infty$.
- **Polar folding to $0 < q\phi < \pi/2$ (lines 113–123):** With $z = c + ias$ and $\phi = \arg z \in [0,\pi/2]$, $|z| = [1+(e^t-1)\sin^2\phi]^{-1/2}$ is strictly decreasing in $\phi$. Replacing $\phi$ by $\arcsin|\sin(q\phi)|/q$ strictly increases $|\Im z^q|$ whenever $\phi > \pi/(2q)$ (and $\sin(q\phi) \neq 0$, while $\sin(q\phi)=0$ gives $0$). At $\phi = \pi/(2q)$, $\frac{d}{d\phi}\sin(q\phi) = 0$ while the modulus factor has strictly negative derivative, so any maximizer satisfies $0 < q\phi < \pi/2$ and $\Im z^q > 0$.
- **Uniqueness and equivalence with $G_q(t) = 0$ (lines 125–145):** Setting $\partial_\theta v_\infty = 0$ and $\partial_t(\sqrt{t}\Im z^q) = 0$ gives $\Im z^q = (a/s)\Re z^{q-1} = qtas\,\Re z^{q-1}$, hence $qts^2 = 1$, $x = \tan\phi = as/c$, $y = \tan((q-1)\phi) = ac/s$, $xy = e^{-t}$, and $t = (1+y/x)/q$. On $0 < q\phi < \pi/2$, $\log(xy)$ is strictly increasing and $(\log(y/x))' = \frac{2(q-1)}{\sin(2(q-1)\phi)} - \frac{2}{\sin(2\phi)} \ge 0$ (by induction on $\sin(ku) \le k\sin u$ for $u \in (0,\pi/k)$), so $\log(xy) + (1+y/x)/q$ is strictly increasing in $\phi$. Thus there is a unique stationary point in the region, which must be the global maximizer. Conversely, any root $t > 1/q$ of $G_q(t) = (q-1)\arctan(a/\sqrt{qt-1}) - \arctan(a\sqrt{qt-1}) = 0$ produces $\phi, (q-1)\phi \in (0,\pi/2)$ with $\tan\phi\tan((q-1)\phi) = a^2 < 1$, forcing $q\phi < \pi/2$ and matching the unique stationary data.
- **Bracket at $q = 10^8$ (lines 147–154):** Every rational inequality bounding $G_q(14) > 0$ and $G_q(16) < 0$ (via degree-32 Taylor bounds on $e^7, e^8$ and $\arctan u \ge u - u^3/3$) was verified exact in `verify.py`.

### Section 3: Finite-Size Lower Bound (`proof.md` lines 156–208, Eqs. (4)–(5))
- **Eq. (4):** For $|\Omega\rangle = |+\rangle^{\otimes n}$ and $\lambda = \gamma^2 n/q = tn/(4q)$,
  $$1 - \mathbb E|\langle\Omega|\psi\rangle|^2 \le 1 - |\mathbb E\langle\Omega|\psi\rangle|^2 = 1 - e^{-\lambda} \le \lambda,$$
  using $\mathbb E[e^{-i\gamma C_n(z)}] = e^{-\lambda/2}$ for $C_n(z)\sim\mathcal N(0, n/q)$. Replacing $\sin(\theta\sum_{i\in A}\sigma_i)$ by $\sin(\theta J)$ on the complement of $\{\forall i, \sigma_i=+1\}$ loses at most $2$ pointwise, and $\sin x \ge 1 - \frac12(x - \pi/2)^2$ gives Eq. (4).
- **Eq. (5):** With $\epsilon_i = -1$ if $i\in A(u)$ and $+1$ otherwise, $J - n/2 = -\frac12\sum_i \epsilon_i$ and $\mathbb E[\epsilon_i\epsilon_j] = (1-4/n)^q$ for $i\neq j$, without assuming independent occupancies.
- **Numerical inequalities (lines 184–208):** At $n=120000, q=10^8$ and $14 < t < 16$, we checked each bound: $(1-4/n)^q < 1/n$, $|n\theta/2 - \pi/2| < 0.072$ (via Machin bounds on $\pi/2$), $(u+v)^2 \le 1.1u^2 + 11v^2$, $\frac12\mathbb E(\theta J - \pi/2)^2 < 0.0031$, $2\lambda < 0.0096$, yielding $\frac{q}{2\gamma}v_n > 0.987$, while $\frac{q}{2\gamma}v_\infty \le |z|^q = (1 - \frac{1-e^{-t}}{qt})^{q/2} < \frac{3200}{3299} < 0.971$.

### Section 4 & Appendix (`proof.md` lines 210–264)
- **Asymptotic family (§4):** For large $q$, $y/x \ge q-1$ implies $t \ge 1$, and $G_q(\log q) < 0 < G_q(1)$ for sufficiently large $q$ implies $1 \le t < \log q$. Setting $n \approx \pi/\theta \sim \pi\sqrt{qt}$ gives $\frac{q}{2\gamma}v_n \ge 1 - O(t^{3/2}/\sqrt{q} + 1/\sqrt{qt}) = 1 - o(1/t)$ (since $(\log q)^{5/2}/\sqrt{q}\to 0$), whereas $\frac{q}{2\gamma}v_\infty \le e^{-(1-e^{-1})/(2t)} \le 1 - c_0/t$ by convexity on $0 \le 1/t \le 1$.
- **Appendix (`spectral.py`):** Expanding conditionally on $J=j$ recovers KBLS (56)–(57). For even $n$, $d=0$ and $d=n$ drop out of the imaginary part, and on $1\le d\le n-1$ both $-\lambda[1-(1-2d/n)^q]$ and $-\lambda$ are nonpositive, so the Mean Value Theorem gives error at most $\lambda\rho(c+s)^n$ with $\rho=(1-2/n)^q$. Expanding $\mathbb E e^{i\theta J} = e^{in\theta/2}\sum_{d=0}^n \binom{n}{d}C^{n-d}(-iS)^d(1-2d/n)^q$ gives total absolute error at most $\rho[\lambda(c+s)^n+(C+S)^n]+S^n$ for approximating $qv_n/(2\gamma)$ by $e^{-\lambda}C^n\sin(n\theta/2)$.

---

## 3. Code Replay & Independent Verification Results

All author scripts and our independent verification script (`independent_check.py`) were executed cleanly with assertions enabled on remote compute (Python 3.12.3). Full verbatim outputs are in `replay_output.txt`.

### Author Replay
| Script | Library | Runtime | Result |
| :--- | :--- | :--- | :--- |
| `verify.py` | Python 3.12.3 stdlib (`fractions`) | 0.15 s | Exact rational bounds pass (`scaled finite > 431949474691391/437499999687500 > 987/1000`, `scaled thermodynamic < 3200/3299 < 971/1000`), 30 parity moments checked, 4 invalid controls rejected. |
| `spectral.py` | `python-flint 0.9.0` (256-bit Arb) | 0.22 s | Reproduces `check_output.txt` exactly: $t = 14.87468207800173484128 \pm 4.98\times 10^{-21}$, $v_n - v_\infty = 1.134493700723740389193\times 10^{-9} \pm 3.53\times 10^{-31}$, analytic remainder $< 10^{-700}$. |
| `direct.py` | `python-flint 0.9.0` (200-bit Arb) | 0.31 s | 32 direct path sums agree with X-readout identity; suboptimal control $(q=n=2, \gamma=1, \beta=\pi/8)$ recovers $v_n/v_\infty = e/2 \approx 1.3591409142295$. |

### Independent From-Scratch Verification (`independent_check.py`, 80-digit `mpmath`, 2.29 s)
1. **Global optimality & root check ($q=10^8$):** Solved $G_q(t)=0$ independently via 300-step bisection (`t = 14.8746820780017348412849745851`), verified $|\partial_\beta v_\infty|, |\partial_\gamma v_\infty| < 10^{-70}$ and $0 < q\phi < \pi/2$, verified analytical tail decay for $\gamma \notin [v_* q / 4, 5]$, and swept a dense 2D grid + higher odd lobes ($q\phi = \ell\pi + \pi/2$ for $\ell=1,\dots,20$), confirming global optimality.
2. **Finite-$n$ counterexample ($q=10^8, n=120000$):** Independently verified:
   - Analytic Section 3 lower bound (using exact $\mathbb E[J - n/2] = -\frac{n}{2}(1-2/n)^q$): $q v_n / (2\gamma) \ge 0.99095124\dots > 0.987$.
   - Appendix enclosure: $q v_n / (2\gamma) = 0.995424142493908967915815334562 \pm 7.15\times 10^{-724}$.
   - Thermodynamic limit: $q v_\infty / (2\gamma) = 0.966008506497172361765081079792 < 0.971$.
   - Gap: $v_n - v_\infty = 1.13449370072374038919335298677\times 10^{-9} \pm 2.76\times 10^{-731}$.
3. **Brute-force Hilbert-space / KBLS / X-readout cross-checks:** For $(q,n)\in\{(5,3),(4,3),(3,4),(2,2)\}$ (including $n < q$, negative $\gamma$ and $\beta$), exact computational-basis path sum, direct tuple enumeration in Eq. (1)–(2), and KBLS Eqs. (56)–(57) polynomial recursion agree to $< 10^{-50}$, and direct statevector Monte Carlo over 2000 explicit Gaussian $J_u$ realizations matches at $(5,3)$ and $(4,3)$.
4. **Asymptotic family & crossover boundary (§4):** Verified strict excess for $q \in \{10^7, 10^8, 10^{10}, 10^{12}\}$ with $n \approx \pi/\theta$. Boundary inspection shows the actual reversal at $n \approx \pi/\theta$ turns on between $q = 10^5$ (where $q v_n/(2\gamma) \approx 0.9392 < 0.9404$) and $q = 10^6$ (where $q v_n/(2\gamma) \approx 0.9730 > 0.9522$), while the Section 3 analytic bound clears $q v_\infty/(2\gamma)$ around $q \sim 2\times 10^6$.
5. **Negative controls:** Confirmed the Section 3 bound becomes vacuous for $n \ge q$ (e.g. $n=q=10^8$ gives $1-2\lambda < 0$), confirmed $v_4 < v_\infty$ for $q=3$ at optimal angles, and reproduced the suboptimal control $v_2/v_\infty = e/2 > 1$ at $q=n=2, \gamma=1, \beta=\pi/8$.

---

## 4. Literature Check

Both cited papers and the baseline proposal were downloaded and inspected directly:
- **Khan, Boulebnane, Larson, and Shaydulin (arXiv:2612.19258v1):** Verified Section II A (Eq. (5), ordered tuples with repetitions), Section II H (Eqs. (56)–(57), exact $p=1$ finite-size energy density), Section IV A (conjecture statement), and Supplement S1 opening (discussion of $n \ge q_{\max}$ for convergence of the inverse-size expansion).
- **Boulebnane et al. (arXiv:2609.40309v1):** Verified Proposition 1 and Supplement Theorem S2.2 (fixed-depth thermodynamic limit and $G$-matrix recursion).
- **Baseline `#1756` (`pc-open-questions-20261216` commit `6a9e9aca95d0d7fcb07c6bc106178c30889755ea/qaoa`):** Verified notation, depth-1 global optimization, and negative leading $1/n$ correction for fixed $q$.
