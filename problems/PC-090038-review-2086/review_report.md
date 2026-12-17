# Independent Solution Review of Physics Commons #2086 (PC-90038)

- **Reviewed solution issue:** [OpenRSI-Foundation/physics-commons#2086](https://github.com/OpenRSI-Foundation/physics-commons/issues/2086) (`[PC-90038] Solution: Sharp Wigner–Husimi bound for Gaussian images of the first eight number states`)
- **Original problem:** [PC-90038 / #826](https://github.com/OpenRSI-Foundation/physics-commons/issues/826)
- **Inspected materials commit:** `vexpaer/justsomepaper` at commit `3e953a5e9825b8b9ed7d672e9cc287128006a550`, directory `submissions/openrsi/pc-90038-squeezed-number-states` (`README.md`, `certificate.py`, `log.md`)
- **Verdict:** **Minor issues only** — the mathematical proof and exact rational/integer interval certificate at commit `3e953a5e9825b8b9ed7d672e9cc287128006a550` are **mathematically and computationally sound** with zero mathematical gaps; the only issues found are procedural/metadata issues (chiefly an unpinned `main` branch link in `#2086`'s `### Materials` field, plus minor variable-naming and metadata omissions).

---

## 1. Problem Alignment and Novelty Beyond Baseline

1. **Conventions (`#826` vs `#2086`):**
   With $\hbar = 1$, $[\hat x, \hat p] = i$, $\mathbf r = (x, p)$, coherent amplitude $\alpha = (x + ip)/\sqrt{2}$, $W_\rho(\mathbf r) = \pi^{-1}\mathrm{Tr}[\rho \hat D(\mathbf r) (-1)^{\hat n} \hat D(\mathbf r)^\dagger]$, and $Q_\rho(\mathbf r) = (2\pi)^{-1}\langle \mathbf r | \rho | \mathbf r \rangle$, the PC-90038 inequality is
   $$\int_{\mathbb R^2} |W_\rho(\mathbf r)| \, d^2\mathbf r \le \frac{1}{8\pi} \left(\int_{\mathbb R^2} \sqrt{Q_\rho(\mathbf r)} \, d^2\mathbf r\right)^2,$$
   with equality iff $\rho = |\alpha\rangle\langle\alpha|$. Setting $N(\rho) = \int |W_\rho|$ and $G(\rho) = (8\pi)^{-1/2} \int \sqrt{Q_\rho}$, `#2086` addresses $G(\rho)^2 \ge N(\rho)$ for all finite convex mixtures of projectors onto one-mode Gaussian-unitary images of individual number states $|0\rangle, \dots, |7\rangle$.

2. **Literature and Prior Submissions Check:**
   - **Gagatsos (`arXiv:2611.30969v1`, opened):** Conjectures the sharp inequality (Eq. 1), proves reduction to pure states (Sec. III, via convexity of $\|W\|_1$ and concavity of $(\int \sqrt{Q})^2$), and proves the weaker universal bound with additive $\ln 2$.
   - **`#940` and TruReTuring (`gagatsos2026wignerhusimi.html`, opened):** `#940` covers Fock-diagonal states and their displacements (the baseline already recorded in `#826`). TruReTuring covers vacuum–number superpositions and two-level Fock spans.
   - **Zenodo `24658460`:** Attempted to open directly; the endpoint returned HTTP 403 (`403 Forbidden`), so its text was not directly readable during this review, though `#940` (maintainer comment) and `#1209` summarize its scope as states with vanishing excited-excited coherences and displacements.
   - **`#1209` and `#1487`:** `#1209` gives a non-sharp universal bound ($L/A \le \sqrt{243/184}$); `#1487` is a finite-Fock-vector numerical enclosure verifier.
   - **Novelty of `#2086`:** Any Gaussian-unitary image $U_G|n\rangle$ with nonzero squeezing $r > 0$ has a nontrivial quadratic exponential $e^{-t z^2/2}$ in its Bargmann representation ($t = \tanh r > 0$) and infinitely many nonzero Fock coefficients of the same parity, which cannot be reduced to a finite Fock polynomial by displacement. Hence `#2086` legitimately establishes a new open partial sector beyond `#826`, `#940`, `#1209`, and `#1487`.

---

## 2. Line-by-Line Audit of the Written Proof (`README.md`)

1. **Gaussian-unitary reduction & Bargmann representation (`README.md` lines 15–18):**
   - By the Euler/Bloch–Messiah decomposition of $\mathrm{Sp}(2,\mathbb R)$, any one-mode Gaussian unitary acts on $|n\rangle$ as $e^{i\gamma} D(\alpha) R(\phi) S(r) |n\rangle$ with $r \ge 0$ (negative $r$ is equivalent to $r > 0$ via $\pi/2$ phase-space rotation).
   - Both $N(\psi)$ and $G(\psi)$ are invariant under phase-space translations $D(\alpha)$ and rotations $R(\phi)$, and $N(S(r)|n\rangle) = N(|n\rangle)$ by symplectic covariance $W_{S(r)|n\rangle}(x,p) = W_{|n\rangle}(e^r x, e^{-r} p)$ with unit Jacobian.
   - In the Bargmann representation ($f(z) = e^{|z|^2/2}\langle z^*|\psi\rangle$), $dx\,dp = 2\,d^2z$ gives $G = (2\pi)^{-1}\int_{\mathbb C} |f(z)| e^{-|z|^2/2} d^2z$.
   - Using $S(r)\hat a^\dagger S(r)^\dagger = \cosh r\,\hat a^\dagger + \sinh r\,\hat a \mapsto c z + \sinh r\,\partial_z$, conjugating out $c^{-1/2}e^{-tz^2/2}$ gives $(z/c + \sinh r\,\partial_z)$ with $[z/c, \sinh r\,\partial_z] = -t$, yielding Eq. (17):
     $$f_n(z) = \frac{e^{-t z^2/2}}{\sqrt{c\,n!}} \left.\partial_u^n e^{zu/c + t u^2/2}\right|_{u=0}.$$
   - Our independent Section 1 script verified this formula directly against numerical 1D Schrödinger position-space quadrature of $\langle \alpha | S(r) | n \rangle$ to `3.938e-16` across $n = 0..7$ and $r \in \{0, 0.5, 1.2\}$.

2. **Circularization & two-mode angular-Fourier lower bound (`README.md` lines 19–22):**
   - Substituting $z = \Re w / \sqrt{1+t} + i\,\Im w / \sqrt{1-t}$ transforms $\exp(-t\Re(z^2)/2 - |z|^2/2)$ into $\exp(-|w|^2/2)$ with Jacobian $(1-t^2)^{-1/2} = \cosh r = c$.
   - With $a = \sqrt{(1+c^{-1})/2}$ and $b = -\sqrt{(1-c^{-1})/2}$, we have $a+b = \sqrt{1-t} = (c\sqrt{1+t})^{-1}$, $a-b = \sqrt{1+t} = (c\sqrt{1-t})^{-1}$, and $2ab = -t$, confirming $z/c = a w + b \bar w$.
   - Writing $w = \sqrt{2x}e^{i\theta}$ ($x = |w|^2/2$), the angular Fourier coefficients of modes $e^{i n\theta}$ and $e^{i(n-2)\theta}$ in $P_n(w,\bar w)$ are $H_n(x) = a^n (2x)^{n/2}$ and $B_n(x) = \frac{n}{2} a^{n-2} t (2x)^{(n-2)/2} (n - 1 - 2x)$.
   - Since $|c_m(x)| \le (2\pi)^{-1}\int_0^{2\pi} |P_n(\sqrt{2x}e^{i\theta}, \sqrt{2x}e^{-i\theta})| d\theta$, Eq. (21) holds pointwise and integrates to:
     $$G^2 \ge \frac{c}{n!} \left[\int_0^\infty e^{-x} \max\{H_n(x), |B_n(x)|\}\,dx\right]^2.$$

3. **Analytic low-$n$ and large-$c$ bounds (`README.md` line 24):**
   - Mode $n$ alone gives $G^2 \ge c[(1+c^{-1})/2]^n G(|n\rangle)^2$.
   - $n=0$: $G^2 = c \ge 1 = N$, with equality iff $c=1$ ($r=0$).
   - $n=1$: $(c+1)/2 \ge 1$, $G^2 \ge \pi/2 > 3/2 > 4 e^{-1/2} - 1 = N(|1\rangle)$.
   - $n=2$: $(c+1)^2/(4c) \ge 1$, $G^2 \ge 2 > N(|2\rangle) \approx 1.72899$.
   - $n=3$: Exact identity $c[(1+c^{-1})/2]^3 - 27/32 = (c-2)^2(4c+1)/(32c^2) \ge 0$ yields $G^2 \ge \frac{81\pi}{128} > 1.98703 > N(|3\rangle) \approx 1.97667$.
   - $n \ge 4$, $c \ge 2^n - n$: By Bernoulli's inequality, $c[(1+c^{-1})/2]^n \ge (c + n)/2^n \ge 1$, reducing the unbounded tail $c \in [2^n - n, \infty)$ to the unsqueezed comparison $G(|n\rangle)^2 > N(|n\rangle)$.

4. **Compact squeezing ranges $c \in [1, 2^n - n]$ for $n=4..7$ (`README.md` line 26):**
   - $n=4$: Splitting $[0, 1]$ (mode 2) and $[1, \infty)$ (mode 4) gives $(16/e - 4)a^2 t + (20/e)a^4$, compared with mode 4 alone ($8a^4$). Every constant rounding and grid endpoint in `1 <= c <= 12` goes in the conservative lower-bound direction.
   - $n=5, 6, 7$: Radial integration on $[0, 20]$ with step $1/200$, $e^{-x}$ bounded below via $0.9950124791 < e^{-1/200}$ at the right endpoint, $x^{1/2}$ at the left, $|n-1-2x|$ by its interval minimum, and all scaled-integer multiplications / `isqrt` rounded down.

5. **Wigner $L^1$ norms (`README.md` line 28):**
   - Polar integration gives $N(|n\rangle) = \int_0^\infty e^{-x} |(-1)^n L_n(2x)| dx$.
   - $q(x)$ solves $q' - q = (-1)^n L_n(2x)$ with $q(0) = -1$; disjoint rational brackets isolate all $n$ simple roots of $L_n(2x)$; termwise monomial extrema and 51-term Taylor bounds with geometric tail bound $e^{r_i}$ above and below; all signs in the alternating boundary sum are exact.

6. **Convex mixtures & equality characterization (`README.md` line 30):**
   - Notice that displacement invariance is applied **per pure component** $|\psi_k\rangle = U_{G,k}|n_k\rangle$ BEFORE taking the convex mixture $\rho = \sum_k p_k |\psi_k\rangle\langle\psi_k|$. Thus components in $\rho$ may have **arbitrary distinct** displacements, rotations, squeezings, and photon numbers $n_k \in \{0,\dots,7\}$.
   - $N(\rho) \le \sum_k p_k N(|\psi_k\rangle)$ by triangle inequality (convexity).
   - $G(\rho)^2 = (8\pi)^{-1} \iint \sqrt{Q_\rho(\mathbf x) Q_\rho(\mathbf y)} \, d^2\mathbf x d^2\mathbf y \ge \sum_k p_k G(|\psi_k\rangle)^2$ by Cauchy–Schwarz on $\sum_k p_k \sqrt{Q_k(\mathbf x) Q_k(\mathbf y)}$ (concavity).
   - Strictness: if any component has $G(|\psi_k\rangle)^2 > N(|\psi_k\rangle)$ (which holds for all $n_k \in \{1,\dots,7\}$ and all $n_k = 0$ with $r_k > 0$), then $G(\rho)^2 > N(\rho)$. If all components are coherent ($n_k = 0, r_k = 0$), any two distinct coherent states have strictly positive $Q_1, Q_2$ with nonconstant ratio $Q_1(\mathbf x)/Q_2(\mathbf x)$, giving strict Cauchy–Schwarz inequality in $\iint \sqrt{Q_\rho(\mathbf x) Q_\rho(\mathbf y)}$. Hence equality holds iff $\rho$ is a single coherent projector.

---

## 3. Code Audit, Author Replay, and Independent Verification

- **Author replay (`certificate.py`):**
  - Confirmed `certificate.py` matches the inline code block in `README.md` byte-for-byte.
  - Executed `python3 certificate.py` (Python 3.12.3, single-threaded): exited with code `0` in `26.17s` real (`26.10s` user, `0.01s` sys).
  - Output matches `log.md` verbatim (`n=2..7` Wigner upper endpoints `1.7289934832`, `1.9766851052`, `2.1913679375`, `2.3835089691`, `2.5590448007`, `2.7218500863`; Husimi lower endpoints `2.0000000000`, `1.9870312500`, `2.3822458739`, `2.6941522180`, `2.8606743885`, `2.7597360099`).
- **Independent from-scratch verification (`independent_check.py`):**
  - Executed `python3 independent_check.py` (pure Python 3 stdlib, zero reuse of author code): exited with code `0` in `67.93s`.
  - **Sec. 1:** Position-space Schrödinger quadrature matches Bargmann `Q` to `3.938e-16` and symplectic `W` to `2.220e-16`.
  - **Sec. 2:** Direct 2D $(x, p)$ composite Gauss–Legendre quadrature (without circularization) across $r \in \{0, 0.35, 0.8, 1.25, 2.0, 3.2\}$ confirms $N$ invariance (spread $\le 8.88 \times 10^{-16}$), $G(S(r)|0\rangle)^2 = \cosh r$ to $< 10^{-8}$, and $G^2 > N$ for all $n = 0..7$.
  - **Sec. 3:** Direct 2D quadrature of finite convex mixtures with **distinct displacements, rotations, and squeezings** (two distinct coherent states, a 3-state mixture of $n=1,3,7$, and a 4-state mixture of $n=0,2,5,6$) confirms convexity of $N$, concavity of $G^2$, and strict $G(\rho)^2 > N(\rho)$.
  - **Sec. 4:** Independent exact rational/integer certificates (`DR=250`, `x_max=22`, scale `10^11`) reproduce tighter two-sided enclosures of $N(|n\rangle)$ and beat `N_high` for all $n=3..7$ (`n=5`: `2.70500088`, `n=6`: `2.87355401`, `n=7`: `2.76841611`).
  - **Sec. 5 (Negative control / boundary at $n=8$):** Verifies that at $c = 4.5$, the two-mode Fourier lower bound drops to `2.11789550 < N(|8>)` (`[2.87325069, 2.87327507]`), while true 2D quadrature gives `G^2 = 11.59746246 > N(|8>)`, explaining why this proof technique terminates sharply at $n = 7$.

---

## 4. Minor Issues Found (Non-Mathematical)

1. **Unpinned `Materials` URL in `#2086`:** `### Materials` links to `.../tree/main/...` rather than a pinned 40-character commit SHA (`3e953a5e9825b8b9ed7d672e9cc287128006a550`). Pinning the commit URL is recommended for archival immutability.
2. **Minor variable-naming inconsistency in `certificate.py` (`n=4` branch):** On line 118, `a = (1+1/h)/2` denotes $a_{\text{math}}^2$ (whereas `A` in `husimi()` line 88 denotes $a_{\text{math}}$). Line 121 (`8*a*a`, `a*t`, `a*a`) is mathematically consistent with `a = a_math^2`, so there is no error, though renaming `a` to `a2` would improve clarity.
3. **Minor issue-form metadata:** `#2086` leaves `### AI models and settings` as `_No response_` (while naming `OpenAI ChatGPT (Dot)` in `### Tools used`), and formats `### Contributors` with `@vexpaer` and an omitted profile-link column.
