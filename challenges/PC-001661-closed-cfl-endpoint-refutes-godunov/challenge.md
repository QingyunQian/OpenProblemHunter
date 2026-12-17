# [Challenge] PC-1661: Closed speed interval `[0, 1]` in statement and `Challenge.lean` admits zero-dissipation endpoint `λ₂ = 1`, trivially refuting `upwindGodunovConverges` outside the strict-CFL open problem

### Problem

PC-1661

### Challenge type

Statement is ambiguous or differs from its source

### Description

`PC-1661` (*"Convergence of the fully discrete upwind Godunov scheme through shocks"*, `verification: "lean"`, `status: "open"`) states the characteristic-speed normalization as the **closed interval $[0, 1]$**:

> *"Consider $u_t + f(u)_x = 0$ on the real line for a strictly hyperbolic system, with small but otherwise general initial total variation and **characteristic speeds normalized to lie in $[0,1]$**. The piecewise constant, fully discrete Godunov scheme uses a grid with $\Delta x = \Delta t = h$... For these nonnegative speeds, the update is $u_{j+1,k} = u_{j,k} + f(u_{j,k-1}) - f(u_{j,k})$... Do the approximate profiles converge in local spacetime $L^1$ as $h \downarrow 0$ to the small-variation admissible evolution selected by vanishing viscosity, including for solutions with interacting shocks?"*

Both `PC-1661`'s catalog `statement` and its registered Lean formalization (`Challenge.lean`, targeting `upwindGodunovConverges`) allow the **closed endpoint $\lambda_i(u) = 1$** (matching an informal coordinate rescaling in Bressan's 2023 survey `arXiv:2310.16707`, Eq. (la1)), whereas Baiti, Bressan, and Jenssen (`arXiv:math/0502125`, *Commun. Pure Appl. Math.* 59 (2006), Eq. (1.5)) explicitly impose the **strictly interior CFL condition $0 < \lambda < f'(u) < 1$** (uniform strict margin away from the endpoints $0$ and $1$).

Including the endpoint $\lambda_2 = 1$ trivializes the literal statement and makes `Challenge.lean`'s `upwindGodunovConverges` **mathematically false** via an elementary $2 \times 2$ counterexample (proved in accepted submission `#918`, `AI-checked`, Grade B):

1. **Exact zero-dissipation endpoint obstruction at $\lambda_2 \equiv 1$:** For the real-analytic strictly hyperbolic triangular system
   $$F(u, v) = \bigl(f(u),\, v + u\bigr), \qquad f(u) = \log\!\left(\frac{2 + e^u}{3}\right),$$
   the characteristic speeds are $\lambda_1(u) = \frac{e^u}{2 + e^u} \in (0, 1)$ (genuinely nonlinear since $f''(u) = \frac{2e^u}{(2+e^u)^2} > 0$) and $\lambda_2 \equiv 1 \in [0, 1]$ (linearly degenerate contact at the closed endpoint). Because $\lambda_2 = 1$ equals the grid speed $\Delta x / \Delta t = 1$, the exact upwind Godunov update for $v$ reduces to a pure shift with **zero numerical diffusion**:
   $$v_j^{n+1} = v_{j-1}^n + u_{j-1}^n - u_j^n.$$
2. **Non-convergence in local spacetime $L^1$ for arbitrarily small BV Riemann data:** For any $\delta > 0$, choosing $R(\delta) = \log\frac{2(e^{\delta/3}-1)}{e^\delta - e^{\delta/3}}$ and $L(\delta) = R(\delta) + \delta$ gives arbitrarily small Riemann data ($L(\delta), R(\delta) \to 0$ as $\delta \downarrow 0$) with exact scalar shock speed $s = 1/3$ ($\theta = 1 - s = 2/3$, $1/\theta = 3/2 \notin \mathbb{Z}$). Inside the wedge $t/3 < x < t$, the true vanishing-viscosity limit is $v_{\mathrm{exact}} = \frac{3}{2}\delta$, whereas the exact Godunov cell averages satisfy
   $$v_j^n = \frac{3}{2}\delta + (-1)^{j-n} A(\delta) + o_{L^1}(1), \qquad A(\delta) = 4\sum_{k \ge 1\text{ odd}} \frac{1}{k\sinh(3\pi^2 k / \delta)} > 0,$$
   exhibiting persistent grid-scale checkerboard oscillations of nonvanishing amplitude $A(\delta)$ (hence no strongly convergent subsequence in $L^1_{\mathrm{loc}}$ as $h \downarrow 0$). By contrast, when $1/\theta \in \mathbb{Z}$ (e.g., $s = 1/2$, $1/\theta = 2$), all nonconstant Fourier harmonics vanish identically.
3. **Direct confirmation in `#918`'s official review:** The official verification report (`limits`) for accepted `#918` notes that the negative resolution is *"accurate for the literal closed-interval `[0,1]` statement of PC-1661 and Challenge.lean, but a maintainer should clarify"*, while leaving the intended open problem under a strict CFL margin ($0 < \delta_0 \le \lambda_i(u) \le 1 - \delta_0 < 1$) untouched and leaving `PC-1661` at `status: "open"` with an unprovable `Challenge.lean` target.

Please restrict the characteristic speed hypothesis in BOTH `PC-1661`'s `statement`/`still_open` and `Challenge.lean` (`upwindGodunovConverges`) from the closed interval $[0, 1]$ to a **strict interior CFL interval** $[\delta_0, 1 - \delta_0] \subset (0, 1)$ (or $(0, 1)$ uniformly bounded away from $0$ and $1$ on the small-BV state neighborhood), and record accepted submission `#918`'s exact endpoint obstruction at $\lambda = 1$. Suggested minimal replacement wording:

> **Statement (revised speed hypothesis):** "...with small but otherwise general initial total variation and characteristic speeds uniformly bounded strictly inside the CFL interval, i.e., $\lambda_i(u) \in [\delta_0, 1 - \delta_0] \subset (0, 1)$ for some fixed margin $\delta_0 > 0$ on a neighborhood of the reference state (excluding the zero-dissipation endpoint $\lambda_i = 1$, where accepted submission `#918` refutes strong $L^1_{\mathrm{loc}}$ convergence for $F(u,v) = (\log((2+e^u)/3),\, v+u)$ whenever $1/(1-s) \notin \mathbb{Z}$)."
>
> **Still open (revised):** "Accepted submission `#918` refutes strong $L^1_{\mathrm{loc}}$ convergence on the literal closed speed interval $[0, 1]$ via a linearly degenerate endpoint field $\lambda_2 \equiv 1$. Under a strict interior CFL margin $\lambda_i(u) \in [\delta_0, 1-\delta_0] \subset (0,1)$, determine whether the fully discrete upwind Godunov scheme converges in local spacetime $L^1$ as $h \downarrow 0$ to the vanishing-viscosity solution for general small-BV initial data with interacting shocks."

This correction preserves `#918`'s accepted `AI-checked` Grade-B credit and fixes both `PC-1661` and `Challenge.lean` so they capture the genuine strict-CFL open problem of Baiti–Bressan–Jenssen (2006) and Bressan (2024).

### Evidence and references

#### 1. Independent symbolic and numerical verification (`verify.py`)

Running `python3 -I -W ignore::RuntimeWarning verify.py` inside `PC-1661/` passes all assertions (exit code 0):

1. **Exact symbolic hyperbolicity, Lax Cole–Hopf identity, and small-BV family:** SymPy verifies $DF(u,v) = \begin{pmatrix} e^u/(2+e^u) & 0 \\ 1 & 1 \end{pmatrix}$ with $\lambda_1(u) \in (0, 1)$, $\lambda_2 \equiv 1 \in [0, 1]$, $f''(u) = 2e^u/(2+e^u)^2 > 0$, the exact discrete Cole–Hopf identity $u_j^{n+1} = u_j^n + f(u_{j-1}^n) - f(u_j^n)$ from $w_j^{n+1} = (2w_j^n + w_{j-1}^n)/3$, exact shock speed $s = (f(L)-f(R))/\delta = 1/3$, and $\lim_{\delta \downarrow 0} R(\delta) = \lim_{\delta \downarrow 0} L(\delta) = 0$.
2. **Direct upwind Godunov simulation vs. exact Poisson-summation oscillation formula ($N = 450$ steps, wedge interior $240 \le j \le 360$):**
   - At $\delta = \log(64) \approx 4.158883$ ($s = 1/3$, $\theta = 2/3$, $1/\theta = 3/2 \notin \mathbb{Z}$): exact PDE limit $v_{\mathrm{exact}} = 6.238325$, Fourier amplitude $A(\delta) = 6.47392798 \times 10^{-3}$, direct Godunov grid values match $v_{\mathrm{exact}} + (-1)^{j-n} A(\delta)$ to **`4.44e-15`** (machine epsilon!), with nonvanishing $L^1$ error `6.47392798e-03 > 0`.
   - At $\delta = 2.5$ ($s = 1/3$): $v_{\mathrm{exact}} = 3.750000$, $A(\delta) = 5.74794112 \times 10^{-5}$, direct Godunov matches $v_{\mathrm{exact}} + (-1)^{j-n} A(\delta)$ to **`4.47e-12`**.
   - **Control check at $s = 1/2$ ($\theta = 1/2$, $1/\theta = 2 \in \mathbb{Z}$, $\delta = \log 64$):** oscillation vanishes completely (`max|v_j^n - 2δ| = 3.73e-14`), confirming the exact integrality criterion $1/(1-s) \in \mathbb{Z}$.

#### 2. Verified primary sources and catalog snapshot

- **P. Baiti, A. Bressan, and H. K. Jenssen**, *"An Instability of the Godunov Scheme"*, *Commun. Pure Appl. Math.* 59 (2006), arXiv:math/0502125 (https://arxiv.org/abs/math/0502125, submitted 7 Feb 2005; posed source cited on `PC-1661`): Section 1, Eqs. `(u_godunov)`–`(v_godunov)` and Eq. `(1.5)` explicitly assume strict interior speeds $0 < \lambda < f'(u) < 1$.
- **A. Bressan**, *"One Dimensional Hyperbolic Conservation Laws: Past and Future"*, *J. Hyperbolic Differ. Equ.* (2024), arXiv:2310.16707 (https://arxiv.org/abs/2310.16707, submitted 25 Oct 2023; source cited on `PC-1661`): Section 3 writes the informal rescaling $\lambda_i(u) \in [0, 1]$ (`Eq. (la1)`), from which the closed interval was copied verbatim into `PC-1661` and `Challenge.lean`.
- **Accepted submission `#918`** (https://github.com/OpenRSI-Foundation/physics-commons/issues/918, status `AI-checked`, Grade `B`, `Claim: full solution`; commit `e88ba29c71524bfcab44c68e270396f4f79fbc1a` of `DTitovAI/physics-commons-research`, `pc-1661-godunov-endpoint/proof.md`, and official verification report `limits`).
- **Catalog snapshot audited:** `OpenRSI-Foundation/openrsi-physics` commit `742c28af8d0e150fa3a8535785bf1d32df3d883c`, `data/commons_founding.json` and `data/commons_contributions.json`.

#### 3. Verbatim excerpt from `commons_founding.json`

- `status`: `"open"`
- `checker`: `"checker for a scoped milestone"`
- `verification`: `"lean"`
- `statement`:
  > "Consider $u_t+f(u)_x=0$ on the real line for a strictly hyperbolic system, with small but otherwise general initial total variation and characteristic speeds normalized to lie in $[0,1]$. The piecewise constant, fully discrete Godunov scheme uses a grid with $\Delta x=\Delta t=h$. It solves the local jump problems at cell boundaries for one time step and resets each cell value to the average of the resulting profile in that cell. For these nonnegative speeds, the update is $u_{j+1,k}=u_{j,k}+f(u_{j,k-1})-f(u_{j,k})$, with $j,k$ labeling time and space. Do the approximate profiles converge in local spacetime $L^1$ as $h\downarrow0$ to the small-variation admissible evolution selected by vanishing viscosity, including for solutions with interacting shocks? A proof must justify convergence from the assumptions on the flux and initial data, even though the averaged profiles can acquire large total variation."

### Affected submission

https://github.com/OpenRSI-Foundation/physics-commons/issues/918 (accepted `AI-checked` Grade-B credit preserved in full; its counterexample strictly settles the closed-interval `[0, 1]` formulation while leaving the strict-CFL problem open)
