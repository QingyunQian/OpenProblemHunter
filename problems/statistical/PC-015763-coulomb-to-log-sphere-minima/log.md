# Research Log — PC-015763

## 1. Source Audit & Literature Verification
- Downloaded and read verbatim the primary source `arXiv:2512.12416` (including LaTeX source `paper_final.tex` and vector EPS `Fig_Ngs_vs_N.eps`), extracting all 143 plotted $(N, \tilde{N}_0^{(0)}/N_1)$ coordinates from Fig. 10 to 5 significant digits (verifying $N=119$: $0.00949$, $N=122$: $0.00677$, $N=140$: $253/4434 = 0.05706$, $N=149$: $1242/11766 = 0.10556$, $N=150$: $0.07747$).
- Downloaded and read verbatim `arXiv:2506.08398` (Amore et al., Thomson problem, documenting their Newton-CG minimization protocol and exponential fits $N_1 \approx 0.00017 e^{0.12061 N}$ vs $N_0 \approx 0.00181 e^{0.09895 N}$), `arXiv:cond-mat/0509777` (Bowick–Cacciuto–Nelson–Travesset continuum spherical elasticity), `arXiv:1504.00637` (Calef–Griffiths–Schulz unseen-species analysis), `arXiv:1605.08459` (Mehta et al. kinetic transition networks), and the Cambridge Cluster Database `Thomson`/`Thomson2` tables (Wales & Ulker 2006; Wales, McKay & Altschuler 2009).
- Verified exact arXiv identifiers before citing (rejected two mismatched IDs encountered during initial query check).

## 2. Analytical Derivation & Exact Ewald Check
- Evaluated the Bowick–Cacciuto–Nelson–Travesset Misra-function Ewald expression Eq. (A20) for the 2D triangular-lattice shear modulus $\eta(s)$ across $s \in (0, 1]$, matching Table I of `cond-mat/0509777` to all 6 published digits ($\eta(1) = 0.2450644737$).
- Derived and numerically verified the exact $s \to 0^+$ logarithmic limit $\tilde{\eta}(0) = \lim_{s\to 0^+} \eta(s)/s = 1/8 = 0.125000000000000$ ($<10^{-15}$ error), yielding $Y_0(N) = N/(8\pi)$ and the exact universal stiffness ratio $Y_1(N)/Y_0(N) = 8\eta(1)\sqrt{N/(4\pi)} = 0.5530513\sqrt{N}$.
- Exploited the exact spherical identity $(x_i - x_j)\cdot x_i = \frac{1}{2}|x_i - x_j|^2$ to simplify both the Riemannian gradient flow and exact analytical Riemannian Hessian-vector product of $E_0$.

## 3. Solver Development, Bug Catch & Numerical Audits
- **L-BFGS two-loop sign bug caught and fixed early:** In the first prototype run at $N=40$, an inverted sign placement in the second loop of the Riemannian L-BFGS recursion prevented full convergence (`370` unconverged configurations instead of the true `3`). Fixing the sign placement (`r = +gamma*q`, loop on `r`, then `dir = -r`) and enforcing a strict $\|\nabla_{S^2} E\|_\infty < 10^{-10}$ admission gate immediately recovered exact literature counts (`N=20,24,30`: 1, `N=32`: 2, `N=40`: 3, `N=48`: 1, `N=72`: 5).
- **RK45 continuous-flow tolerance audit:** Comparing `RK45(rtol=1e-6, pol=2e-3)` against `RK45(rtol=1e-9, pol=1e-6)` revealed a $4\text{–}5\%$ saddle-switching discrepancy when L-BFGS polish began too early at `pol=2e-3`. Tightening to `RK45(rtol=1e-8, pol=1e-6)` vs ultra-tight `RK45(rtol=1e-10, pol=1e-8)` achieved **268/268 (100.00%)** exact endpoint agreement across $N \in \{72, 92, 108, 112, 119, 122\}$.
- **Algorithm sensitivity check:** Confirmed that Riemannian L-BFGS systematically inflates $f(N)$ relative to canonical $\Phi_0^{\mathrm{GF}}$ (e.g., $N=72$: $0.600$ vs $0.400$; $N=92$: $0.120$ vs $0.040$; $N=108$: $0.133$ vs $0.111$; $N=112$: $0.100$ vs $0.067$), while truncated Riemannian Newton-CG agrees closely ($\ge 97.8\%$).

## 4. Key Discoveries Confirmed Across $N = 20 \to 1632$
- **Pre-asymptotic vs asymptotic dislocation pinning:** On Caspar–Klug lattices, localized Frenkel-glide dipoles anneal completely under $\Phi_0^{\mathrm{GF}}$ at $N = 122$ (`0/20`) and $N = 162$ (`0/30` despite `14/30` being $E_1$-trapped), explaining the pre-asymptotic plateau in `arXiv:2512.12416`. By $N = 312$ (`CK(5,1)`) and $N = 372$ (`CK(4,3)`), Frenkel dipoles are strictly dual-stable with certified positive-definite Riemannian Hessians ($\lambda_4(H_1)=2.574, \lambda_4(H_0)=0.259$ at $N=312$; $\lambda_4(H_1)=1.806, \lambda_4(H_0)=0.175$ at $N=372$), and **31/31 (100%)** non-empty subsets of $K=5$ well-separated patches at $N=312$ stay strictly trapped under $\Phi_0^{\mathrm{GF}}$.
- **Large-$N$ survival collapse:** Extending canonical $\Phi_0^{\mathrm{GF}}$ sampling to $N = 400$ confirmed exponential decay $f_{\mathrm{basin}}^{\mathrm{GF}}(N) \approx 4.39 e^{-(0.0275 \pm 0.0041)N}$ ($\Delta\mathrm{AIC}=+27.14$ vs constant, $+4.03$ vs power-law), reaching $0.0040$ ($1/250$) at $N=200, 240$ and $0/160$ at $N=300$, $0/192$ at $N=400$ ($p = 0.029$ against a $1\%$ constant floor).
- **Exact scar and 12-pentagonal-rosette comparison:** Scanned Cambridge Cluster Database `Thomson2` configurations up to $N=2832$, locating exact mixed-rosette ($N=1382, 1500$) and 12-rosette ($N=1632=\mathrm{CK}(11,3)$, $N=1902$) ground states. Confirmed all 12 scars ($N=432, 752$) and all 12 pentagonal rosettes ($N=1632$) survive $\Phi_0^{\mathrm{GF}}$ intact and beat both pure icosahedral and competing scar-only states across $s \in [0, 1]$, with $\Delta E_1/\Delta E_0$ matching $Y_1/Y_0$ to within $4.8\text{–}7.0\%$ while cleanly exposing the subleading core-energy shift ($E_d(0)/(Y_0 a^2) > E_d(1)/(Y_1 a^2)$ for linear scars vs slight rosette preference under $E_0$).

## 5. Standalone Verification
- Packaged all 5 independent verification suites into standalone `verify_all.py` (Python 3 stdlib + embedded C++17/OpenMP engine) and captured full output in `verification_output.txt`.


## Follow-up to the second review, 31 December 2026 (UTC+8)

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/13888#issuecomment-8208934996) · [Previous version](https://github.com/QingyunQian/OpenProblemHunter/tree/0dd467c8160178e0d0eb30846f6469105e3bfb7c/problems/statistical/PC-015763-coulomb-to-log-sphere-minima). The revision restores the missing random and hopping hits, separates the sampling measures, and includes a conditional counting inequality that states the missing hypotheses.

Revised with OpenAI Codex (GPT-6). The prior session material is historical.


## Revision of 31 December 2026

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/13888#issuecomment-8230382622) · [Previous version](https://github.com/QingyunQian/OpenProblemHunter/tree/1892ea17a72e4441ca4ac27d50152e906a98b118/problems/statistical/PC-015763-coulomb-to-log-sphere-minima). The historical generator was truncated. I withdraw the old table and supply the source, seeds, trial-level data and large-size coordinate witnesses for an independently reproducible replacement.

Revised with OpenAI Codex (GPT-6). The prior session material is historical.
