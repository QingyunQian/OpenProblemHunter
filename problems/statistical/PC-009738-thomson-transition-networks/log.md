# Research Log — PC-009738: Power-Law Degree Tails in Thomson Transition Networks

## Phase 1 — Literature Verification and Problem Scoping
- Opened and read primary sources directly:
  - Mehta, Chen, Chen, Kusumaatmaja, Wales, *Phys. Rev. Lett.* **117**, 028301 (2016) (`arXiv:1605.08459v2`), confirming the exact Thomson benchmark sizes $N \in \{132, 135, 138, 141, 144, 147, 150\}$ in Table 1, Fig. 3 (betweenness centrality at $N=138$), Fig. 4 (degree vs energy at $N=138$), and the open statistical question in Section IV citing Clauset–Shalizi–Newman (2009).
  - Morgan, Mehta, Wales, *PCCP* **19**, 25498 (2017) (`arXiv:1709.02046v1`), confirming CSN methodology and their findings on Morse clusters (power law rejected), $\mathrm{LJ}_{14}$ ($p = 0.07$, lognormal indistinguishable at $R = 0.80, p = 0.41$), and glassy solids.
  - Clauset, Shalizi, Newman (2009, `arXiv:0706.1062`), Broido & Clauset (2019, `arXiv:1801.03400`), Niroomand et al. (2024, `10.1039/d3dd00204g`), and the Cambridge Cluster Database Thomson energy table (`wales.ch.cam.ac.uk/~wales/CCD/Thomson/table.html`).

## Phase 2 — Exact Riemannian C++17 Engine Engineering and Self-Tests
- Derived singularity-free Cartesian-embedded Riemannian gradient, analytic Hessian-vector product (HVP), and exact $2N \times 2N$ Riemannian Hessian with exact $SO(3)$ rotational zero-mode basis on $(S^2)^N$.
- Caught and resolved three key numerical engineering subtleties via automated self-tests:
  1. **IEEE-754 energy roundoff near minima:** At $E \sim 10^4$, $\operatorname{ULP}(E) \sim 2 \times 10^{-12}$ stalls Armijo energy line searches around $\|g\| \sim 10^{-6}$. Adding gradient-norm decrease acceptance within $2 \times 10^{-13}|E|$ drove $\|g^{\mathrm{R}}\|_2 < 10^{-11}$ reliably across all sizes ($N=12$ to $150$), matching CCD global minima to all 11 significant digits.
  2. **Physical kick scaling & Rodrigues Stone–Wales perturbations:** Unscaled kicks ($\sim 0.45$ rad) collided particles on dense spherical crystals ($d_{\mathrm{typ}}(N) = \sqrt{8\pi / (\sqrt{3} N)}$). Scaling perturbations by $d_{\mathrm{typ}}$ and using exact Rodrigues bond rotations around nearest-neighbor midpoints lifted saddle convergence to $> 98\%$ yield.
  3. **Pure Kumeda–Munro–Wales hybrid eigenvector-following:** Replacing per-iteration $O(N^3)$ dense Hessian diagonalizations with warm-started Lanczos + persistent tangent-space L-BFGS and 2-pass orthogonal-subspace Lanczos index-1 certification (plus dense Hessian fallback on borderline $\lambda_2$) accelerated saddle finding by $> 40\times$ with $98.4\%$ overall convergence across $179{,}786$ attempts.

## Phase 3 — Production Campaigns, Growth Trajectories, and Protocol Invariance
- Constructed 10 OPTIM-style L-BFGS networks across $N = 120, 132, 135, 138, 144, 150$, including an 8-stage deep growth study on $N = 132$ ($40{,}726$ converged saddles, $V=722, E=4{,}585$), our largest 2,040-minimum / 7,238-edge landscape at $N = 150$, and matched protocol controls (`uniform`, `mixed`, `funnel`) at $N = 132$ and $N = 138$.
- Vectorized exact discrete Hurwitz-zeta MLE (safeguarded Newton–Raphson on $\ln\zeta(\alpha, k_{\min})$) and exact partial-sum CDF evaluation for fast parallel $B = 2{,}500$ semi-parametric CSN bootstraps and exact discrete Vuong / nested LR tests against TPL, LN, SE, and EXP.

## Phase 4 — Discovery of L-BFGS Valley-Ridge Overshoot & Strict Gradient-Flow IRC Controls
- Independent coordinate-level verification (`verify_all.py`) confirmed 100% of sampled saddles were exact index-1 transition states ($\|g\| < 10^{-10}$, strictly 1 negative eigenvalue via SciPy `eigh`), while flagging ~10% of L-BFGS triplets where L-BFGS stepped past an ultra-shallow valley-ridge shoulder into a lower minimum.
- Implemented strict small-step Riemannian steepest-descent ODE integration (`--irc`, max angular move $0.004\,d_{\mathrm{typ}}$ until $\|g^{\mathrm{R}}\|_2 < 5 \times 10^{-3}$) and rebuilt controlled matched-seed strict-IRC networks (`N120_irc`, `N132_irc`, `N138_irc`).
- Result: Intrinsic global-minimum hub dominance ($k_{\mathrm{gmin}} = 265/470$ at $N=132$, $517/685$ at $N=138$), exponent $\hat\alpha$, and every CSN/Vuong statistical conclusion proved invariant between strict gradient-flow IRC and OPTIM L-BFGS (quantifying only a ~6–10% L-BFGS inflation of $k_{\mathrm{gmin}}$).

## Phase 5 — Physical Mechanism & Final Independent Verification
- Verified universal energy-degree scaling $\ln k = a - \gamma(E - E_{\mathrm{gmin}}) + \varepsilon$ ($\gamma \approx 7.1\text{--}8.7$, $r \approx -0.70$, $\operatorname{std}(\ln k) \approx 0.94$) and unimodal/left-skewed $\rho(E)$ ($\sigma_E \approx 0.08$), yielding the exact analytical lognormal-with-near-power-law-tail explanation.
- Ran `verify_all.py` across all 13 datasets (`ALL SUITES PASSED`), including synthetic positive/negative calibration tests, Brandes betweenness centrality verification, and fixed-$k_{\min}$ curvature scans.
