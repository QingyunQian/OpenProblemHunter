# Research Log — PC-002455

## Phase 1: Literature & Reference Code Extraction
- Opened and read verbatim the problem source `arXiv:2310.00776` (Ames & Andréasson, CQG 41, 073001, 2024), Section 3.3.1, identifying the exact oblate Gaussian disk ansatz $\Phi_{\mathrm{disk}}(E, L_z) = (E_0 - E)_+^k L_0^{-1}\exp(+L_z^2 / L_0^2)$ with positive exponent $+L_z^2 / L_0^2$ and $L_0$ decreased to increase flattening.
- Opened and read verbatim `arXiv:1603.05404` (Ames, Andréasson & Logg, CQG 33, 155008, 2016), extracting Eqs. (12)–(16), weak forms (26)–(29), Tables 1–2 benchmarks (`GP-A`, `GP-B`, `EV` disk, `EVR` rotating disk), and composite ansatz conventions.
- Opened and inspected the open-source GECo repository (`https://github.com/anderslogg/geco`): `geco/evsolver.py`, `geco/solverbase.py`, `geco/anderson.py`, `geco/physicalquantities.py`, `geco/cppcode/EVAnsatz.h`, `geco/cppcode/EV-E-Polytropic-L-Gaussian.h`, `demos/ev_oblate.py`, `demos/ev_multi_component.py`, and `demos/evr_disk.py`.

## Phase 2: Exact Polar Q1 FEM Solver Construction & Relativistic Benchmarking
- Derived the polar $(r, \theta)$ quarter-disk weak forms of Eqs. (26)–(29), verifying exact analytical cancellation of all $1/r$ and $1/\rho$ coordinate factors, and implemented exact closed-form Dawson-function $s$-moments with double-smooth trigonometric $h(\phi)$ Gauss–Legendre quadrature.
- Verified our 2D solver against exact 1D Schwarzschild-coordinate TOV ODE integration for `GP-A` and `GP-B`: achieved $<0.04\%$ accuracy in $1/K$, $E_b$, $Z_c$, exact $O(h^2)$ mesh convergence, $M_{\mathrm{flux}} = 1.000000$, and $GRV_2 = 4.9\times 10^{-5}$.
- Verified exact fixed-point equivalence ($\max|\Delta\nu| = 7.2\times 10^{-11}$) between placing $8\pi B\Phi_{11}$ on the RHS (Ames–Andréasson–Logg 2016 Eq. 27, allowing pre-factored constant sparse LU) and on the LHS (`geco/evsolver.py`), and accelerated assembly via precomputed CSR quadrature/derivative matrices.
- Verified the 4-PDE rotating solver (`EVR`, $\omega \ne 0$) against Ames–Andréasson–Logg (2016) Table 2 (`E0 = 0.942, k = 1.6, L0 = 1.27`), matching $\mathcal{J} = 1.1821$ vs. published $1.1761$ ($0.5\%$).

## Phase 3: Pure-Disk Breakdown Diagnosis & Halo-Extended Theory
- Discovered via Fréchet power iteration that pure-disk breakdown at $L_0^{\mathrm{fold}}(0) \approx 1.424$ ($E_0 = 0.942, k = 1.5$) is a continuum saddle-node bifurcation ($\mu_{\max}(DF) \nearrow +1$).
- Caught and diagnosed a crucial numerical pitfall: below $L_0^{\mathrm{fold}}(0)$ (e.g. $L_0 = 1.40$), a polar grid can converge to a spurious 1-cell singular equatorial ring that fails 3-level mesh refinement ($1/K: 421 \to 67{,}857 \to 744{,}193$, $\mathrm{asp}_{\mathrm{rms}} \propto \Delta\theta \to 0$, $GRV_2 \approx 44\%$, auxiliary Eq. (16) error $>110\%$).
- Derived the exact two-component Fréchet decomposition and logarithmic thin-band stability criterion $f_{\mathrm{disk}}^{\mathrm{crit}} a_{\max}^2 \ln a_{\max} = C_* \approx 2.0$, predicting $L_0^{\mathrm{fold}}(\lambda) \sim \Lambda_{\max}^{\mathrm{halo}}/\sqrt{\ln\lambda} \to 0$ and $\mathrm{asp}_{\mathrm{rms,disk}} \sim c/\sqrt{\ln\lambda} \to 0$, and proved local contraction for arbitrary $L_0 > 0$ at sufficiently large $\lambda$ whenever the standalone halo is iteratively contractive ($\mu_{\mathrm{breath}}^{\mathrm{halo}} < 1$).

## Phase 4: Controlled Sweeps, 3-Level Mesh Refinement, and Generality Checks
- Executed controlled identical-protocol comparisons across undamped Picard ($\theta=1$), damped Picard ($\theta=0.5$), and Anderson($m=3$) from both spherical-ball and analytic `geco._init` seeds; all confirmed strict extension of $L_0$ and strict separate disk thinning.
- Verified $O(h^2)$ convergence across three nested grids ($48\times 24 \to 96\times 48 \to 144\times 72$) for halo-extended solutions well below $L_0^{\mathrm{fold}}(0)$ (down to $L_0 = 0.72$, $\mathrm{asp}_{\mathrm{rms,disk}} = 0.2629$, $GRV_2 = 1.3\times 10^{-4}$), fold convergence across $48\times 24 \to 72\times 36 \to 96\times 48$, outer-radius convergence ($R = 50, 80, 120$), literal `_flat` vs. exact Schwarzschild outer BCs, and quadrature invariance ($n_{\mathrm{GL}} = 24$ vs. $32$).
- Confirmed generality across second disk exponent ($k = 2.0$), anisotropic collisionless halo H3, low-index extended halo H4, and rotating 4-PDE spacetimes (`EVR`), and confirmed the predicted instability contrast for super-condensed $k_h = 2.5$ halo H2 (whose standalone iteration fails with $B \to 0$).

## Phase 5: End-to-End Automated Verification & Packaging
- Packaged self-contained `verify_all.py` covering all 6 independent verification suites with quantitative assertions, captured complete clean `verification_output.txt`, exported the full redacted live session trajectory, generated `SHA256SUMS`, and ran repository CI and zero-leak audits.


## Revision of 31 December 2026

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/13795#issuecomment-8206813455) · [Previous version](https://github.com/QingyunQian/OpenProblemHunter/tree/03f806769d223da84c3f4c4a382b49648377a39b/problems/gravitation/PC-002455-einstein-vlasov-halo-disk-convergence). The second pure-disk branch pointed out in review invalidates the claimed ordering. I withdraw the old fold and extreme-halo tables and the asserted large-weight laws, and replace them with explicitly seeded continuations at four resolutions.

Revised with OpenAI Codex (GPT-6). The prior session material is historical.
