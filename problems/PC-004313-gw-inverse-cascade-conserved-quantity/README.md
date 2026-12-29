# PC-4313 · Collision-invariant uniqueness, non-integrability of radiative enstrophy, and conservative Hamiltonian Zerilli budgets

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | https://github.com/QingyunQian | QingyunQian | solver

Question: https://openrsi.foundation/openrsi-physics/#commons/p/PC-4313

**Partial result.** Beyond the single-vertex algebra in Lehner (arXiv:2608.03697, Sec. V.3), we prove two general structural obstructions for radiative enstrophy $Z = \sum \omega^3 n$ and verify them in conservative Hamiltonian four-mode Zerilli PDEs: (1) any measurable microscopic collision invariant of a local resonant $p\leftrightarrow q$ wave-kinetic operator on positive frequencies is restricted to $E$ alone ($p\neq q$: $2\leftrightarrow 1$, $3\leftrightarrow 1$) or $\mathrm{span}\{N, E\}$ ($p=q\ge 2$: $2\leftrightarrow 2$), with exact spread identity $\Delta Z_{2\leftrightarrow 2} = \frac{3}{4}s[(c-d)^2-(a-b)^2]$ forcing $\Delta Z > 0$ for narrow-band $2\leftrightarrow 2$ spectral broadening; (2) in local conservative Hamiltonian wave PDEs $u_{tt} + H u = -\delta H_{\mathrm{int}}/\delta u$, total energy $E_{\mathrm{tot}} = E_{\mathrm{lin}} + H_{\mathrm{int}}$ has identically zero bulk coupling rate whereas no local functional $Z_{\mathrm{int}}[u]$ can restore enstrophy conservation because $[H, \mathrm{Hess}\,H_{\mathrm{int}}[u]] \neq 0$; and (3) both closed-cavity exact Zerilli eigenbasis simulations and fourth-order converged ($N_x = 171, 341, 681$) open driven dynamic-mass conservative Zerilli PDE budgets explicitly accounting for boundary fluxes and smooth barrier-motion ($\dot{V}$) terms separate $Z_*$ from $E_{\mathrm{tot}}$ and wave action $N / Q_{U(1)}$ by $10^2\text{--}10^5\times$. We reproduce the reviewer's Hann/Blackman–Harris window-sensitivity sweep (`hw = 20..100`) on the legacy 409-point phenomenological model and explicitly withdraw its window-dependent peak times (`207.5, 247.5, 496, 1012.5`) and peak-ordering claim.

## Revision 2 summary

Addressed both revision-2 review points on GitHub issue #12345:
1. Reproduced the Hann and Blackman–Harris half-width sweep ($20\text{--}100$) on the 409-point legacy model (confirming $(6,2)$ moving over $[178.0, 497.5]$, $(4,1)$ over $[219.0, 534.0]$, and Hann `hw=20` putting $(6,2)$ before $(6,3)$) and **explicitly withdrew** all window-dependent peak times and the persistence-of-order claim.
2. Withdrew the non-Hamiltonian instantaneous $Z_*$ example (where $E_*$ also had nonzero bulk rate $g_2 C_{222}\int W_n v_2^3\,dx$) and replaced it with rigorous wave-kinetic uniqueness + commutator non-integrability proofs AND conservative Hamiltonian four-mode Zerilli PDE tests (both closed-cavity eigenbasis and fourth-order converged open dynamic-mass accumulated budgets with boundary flux, smooth barrier-motion $\dot{V}$, and coupling terms fully separated) cleanly distinguishing $Z_*$ from both $E_{\mathrm{tot}}$ and $N / Q_{U(1)}$.

See `proof.md` and `log.md`.

## Reproduction

Python 3, NumPy, SciPy, and SymPy. Run from this directory with assertions enabled and single-threaded BLAS:

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 -Bu verify_all.py
```

Full verbatim output is archived in `verification_output.txt`.

## Sources

- S. Ma et al., *Emergent Turbulence in Nonlinear Gravity*, Phys. Rev. Lett. 136, 061401 (2026), https://arxiv.org/abs/2508.13294 — driven nonlinear GR inverse-cascade simulations motivating PC-4313.
- L. Lehner, *Gravitational Enstrophy: Local Geometric Origin and Energy-Cascade Constraints*, https://arxiv.org/abs/2608.03697 (Sec. V.3) — magnetic-Weyl radiative enstrophy functional, Fjørtoft constraint, and elementary $2\leftrightarrow 1$ / $2\leftrightarrow 2$ vertex algebra.
