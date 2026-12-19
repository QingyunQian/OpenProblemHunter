# Global Nonlinear Stability of Subextremal Kerr–Newman Black Holes under the Asymptotically Flat Einstein–Maxwell Equations

This proposal formalizes the central open problem in asymptotically flat ($\Lambda = 0$) charged mathematical general relativity: whether every subextremal Kerr–Newman black hole $(M_0, a_0, Q_0)$ ($M_0 > 0, Q_0 \neq 0, a_0^2 + Q_0^2 < M_0^2$)—including the non-rotating charged Reissner–Nordström subfamily ($a_0 = 0, 0 < |Q_0| < M_0$)—is globally nonlinearly asymptotically stable under smooth, small asymptotically flat perturbations of the coupled $(3+1)$-dimensional Einstein–Maxwell equations. Building directly on the 2025–2026 frontier—Fang–Giorgi–Wan's Mass-Centered GCM gauge (`arXiv:2510.10811`, `2510.10814`), Hintz's separation and real-axis mode stability (`arXiv:2609.33661`, Sep 2026), and Xu–Sang–Dai's completion of closed-upper-half-plane linear mode stability (`arXiv:2612.14297`, Dec 9, 2026)—global nonlinear stability in electrovacuum ($\Lambda = 0$) remains completely open.

## Contents

- `title.txt` — Proposal issue title.
- `issue.md` — Full 12-heading Physics Commons `[New problem]` submission.
- `verify.py` — Geometric-PDE calibration and negative-control suite verifying the subextremal Kerr–Newman Smarr formula and Christodoulou–Ruffini first law, direct $(3+1)$ tensor residuals of $G_{\mu\nu} - 2 T_{\mu\nu}(F) = 0$, $R = 0$, $\nabla_\mu F^{\mu\nu} = 0$, and Gauss flux $= Q$ to $< 10^{-10}$, strict positivity of the decoupled Reissner–Nordström Regge–Wheeler–Zerilli potentials $V_\pm^{(\ell)}(r)$, Kerr–Newman prograde/retrograde equatorial photon spheres and superradiant band, and extremal/superextremal negative controls (`~ 0.013 s`).
- `verification_output.txt` — Captured deterministic stdout from running `verify.py`.

## Running the verification suite

```bash
python3 -W error -B verify.py
```
