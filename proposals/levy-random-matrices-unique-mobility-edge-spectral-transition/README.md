# Unique Mobility Edge and Full GOE-to-Poisson Spectral Transition in Heavy-Tailed $\alpha$-Stable Lévy Random Matrices ($0 < \alpha < 1$)

This proposal formalizes the central open problem in the spectral theory of heavy-tailed random matrices: whether real symmetric $N \times N$ $\alpha$-stable **Lévy random matrices** with tail exponent $0 < \alpha < 1$ exhibit (1) a **unique** positive mobility edge $E_{\mathrm{mob}}(\alpha) > 0$ solving the deterministic self-consistent equation $\lambda(E, \alpha) = 1$ across the entire intermediate range $\alpha \in (0, 1)$ (ruling out multiple crossings or re-entrant localized/delocalized spectral islands, whereas Aggarwal, Bordenave, and Lopatto `arXiv:2210.09458` proved uniqueness only in the asymptotic limits $\alpha \to 0^+$ and $\alpha \to 1^-$), and (2) the complete local eigenvalue statistics phase transition from **GOE sine-kernel universality** throughout $(-E_{\mathrm{mob}}(\alpha), E_{\mathrm{mob}}(\alpha))$ to **Poisson statistics** throughout $|E| > E_{\mathrm{mob}}(\alpha)$.

## Contents

- `title.txt` — Proposal issue title.
- `issue.md` — Full 12-heading Physics Commons `[New problem]` submission matching `submit-problem.yml`.
- `verify.py` — Exact analytical and finite-size random-matrix calibration verifying: (1) strict uniqueness of the positive root $\lambda(E, \alpha) > 0$ of the Aggarwal–Bordenave–Lopatto / Tarquini–Biroli–Tarzia quadratic equation and exact closed-form band-center value $\lambda(0, \alpha) > 1$ for all $\alpha \in (0, 1)$ (`a=0.2: 1.8251` through `a=0.9: 131.4399`, tending to $1^+$ as $\alpha \to 0^+$); (2) exact diagonalization of $N = 240$ symmetric $\alpha$-stable Lévy matrices ($\alpha = 0.6$, 10 draws) showing central delocalization and GOE spacing ratio (`<r> = 0.5291`, median $\mathrm{IPR} = 0.0647$) versus tail localization and Poisson-like spacing (`<r> = 0.3580`, median $\mathrm{IPR} = 0.4941$, `7.6x` jump); (3) Gaussian GOE ($\alpha = 2$) negative control showing uniform delocalization (`<r> = 0.5411 / 0.5287`, median $\mathrm{IPR} = 0.0123 \approx 3/N$); and (4) asymptotic scaling regimes $|\log\alpha|^{-2/\alpha}$ and $(1-\alpha)^{-1}$ (`< 1.0 s`).
- `verification_output.txt` — Captured deterministic stdout from running `verify.py`.

## Running the verification suite

```bash
python3 -W error -B verify.py
```
