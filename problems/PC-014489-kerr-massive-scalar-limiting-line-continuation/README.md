# PC-14489 (`PC-014489`): Continuation of the Fundamental Massive Kerr Scalar Mode Across Its Limiting Line

## Problem Summary

Consider linear perturbations of a massive scalar field of mass $\mu$ on an asymptotically flat Kerr black hole of mass $M$ and angular momentum $aM$ in the angular sector $\ell = m = 1$, with time dependence $\exp(-i\omega t)$ and radial wave number $\alpha = \sqrt{\omega^2 - \mu^2}$. Starting from the massless Schwarzschild fundamental quasinormal mode ($a/M = 0, M\mu = 0$), increase $a/M$ at $\mu = 0$ to a fixed subextremal spin near one, and then increase $M\mu$ at that fixed spin. Along the limiting curve in Fig. 10 of Cavalcante, Richartz, and Carneiro da Cunha (`arXiv:2408.13964`), both $\operatorname{Re}\alpha$ and $\operatorname{Im}\omega$ reach zero.

1. As $\mu$ increases past that curve, does the same pole persist under an ingoing horizon condition and the outgoing condition at infinity continued from the radiating branch?
2. If it persists, what is the sign of $\operatorname{Im}\omega$?

## Main Result

- **Persistence:** **Yes.** Under the unique analytic continuation of the radiating-branch outgoing condition (characterized via complex scaling $r = r_+ + e^{i\theta} s$ with $\theta \in (\pi/2, \pi)$, equivalently the Confluent Heun connection condition in $\operatorname{Im} z > 0$ of `arXiv:2408.13964`), the same isolated simple pole persists analytically past the limiting curve $\mu = \mu_{\mathrm{lim}}(a/M)$ for every spin $0 \le a/M < (a/M)_c \approx 0.99946597$ on which the vertical path reaches Fig. 10, and likewise along the entire damped-mode (DM) sheet up to and including exact extremality $a/M = 1$ ($M\mu_{\mathrm{lim}}(1) = 0.870749184\dots$).
- **Sign of $\operatorname{Im}\omega$:** **$\operatorname{Im}\omega > 0$ (strictly positive)** for $\mu > \mu_{\mathrm{lim}}(a/M)$, driven by the exact identity $\operatorname{Re}\omega \cdot \operatorname{Im}\omega = \operatorname{Re}\alpha \cdot \operatorname{Im}\alpha$ as $\operatorname{Re}\alpha$ crosses $0$ transversely from $+$ to $-$ while $\operatorname{Im}\alpha = -\sqrt{\mu_{\mathrm{lim}}^2 - \omega_{\mathrm{lim}}^2} < 0$ remains strictly negative.
- **Physical Interpretation (Non-Instability):** Because $\operatorname{Im}\alpha < 0$ (spatially exponentially growing at infinity, $R(r) \sim r^{-1+\chi} e^{+|\operatorname{Im}\alpha| r_*}$) and $\operatorname{Re}\omega > m\Omega_+$ (above the superradiant threshold), the continued $\operatorname{Im}\omega > 0$ pole lies on the **unphysical (second) Riemann sheet** of the retarded Green's function—even in Schwarzschild ($a/M = 0$, $M\mu_{\mathrm{lim}}(0) = 0.535073804\dots$)—and does **not** represent a normalizable mode instability.
- **Stokes Phenomenon & Literature Resolution:** At $\mu = \mu_{\mathrm{lim}}$, the real positive $r$-axis hits the Stokes ray $\arg(i\alpha r) = 0$. The exact real-axis flux identity $\mathcal{J}[R_{\mathrm{in}}] = -2Mr_+(\omega_{\mathrm{lim}} - m\Omega_+) = |A_+|^2(-q_{\mathrm{lim}} S)$ holds with strictly positive Stokes multiplier $S > 0$. Unmodified Leaver continued fractions hit a Pincherle Stokes cut ($\sqrt{-4bq} \in i\mathbb{R}$) at $\operatorname{Re}\alpha = 0$ and jump discontinuously to the opposite lower-half-$r$-plane branch for $\operatorname{Re}\alpha < 0$, explaining why quasi-resonances disappear from unmodified Leaver searches (`arXiv:gr-qc/0605013`).
- **Near-Extremal Exceptional-Point Dichotomy:** For ultra-near-extremal spins $a/M > (a/M)_c \approx 0.99946597$ (above the $n=0/n=1$ exceptional point of `arXiv:2408.13964` and `arXiv:2511.16640`), the straight vertical path $(0,0) \to (a/M,0) \to (a/M,\mu)$ remains on the zero-damping mode (ZDM) sheet ($\operatorname{Im}\omega < 0$, $\operatorname{Re}\alpha > 0$) and never encounters the Fig. 10 limiting curve, which on $a/M \in ((a/M)_c, 1]$ lies on the DM sheet.

## Contents

- `proof.md`: Complete analytical proof (complex-scaled Sibuya analyticity, Implicit Function Theorem persistence, exact sign law, real-axis Wronskian flux & Stokes phenomenon, Leaver Pincherle cut analysis, non-instability theorem, EP dichotomy, and exact $a/M = 1$ DCHE continuation).
- `verify_all.py`: Self-contained independent verification script implementing five numerical methods (complex-rotated-ray ODE Wronskian, multi-domain Chebyshev spectral collocation, direct Confluent Heun $z$-plane solver, Leaver continued fraction, and extremal $a/M = 1$ DCHE contour solver).
- `verification_output.txt`: Exact stdout of `verify_all.py` passing all assertions.
- `log.md`: Concise research and verification log.
- `trace/session_trajectory_redacted.jsonl`: Redacted session trace.
- `SHA256SUMS`: SHA-256 checksums of all tracked files in this directory.

## Reproducibility

```bash
python3 verify_all.py
```

Requires only Python 3 with `numpy` and `scipy`.
