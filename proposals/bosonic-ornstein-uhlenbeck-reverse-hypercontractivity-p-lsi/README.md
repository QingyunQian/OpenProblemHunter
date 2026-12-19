# Exact $p$-Logarithmic Sobolev Constant ($0 < p < 1$) and Reverse-Hypercontractivity Threshold of the Bosonic Quantum Ornstein–Uhlenbeck Semigroup

This proposal formalizes the open functional-inequality problem in open quantum systems and bosonic quantum optics of determining the exact $p$-logarithmic Sobolev constant $\alpha_p(\beta)$ for $0 < p < 1$ (and $p \to 0^+$) and the sharp reverse-hypercontractivity threshold of the canonical GNS-symmetric single-mode (and multimode) **bosonic quantum Ornstein–Uhlenbeck (thermal attenuator) semigroup** $\Phi_t = e^{-t\mathcal{L}_\beta}$ ($\beta > 0$). Whereas the forward range $p \ge 1$ is completely solved by Beigi and Rahimi-Keshari (*Ann. Henri Poincaré* **26**, 2025, `arXiv:2311.09572`, who explicitly posed $0 \le p < 1$ as open) and exact multimode tensorization of $\alpha_2(\beta)$ was resolved by Beigi and Mehrabi (`arXiv:2610.28902`, 2026), on the reverse range $0 < p < 1$ Liu, Wan, and Wu (`arXiv:2610.06201`, 2026) established only non-sharp reverse hypercontractivity for $1/2 < p < q < 1$ (and showed non-GNS-symmetric Gaussian QMS can have $\alpha_p < 0$ for $0 < p < 1/2$). Moreover, our calibration proves that the naive analytic continuation $f_p(\beta)$ of the $p \ge 1$ formula strictly fails on $0 < p < 1$ (diverging exponentially as $p \to 0^+$ while finite-temperature thermal states $\sigma_\gamma$ remain bounded by $\sinh(\beta/2)$ and even drop strictly below $\sinh(\beta/2)$ at interior $\gamma^*(p, \beta) \in (0, \beta)$).

## Contents

- `title.txt` — Proposal issue title.
- `issue.md` — Full 12-heading Physics Commons `[New problem]` submission matching `submit-problem.yml`.
- `verify.py` — Exact analytical and truncated Fock-space calibration verifying: (1) Beigi–Rahimi-Keshari's forward $p$-LSI formula $f_p(\beta)$ for $p \ge 1$, duality $f_p = f_{\hat{p}}$, and global minimum at $p = 2$; (2) direct $N = 36$ Fock-space matrix calibration ($\beta = 1.0$) verifying invariance $\|\mathcal{L}(\sigma_\beta)\| = 8.67 \times 10^{-17}$, $\mathcal{F}_0$ gap $2\sinh(1/2) = 1.04219061$, global quadrature eigenvalue $\mathcal{L}^*(a) = \sinh(1/2)\,a$ to `1.15e-13`, displaced-thermal exact match to $f_p$ (`7.74e-12`), and thermal-state closed-form match (`9.36e-12`); (3) exact breakdown of the analytic continuation $f_p(\beta)$ on $0 < p < 1$ (crossing $\sinh(1/2)$ at $p_c = 0.282059$, with interior thermal minimum `0.502486 < sinh(1/2) = 0.521095 < f_{0.25}(1) = 0.643550` at $p = 0.25$ and `0.518813 << f_{0.10}(1) = 37.1041` at $p = 0.10$); and (4) negative control contrasting GNS-symmetric isotropic QOU with anisotropic KMS-symmetric Gaussian QMS (`< 1.5 s`).
- `verification_output.txt` — Captured deterministic stdout from running `verify.py`.

## Running the verification suite

```bash
python3 -W error -B verify.py
```
