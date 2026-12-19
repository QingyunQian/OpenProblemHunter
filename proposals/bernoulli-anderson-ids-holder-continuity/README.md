# Hölder Continuity of the Integrated Density of States for the Discrete Bernoulli–Anderson Model in Dimensions $d \ge 2$

This proposal formalizes the longstanding spectral-theory open problem of whether the integrated density of states (IDS) $N(E)$ of the discrete multidimensional **Bernoulli–Anderson model** $H_\omega = -\Delta + \lambda \sum_{x \in \mathbb{Z}^d} \omega_x |x\rangle\langle x|$ ($\omega_x \in \{0, 1\}$ i.i.d. Bernoulli($p$), $p \in (0, 1)$, $\lambda > 0$) is **Hölder continuous** in energy in dimensions $d \ge 2$ (locally near the band edge or globally across $\sigma(H_\omega)$). Whereas 1D Hölder continuity has been known since Carmona–Klein–Martinelli (*CMP* 1987), Bourgain (*J. Anal. Math.* 2012), and Hart–Virág (*CMP* 2017) — with Halperin / Martinelli–Micheli showing the optimal exponent drops below $1$ (non-Lipschitz) at strong disorder — in all dimensions $d \ge 2$ only **log-Hölder** continuity (Craig–Simon *CMP* 1983; Bourgain–Klein *Invent. Math.* 2013) and sub-polynomial band-edge Wegner estimates (Ding–Smart *Invent. Math.* 2020; Li–Zhang *Duke Math. J.* 2022) are proved.

## Contents

- `title.txt` — Proposal issue title.
- `issue.md` — Full 12-heading Physics Commons `[New problem]` submission matching `submit-problem.yml`.
- `verify.py` — Exact finite-volume spectral calibration verifying the discrete Bernoulli–Anderson support $[0, 4d] \cup [\lambda, 4d + \lambda]$ and exact spectral gaps in $d = 1, 2$, the 1D strong-disorder two-cluster tunneling mechanism ($\Delta E_m \sim \lambda^{-m}$ vs. density $2^{-m}$, certifying the Halperin non-Lipschitz exponent ceiling $\ln 2 / \ln \lambda$), 2D $20 \times 20$ finite-volume IDS Lifshitz band-edge sparsity and modulus of continuity vs. the Craig–Simon / Bourgain–Klein log-Hölder envelope, and the clean 2D Laplacian Van Hove logarithmic singularity negative control (`< 0.5 s`).
- `verification_output.txt` — Captured deterministic stdout from running `verify.py`.

## Running the verification suite

```bash
python3 -W error -B verify.py
```
