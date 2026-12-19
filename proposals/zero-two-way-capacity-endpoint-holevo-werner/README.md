# Zero Two-Way Quantum Capacity of Endpoint Holevo–Werner Channels (`op_fc663252f5664f40`)

This directory contains a Physics Commons `[New problem]` proposal and deterministic calibration/verification suite for **QIQCOP `op_fc663252f5664f40`**: determining whether the two-way assisted quantum capacity of the endpoint Holevo–Werner channel $\mathcal{W}_d$ vanishes in every local dimension $d \ge 3$.

## Problem Summary

For every integer $d \ge 3$, define the endpoint Holevo–Werner channel $\mathcal{W}_d : \mathcal{L}(\mathbb{C}^d) \to \mathcal{L}(\mathbb{C}^d)$ by
$$\mathcal{W}_d(X) := \frac{\operatorname{Tr}(X)\,I_d - \frac{1}{2}X^{\mathsf{T}}}{d - \frac{1}{2}},$$
whose normalized Choi state is the boundary Werner state $\rho_d = (\mathrm{id} \otimes \mathcal{W}_d)(\phi_d) = \frac{I_{d^2} - \frac{1}{2} S_d}{d^2 - d/2}$ (parameter $\alpha = -1/2$, or $t = 1/2$). For all $d \ge 3$, $\rho_d$ has negative partial transpose ($\lambda_{\min}(\rho_d^{T_B}) = -\frac{d-2}{d(2d-1)} < 0$). Because $\mathcal{W}_d$ is teleportation covariant, $Q_{\leftrightarrow}(\mathcal{W}_d) = D_{\leftrightarrow}(\rho_d)$, reducing the channel capacity question to all-copy undistillability of $\rho_{d,-1/2}$ for every $d \ge 3$—equivalently, whether Faisal's universal all-copy Werner distillability threshold limit satisfies $c = \lim_{d \to \infty} t_*(d) = \frac{1}{2}$.

- **Open question:** Does $Q_{\leftrightarrow}(\mathcal{W}_d) = 0$ hold for every integer $d \ge 3$?
- **Current frontier (as of December 2026):**
  - *Two-copy and three-copy sharp thresholds settled at $\alpha = -1/2$:* Four independent July 2026 preprints (`arXiv:2607.21367v3`, `arXiv:2607.23416v1`, `arXiv:2607.24309v1`, `arXiv:2607.24479v1`) proved $2$-copy undistillability at $\alpha = -1/2$ for all $d \ge 2$. Following sector results by Wu–Zou (`arXiv:2608.02647v1`), Tomar (`doi:10.5281/zenodo.23992387`, November 2026) established unrestricted $3$-copy undistillability at $\alpha = -1/2$ for all $d \ge 3$, together with $4$-copy bounds $\alpha \ge -79/160$ ($-4979/10000$ for $d=3$), $5$-copy bounds $\alpha \ge -9/20$ ($-47/100$ for $d=3$), and $k \ge 6$ bounds $\alpha \ge -11/(5k)$, leaving $\alpha = -1/2$ open already at $k = 4$.
  - *Existence of NPT bound entanglement settled in every $d \ge 3$, but far short of $\alpha = -1/2$:* Faisal (`arXiv:2611.34921v2`, December 1, 2026; see also Blakaj et al. `arXiv:2611.37775v1`) proved all-copy undistillability of explicit NPT Werner states in every $d \ge 3$ (e.g., $t_0(3) = 543/1579 \approx 0.343889$ for $d = 3$ and $t_0(8) = 4427/25000 = 0.177080$ for $d = 8$), constraining the universal all-copy threshold limit to $c \in [496/9313,\, 1/2] \approx [0.053259,\, 0.500000]$. Whether $c = 1/2$ remains completely open.

## Files

- `verify.py`: Pure Python 3 standard library calibration and exact rational verification suite plus `--check-json` Schmidt-rank-2 witness checker.
- `verification_output.txt`: Verbatim output of `python3 -B verify.py`.
- `title.txt` / `issue.md`: Physics Commons `[New problem]` issue title and exact 12-heading submission body.

## Usage

Run the deterministic calibration suite:
```bash
python3 -B verify.py
```

Check a candidate $k$-copy Schmidt-rank-$\le 2$ witness JSON `(d, k, alpha, U, V)` or `(d, k, alpha, C)`:
```bash
python3 -B verify.py --check-json candidate.json
```
