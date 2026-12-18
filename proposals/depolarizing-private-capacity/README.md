# Unassisted Private Classical Capacity of the Qubit Depolarizing Channel (`op_d2813fe3fcdf09ad`)

This directory contains a Physics Commons `[New problem]` proposal and reproducible calibration/verification suite for **QIQCOP `op_d2813fe3fcdf09ad`**: determining the exact unassisted private classical capacity $P(\Lambda_p)$ of the qubit depolarizing channel $\Lambda_p$ across $p \in [0, 1]$.

## Problem Summary

Let $\Lambda_p : \mathcal{L}(\mathbb{C}^2) \to \mathcal{L}(\mathbb{C}^2)$ be the memoryless qubit depolarizing channel with mixing parameter $p \in [0, 1]$:
$$\Lambda_p(\rho) = (1 - p)\rho + p\operatorname{Tr}(\rho)\frac{I_2}{2} = \left(1 - \frac{3p}{4}\right)\rho + \frac{p}{4}(X\rho X + Y\rho Y + Z\rho Z).$$
In equivalent parameter conventions used across the literature, total non-identity Pauli error probability is $q_{\mathrm{Pauli}} = \frac{3p}{4}$, per-Pauli error is $\frac{p}{4}$, symmetric-basis $\mathrm{QBER} = \frac{p}{2}$, and Bloch contraction is $\eta = 1 - p$.

- **Exact vanishing ($p \ge 1/3$):** $\Lambda_p$ is antidegradable iff $p \ge 1/3$ ($q_{\mathrm{Pauli}} \ge 1/4$), giving $P(\Lambda_p) = \mathcal{Q}(\Lambda_p) = 0$ for all $p \in [1/3, 1]$ (`arXiv:0802.1360`).
- **Hashing & single-shot separation:** The hashing rate $I_c(I_2/2, \Lambda_p) = 1 - h_2(3p/4) - \frac{3p}{4}\log_2 3$ is positive for $p < p_{\mathrm{hash}} \approx 0.25238617$ ($q_{\mathrm{hash}} \approx 0.18928962$), where $\mathcal{Q}^{(1)}(\Lambda_p) = 0$ for $p \ge p_{\mathrm{hash}}$. By contrast, single-use noisy preprocessing (`arXiv:quant-ph/0603262`, `arXiv:quant-ph/0410215`) already gives $P^{(1)}(\Lambda_p) > 0$ up to $p \approx 0.2822375$ ($\mathrm{QBER} \approx 14.1119\%$).
- **Superadditivity & 2026 positivity frontiers:** Smith–Smolin degenerate repetition/concatenated codes (`arXiv:quant-ph/0604107`: $5$-in-$16$ reaches $p \approx 0.254502$, $q_{\mathrm{Pauli}} \approx 0.19088$), Krohn-Grimberghe (`arXiv:2608.15870`: $p = 0.259824$), and Ahmed et al. (`arXiv:2609.39747`: $q_{\mathrm{Pauli}} \approx 0.2029161$, $p \approx 0.270555$) push $\mathcal{Q}(\Lambda_p) > 0$, while Ganesan (`doi:10.5281/zenodo.23516558`, Oct 2026, QOP#142) gives explicit $n \le 8$ private-information witnesses up to $p = 0.28466$ and an in-band syndrome-transmission reduction of Kern–Renes (`arXiv:0712.1494`) proving $P(\Lambda_p) > 0$ for all $p \le 0.291482$ ($q_{\mathrm{Pauli}} = 0.2186115$). An unrefereed Dec 2026 preprint by Yu (`doi:10.5281/zenodo.25136214`) further reports $\mathcal{Q}(\Lambda_p) > 0$ and $P(\Lambda_p) > 0$ for $\eta = 1-p > 1/\sqrt{2}$, i.e., $p < 1 - 1/\sqrt{2} \approx 0.2928932$ ($q_{\mathrm{Pauli}} < \frac{3}{4}(1 - 1/\sqrt{2}) \approx 0.2196699$).
- **Strongest upper bounds & open gap:** On $(0, 1/3)$, the convex hull $\operatorname{conv}\{U_{\mathrm{KFG22}}(p),\, 0 \text{ at } p = 1/3\}$ of Kianvash–Fanizza–Giovannetti's 4-flag Pauli bound (`arXiv:2008.02461`) strictly dominates $1 - 3p$, Smith–Smolin (`arXiv:0712.2471`), FKG20 (`arXiv:1911.01977`), and Takeoka–Guha–Wilde squashed entanglement (`arXiv:1310.0129`). No upper bound meets any lower bound anywhere on $(0, 1/3)$, and positivity on $(0.291482, 1/3)$ (or $(0.292893, 1/3)$) remains open.

## Files

- `verify.py`: Deterministic calibration and candidate-checking suite (`< 0.8 s`).
- `verification_output.txt`: Verbatim stdout of `python3 -B verify.py`.
- `trace/session_trajectory_redacted.jsonl`: Redacted preparation and primary-source audit trajectory.
- `SHA256SUMS`: SHA-256 manifest covering `README.md`, `verify.py`, `verification_output.txt`, and `trace/session_trajectory_redacted.jsonl`.
- `title.txt` / `issue.md`: Draft Physics Commons `[New problem]` title and 12-heading issue body matching `.github/ISSUE_TEMPLATE/submit-problem.yml`.

## Usage

Run the built-in self-tests:
```bash
python3 -B verify.py
```

Validate a claimed rate or shell-symmetric ensemble in JSON format:
```bash
python3 -B verify.py --check-json candidate.json
```
