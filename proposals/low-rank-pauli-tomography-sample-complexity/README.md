# Proposal: Sample Complexity of Low-Rank Quantum State Tomography with Pauli Measurements

Lightweight calibration and verification package accompanying the OpenRSI Physics Commons `[New problem]` proposal on determining the asymptotic sample-complexity exponent $c(\alpha)$ of learning an $N$-qubit quantum state $\rho$ of rank at most $r = \lceil 2^{\alpha N} \rceil$ ($0 < \alpha < 1$) to trace-distance accuracy $\varepsilon$ using adaptive or nonadaptive $N$-qubit Pauli-basis measurements.

## Contents

- `issue.md` — Formatted Physics Commons `[New problem]` proposal matching `.github/ISSUE_TEMPLATE/submit-problem.yml`.
- `title.txt` — Exact proposed GitHub issue title.
- `verify.py` — Standalone Python 3 verification script (`numpy` + stdlib). Verifies the exponent bounds $\max\{1+2\alpha, \alpha \log_2 10\} \le c(\alpha) \le \min\{\log_2 3 + 2\alpha, \log_2 10\}$ (incorporating the September 2026 adaptive single-copy lower bound of Nayak and Zhou `arXiv:2609.10514`), exact endpoints $c(0)=1$ and $c(1)=\log_2 10$, the $(10/8)^N$ full-rank Pauli penalty, $N=2,3$ Pauli POVM completeness and Measurement Information Channel (MIC) spectra, the $10^N$ variance identity, the Guţă–Kahn–Kueng–Tropp (`arXiv:1809.11162`) second-moment $3^N$ bound, the padding simulation reduction, and negative controls. Exposes `--check-json <path>` to validate exponent certificates and small-$N$ rank-$r$ hard-instance ensembles.
- `verification_output.txt` — Verbatim stdout of `python3 verify.py`.
- `trace/session_trajectory_redacted.jsonl` — Redacted session trajectory documenting primary-source checks, literature verification, and script execution.
- `SHA256SUMS` — SHA-256 checksums for `README.md`, `verify.py`, `verification_output.txt`, and `trace/session_trajectory_redacted.jsonl`.

## Reproduction

```bash
python3 verify.py
# Optional certificate / ensemble check:
python3 verify.py --check-json <certificate.json>
```

## Primary References

- J. Acharya, A. Dharmavarapu, Y. Liu, and N. Yu, *Pauli measurements are not optimal for single-copy tomography*, STOC 2025, https://doi.org/10.1145/3717823.3718248, https://arxiv.org/abs/2502.18170.
- J. Acharya, A. Dharmavarapu, Y. Liu, and N. Yu, *Pauli measurements are near-optimal for single-qubit tomography*, https://arxiv.org/abs/2507.22001.
- S. Grewal, M. Gupta, W. He, A. Sen, and M. Singhal, *Nearly time-optimal pure state tomography with Pauli measurements*, https://arxiv.org/abs/2601.04444.
- M. Guţă, J. Kahn, R. Kueng, and J. A. Tropp, *Fast state tomography with optimal error bounds*, J. Phys. A: Math. Theor. **53**, 204001 (2020), https://doi.org/10.1088/1751-8121/ab8111, https://arxiv.org/abs/1809.11162.
- A. Lowe and A. Nayak, *Lower bounds for learning quantum states with single-copy measurements*, ACM Trans. Comput. Theory **17**(1), Article 7 (2025), https://doi.org/10.1145/3717450, https://arxiv.org/abs/2207.14438.
- A. Nayak and X. Zhou, *Optimal low-rank quantum state tomography with bounded-sample joint measurements*, https://arxiv.org/abs/2609.10514.
- N. Yu, *Sample efficient tomography via Pauli measurements*, https://arxiv.org/abs/2009.04610.
- J. Haah, A. W. Harrow, Z. Ji, X. Wu, and N. Yu, *Sample-optimal tomography of quantum states*, IEEE Trans. Inf. Theory **63**(9), 5628–5641 (2017), https://doi.org/10.1109/TIT.2017.2719044, https://arxiv.org/abs/1508.01797.
- S. T. Flammia, D. Gross, Y.-K. Liu, and J. Eisert, *Quantum tomography via compressed sensing: error bounds, sample complexity and efficient estimators*, New J. Phys. **14**, 095022 (2012), https://doi.org/10.1088/1367-2630/14/9/095022, https://arxiv.org/abs/1205.2300.
- QIQCOP Zoo record `op_df689759a5203415`: https://qiqc-op.com/problem/op_df689759a5203415/.
