# Distillable Tripartite W States from Tripartite GHZ States by LOCC (`op_fcdb7b87c7c5a06d`)

This directory contains a Physics Commons `[New problem]` proposal and lightweight verification/candidate-checking suite for **QIQCOP `op_fcdb7b87c7c5a06d`**: determining the exact asymptotic rate $R_{\mathrm{GHZ}\to\mathrm{W}}$ at which standard three-qubit W states can be distilled from $n$ copies of the standard three-qubit Greenberger–Horne–Zeilinger (GHZ) state under trace-preserving local operations and classical communication (LOCC) with vanishing trace-norm error.

## Problem Summary

Let $|\mathrm{GHZ}_3\rangle = \frac{1}{\sqrt{2}}(|000\rangle + |111\rangle)$ and $|W_3\rangle = \frac{1}{\sqrt{3}}(|100\rangle + |010\rangle + |001\rangle)$, with rank-1 projectors $\mathrm{GHZ}_3 = |\mathrm{GHZ}_3\rangle\langle\mathrm{GHZ}_3|$ and $\mathrm{W}_3 = |W_3\rangle\langle W_3|$. The asymptotic trace-preserving LOCC distillation rate is
$$R_{\mathrm{GHZ}\to\mathrm{W}} = \sup\left\{ r \ge 0 : \lim_{n\to\infty} \inf_{\Lambda_n \in \mathrm{LOCC}} \left\| \Lambda_n\!\left(\mathrm{GHZ}_3^{\otimes n}\right) - \mathrm{W}_3^{\otimes \lfloor rn\rfloor} \right\|_1 = 0 \right\},$$
which equals the reciprocal $1 / E_c^{\mathrm{GHZ}}(\mathrm{W}_3)$ of the asymptotic GHZ entanglement cost of preparing $\mathrm{W}_3$.

- **Best published peer-reviewed lower bound (Yang and Jeong, 2015):** Coherent typical-set synthesis consumes GHZ states at rate $\mathcal{D}_R^\infty(\mathrm{W}_3) \le \mathcal{D}_R(\mathrm{W}_3) = \log_2 3 \approx 1.58496250$, yielding
  $$R_{\mathrm{GHZ}\to\mathrm{W}} \ge \frac{1}{\log_2 3} \approx 0.63092975,$$
  improving bipartite-teleportation and entanglement-combing baselines $\frac{1}{2 h_2(1/3)} \approx 0.54448684$ (Galvão and Hardy, 2000; Streltsov, Meignant, and Eisert, 2020).
- **Best published peer-reviewed upper bound (Zhu, Chen, and Hayashi, 2010; Yang and Jeong, 2015):** Because the fully separable relative entropy of entanglement is additive on $\mathrm{GHZ}_3$ ($E_R^\infty = 1$) and $\mathrm{W}_3$ ($E_R^\infty = G(\mathrm{W}_3) = \log_2(9/4) \approx 1.16992500$), asymptotic continuity and LOCC monotonicity give
  $$R_{\mathrm{GHZ}\to\mathrm{W}} \le \frac{1}{\log_2(9/4)} \approx 0.85475565.$$
- **Stochastic (SLOCC) contrast (Yu, Guo, and Duan, 2014; Vrana and Christandl, 2015):** Under asymptotic SLOCC (allowing arbitrarily small nonzero postselection probability), border-rank-$2$ degeneration achieves exact rate $1$, proving a strict separation between deterministic LOCC ($R_{\mathrm{GHZ}\to\mathrm{W}} \le 0.85475565$) and asymptotic SLOCC ($1$).
- **Unrefereed Dec 2026 coherent-ensemble improvement (`arXiv:2612.22293v1`, Sec. S6.2):** Gu, Wang, and Qiu's coherent-ensemble preparation protocol for arbitrary tripartite purifications consumes $E_C(\rho_{AB}^W) + S(\rho_{AB}^W) \le h_2\big(\frac{3-\sqrt{5}}{6}\big) + h_2(1/3) \approx 1.46834359$ GHZ states per $\mathrm{W}_3$ copy, implying $R_{\mathrm{GHZ}\to\mathrm{W}} \ge 0.68103951$, while their profile converse at $t=0$ reproduces $1/\log_2(9/4)$ without tightening it—leaving a wide open gap $[0.68103951, 0.85475565]$.

## Files

- `verify.py`: Self-contained Python 3 + NumPy verification suite and candidate checker.
- `verification_output.txt`: Verbatim stdout of `python3 -B verify.py`.
- `trace/session_trajectory_redacted.jsonl`: Redacted preparation and primary-source verification trajectory.
- `SHA256SUMS`: SHA-256 manifest covering `README.md`, `verify.py`, `verification_output.txt`, and `trace/session_trajectory_redacted.jsonl`.
- `title.txt` / `issue.md`: Draft Physics Commons `[New problem]` title and 12-heading issue body matching `.github/ISSUE_TEMPLATE/submit-problem.yml`.

## Usage

Run the built-in calibration and boundary test suite:
```bash
python3 -B verify.py
```

Check a finite-$n$ separable/product-Kraus LOCC protocol (`finite_locc`), multi-copy local unitary basis for Yang–Jeong's protocol (`yj_basis`), or candidate rate (`rate_claim`):
```bash
python3 -B verify.py --check-json candidate.json
python3 -B verify.py --check-npz candidate.npz
```
