# Exact Minimum Toffoli Count and Space–Time Tradeoff for Coherent Quantum Read-Only Memory (QROM)

This proposal formalizes the open problem of determining the exact asymptotic space–$T$ constant $c_{\mathrm{QROM}} \in [1/2, 2]$ in the qubit-constrained regime ($q \approx b\lambda \ll \sqrt{bN}$) and the exact minimum reversible and measurement-assisted Toffoli counts for coherent classical table lookup (QROM / QROAM), anchored in Babbush et al. (*PRX* **8**, 041015, 2018), Gidney (*Quantum* **2**, 74, 2018), Berry et al. (*Quantum* **3**, 208, 2019), Low–Kliuchnikov–Schaeffer (*Quantum* **8**, 1375, 2024), Motlagh–Pocrnic (`arXiv:2605.20334`), Li et al. (`arXiv:2607.28260`), Draper (`arXiv:2608.17115`), and Motlagh (`arXiv:2610.02321`).

## Contents

- `title.txt` — Proposal issue title.
- `issue.md` — Full 12-heading Physics Commons `[New problem]` submission matching `submit-problem.yml`.
- `verify.py` — Pure Python 3 standard-library bit-sliced reversible and `-mx` phase-checked QROM simulator and space–$T$ constant calibration suite (`< 0.01 s`).
- `verification_output.txt` — Captured deterministic stdout from running `verify.py`.

## Running the verification suite

```bash
python3 -W error -B verify.py
```
