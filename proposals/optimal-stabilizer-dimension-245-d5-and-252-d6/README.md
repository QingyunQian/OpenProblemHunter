# Optimal Stabilizer Logical Dimension at `(n, d) = (245, 5)` and `(252, 6)`

This proposal formalizes the open stabilizer-code dimension frontier at $(n, d) = (245, 5)$ ($220 \le k_{\max}^{\mathrm{stab}} \le 226$) and $(n, d) = (252, 6)$ ($220 \le k_{\max}^{\mathrm{stab}} \le 231$) in Grassl's qubit code tables (`codetables.de`) following Girard's November 2026 random-encoder expurgation constructions (`arXiv:2611.08744`).

## Contents

- `title.txt` — Proposal issue title.
- `issue.md` — Full Physics Commons `[New problem]` submission formatted to `submit-problem.yml`.
- `verify.py` — Pure Python 3 standard-library calibration and candidate verification script (`< 1s` runtime).
- `verification_output.txt` — Recorded stdout from running `verify.py`.

## Running the verification suite

```bash
python3 verify.py
```

To verify a candidate stabilizer code JSON file (`{"stabilizers": [...]}`):

```bash
python3 verify.py --check-json candidate.json --n 245 --d 5
```
