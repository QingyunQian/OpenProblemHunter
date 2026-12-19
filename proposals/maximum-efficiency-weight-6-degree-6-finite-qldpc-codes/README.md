# Maximum Finite-Length Rate-Distance Efficiency $k d^2 / n$ of Weight-6, Degree-6 CSS Quantum LDPC Codes

This proposal formalizes the finite-length extremal rate-distance problem for sparse weight-6, degree-6 CSS quantum LDPC codes at benchmark block lengths $n \le 144, 288, 512$, anchored in Bravyi–Poulin–Terhal (*PRL* **104**, 050503, 2010), Panteleev–Kalachev (`arXiv:2111.03654`), Leverrier–Zémor (`arXiv:2202.13641`), Bravyi et al. (*Nature* **627**, 778, 2024; `arXiv:2308.07915`), Liang et al. (*PRX Quantum* **6**, 020357, 2025; `arXiv:2503.03827`), and Gideon Lee (`arXiv:2610.13880`).

## Contents

- `title.txt` — Proposal issue title.
- `issue.md` — Full Physics Commons `[New problem]` submission formatted to `submit-problem.yml`.
- `verify.py` — Independent Python + NumPy exact BB-code verification, logical-witness verification, and quantum Singleton/Hamming gap calibration (`< 0.2 s` runtime).
- `verification_output.txt` — Recorded stdout from running `verify.py`.

## Running the verification suite

```bash
python3 -W error -B verify.py
```

To validate a candidate weight-6, degree-6 CSS code JSON (`{"n": ..., "HX": [...], "HZ": [...], "d": ..., "logical": {"type": "X"|"Z", "support": [...]}}`):

```bash
python3 -W error -B verify.py --check-json candidate.json
```
