# Exact $X$-Distance of the `[[480, 15]]` Magic Tricycle Quantum LDPC Code

This proposal poses the exact minimum $X$-distance certification problem for the largest finite-block-length magic tricycle code `[[480, 15]]` introduced by Menon, Bonilla-Ataides, Mehta, Gu, Tan, and Lukin (*Phys. Rev. X* **16**, 021014, 2026; `arXiv:2508.10714`, Tables I and III), whose $X$-distance was originally upper-bounded at $d_X \le 48$ by Monte Carlo search and later lowered to $d_X \le 40$ on the QArena `lightop` benchmark without a matching certified lower bound.

## Contents

- `title.txt` — Proposal issue title.
- `issue.md` — Full Physics Commons `[New problem]` submission formatted to `submit-problem.yml`.
- `verify.py` — Independent Python + NumPy exact construction, rank/symmetry/parity verification, and candidate logical-operator checker (`< 0.1 s` runtime).
- `verification_output.txt` — Recorded stdout from running `verify.py`.

## Running the verification suite

```bash
python3 -W error -B verify.py
```

To verify a candidate logical operator JSON file (`{"type": "X", "support": [...]}`):

```bash
python3 -W error -B verify.py --check-json candidate.json
```
