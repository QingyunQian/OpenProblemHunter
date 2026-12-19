# Minimum Emitter-Emitter Entangling Gates for Deterministic 2D Photonic Grid Graph States

This proposal formalizes the open quantum-photonics resource-minimization problem of determining the exact minimum number of two-qubit emitter-emitter Clifford entangling gates (`CX`/`CZ`) required to deterministically prepare two-dimensional $L \times L$ photonic grid cluster states $|P_L \square P_L\rangle$—specifically at the smallest open finite grids ($4 \times 4 \in \{5, 6, 7\}$, $6 \times 6 \le 17$, $8 \times 8 \le 31$) and in the asymptotic limit $c_{\mathrm{grid}} = \liminf_{L \to \infty} G_{\mathrm{ee}}(P_L \square P_L)/L^2 \le 1/2$.

## Contents

- `title.txt` — Proposal issue title.
- `issue.md` — Full Physics Commons `[New problem]` submission formatted to `submit-problem.yml`.
- `verify.py` — Pure Python 3 standard-library exact cut-rank, linear-cut-rank DP, and symbolic stabilizer-tableau verification suite (`< 1s` runtime).
- `verification_output.txt` — Recorded stdout from running `verify.py`.

## Running the verification suite

```bash
python3 verify.py
```

To verify a candidate deterministic emitter protocol JSON file against a grid target:

```bash
python3 verify.py --check-json candidate_protocol.json --grid 4x4
```
