# Exact Minimum Toffoli Count and Clean-Ancilla Threshold for Quantum Constant Addition

This proposal formalizes the open problem of determining the minimum clean-ancilla threshold for $O(n)$-Toffoli classical-quantum constant addition $|x\rangle|0^a\rangle \mapsto |(x+c)\bmod 2^n\rangle|0^a\rangle$ (including whether $a \le 2$ clean ancillas or purely unitary circuits without carry venting suffice), the exact asymptotic Toffoli slope $c_{\mathrm{add}}(a)$ at constant workspace, and constant-workspace carry-save depth tradeoffs, anchored in Draper (`quant-ph/0008033`), Cuccaro et al. (`quant-ph/0410184`), Takahashi–Tani–Kunihiro (*QIC* **10**, 872, 2010), Häner–Roetteler–Svore (*QIC* **17**, 673, 2017), Gidney (*Quantum* **2**, 74, 2018), Gidney (`arXiv:2507.23079`, 2025), and Epperly–Kim–Lee (`arXiv:2610.41142`, 2026).

## Contents

- `title.txt` — Proposal issue title.
- `issue.md` — Full 12-heading Physics Commons `[New problem]` submission matching `submit-problem.yml`.
- `verify.py` — Pure Python 3 standard-library exact bit-sliced reversible + `MX`/`RZ`/`PZ`/`PCZ` branch-phase verifier synthesizing and exhaustively checking Gidney (2018) and Gidney (2025) 3-clean-ancilla plain and controlled constant adders (`< 0.05 s`).
- `verification_output.txt` — Captured deterministic stdout from running `verify.py`.

## Running the verification suite

```bash
python3 -W error -B verify.py
```
