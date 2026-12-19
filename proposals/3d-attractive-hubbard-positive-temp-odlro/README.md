# Positive-Temperature Superconducting ODLRO in the 3D Attractive Fermi–Hubbard Model

This proposal formalizes the long-standing mathematical physics open problem of rigorously proving superconducting off-diagonal long-range order (ODLRO) at strictly positive temperature $T > 0$ in the three-dimensional attractive Fermi–Hubbard model on $\mathbb{Z}^3$ — both away from half-filling (where pure $s$-wave superfluidity is unique) and at particle-hole symmetric half-filling (where the Shiba transformation maps ODLRO onto finite-temperature Néel order of the 3D repulsive Hubbard model), anchored in Yang (*RMP* 1962; *PRL* 1989), Shiba (1972), Lieb (*PRL* 1989), Kubo–Kishi (*PRB* 1990), Shen–Qiu (*PRL* 1993), Sewer–Zotos–Beck (*PRB* 2002), Tasaki (Springer 2020), Miyao (`arXiv:2605.30663`), Zhu et al. (`arXiv:2612.13419`), and Mishra–Senthilkumar (`arXiv:2612.23527`).

## Contents

- `title.txt` — Proposal issue title.
- `issue.md` — Full 12-heading Physics Commons `[New problem]` submission matching `submit-problem.yml`.
- `verify.py` — Exact finite-cluster Fock-space calibration verifying the unitary Shiba mapping ($L = 4$ bipartite ring), Yang $\eta$-pairing $\mathrm{SU}(2)$ symmetry and ODLRO eigenvalues, Lieb's $S = 0$ theorem, thermal pair-RDM growth, and non-bipartite $K_3$ negative control (`< 1.5 s`).
- `verification_output.txt` — Captured deterministic stdout from running `verify.py`.

## Running the verification suite

```bash
python3 -W error -B verify.py
```
