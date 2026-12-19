# Uniform Spectral Gap of the Undecorated Spin-2 AKLT Models on the 2D Square and 3D Diamond Lattices

This proposal formalizes the open spectral-gap problem for the two canonical undecorated degree-$4$ spin-$2$ Affleck–Kennedy–Lieb–Tasaki (AKLT) parent Hamiltonians — on the two-dimensional square lattice $\mathbb{Z}^2$ and the three-dimensional diamond lattice $\mathcal{D}_3$ — where both VBS ground states are magnetically disordered yet no proof of a uniform spectral gap exists (unlike the 1D spin-$1$ chain, the 2D hexagonal spin-$3/2$ lattice, and decorated spin-$2$ lattices), anchored in AKLT (*PRL* 1987; *CMP* 1988), Kennedy–Lieb–Tasaki (*JSP* 1988), Knabe (*JSP* 1988), Parameswaran–Sondhi–Arovas (*PRB* 2009), Garcia-Saez–Murg–Wei (*PRB* 2013), Lemm–Sandvik–Wang (*PRL* 2020), Pomata–Wei (*PRL* 2020), Guo–Pomata–Wei (*PRR* 2021), Lucia–Young (*JMP* 2023), Jackson–Nachtergaele–Young (*CMP* 2026), and Kastoryano (`arXiv:2609.27993`).

## Contents

- `title.txt` — Proposal issue title.
- `issue.md` — Full 12-heading Physics Commons `[New problem]` submission matching `submit-problem.yml`.
- `verify.py` — Exact spin-$2$ projector verification, sparse Lanczos diagonalization of the $4$-regular $K_5$ AKLT model and degree-$4$ star patches, 1D spin-$1$ Knabe finite-size criterion baseline, and frustrated $K_3$ negative control (`< 0.3 s`).
- `verification_output.txt` — Captured deterministic stdout from running `verify.py`.

## Running the verification suite

```bash
python3 -W error -B verify.py
```
