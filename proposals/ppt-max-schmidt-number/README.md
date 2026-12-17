# Proposal: Maximum Schmidt Number of a Bipartite PPT State ($d \ge 5$)

Lightweight calibration and verification package accompanying the OpenRSI Physics Commons problem proposal on determining the exact maximum Schmidt number $M_{\mathrm{PPT}}(d)$ of a positive-partial-transpose (PPT) state on $\mathbb{C}^d \otimes \mathbb{C}^d$ for $d \ge 5$ (incorporating the December 2026 exact resolution $M_{\mathrm{PPT}}(4) = 3$).

## Contents

- `issue_draft.md` — Formatted Physics Commons `[New problem]` proposal draft.
- `title.txt` — Exact proposed issue title.
- `verify.py` — Standalone Python 3 verification and candidate-checking script (`numpy`, `sympy`). Verifies: (1) the $3 \otimes 3$ Tiles UPB state ($\operatorname{SN} = 2 = M_{\mathrm{PPT}}(3)$) and negative controls; (2) Gurvir Singh's December 13, 2026 rank-$8$ $4 \otimes 4$ PPT state $\rho_\delta$ (`arXiv:2612.20617v1`) achieving $M_{\mathrm{PPT}}(4) = 3$ and its indecomposable $2$-positive witness; (3) the Huber–Lami–Lancien–Müller-Hermes (`arXiv:1802.04975v1`, Theorem 3.2) explicit linear-scaling PPT family at $d = 6, 10$; and (4) the Johnston–Lovitz (`arXiv:2609.11849v1`, Lemma 4 & Theorem 7) Dicke-projection state $\sigma_{d,d}$ and transcendental perturbation for $d = 3, \dots, 6$. Supports `--check-npz <file.npz>` for validating candidate PPT states and Schmidt-number witnesses.
- `verification_output.txt` — Exact verbatim stdout of `python3 verify.py`.

## Reproduction

```bash
python3 verify.py
# Optional candidate PPT state/witness check (expects keys 'rho', 'd', optional 'W', 'k'):
python3 verify.py --check-npz candidate.npz
```

## Primary References

- N. Johnston and B. Lovitz, *PPT states of almost maximal Schmidt number*, https://arxiv.org/abs/2609.11849.
- M. Huber, L. Lami, C. Lancien, and A. Müller-Hermes, *High-Dimensional Entanglement in States with Positive Partial Transposition*, Phys. Rev. Lett. **121**, 200503 (2018), https://doi.org/10.1103/PhysRevLett.121.200503, https://arxiv.org/abs/1802.04975.
- M. Christandl, A. Müller-Hermes, and M. M. Wolf, *When do composed maps become entanglement breaking?*, Ann. Henri Poincaré **20**, 2295–2322 (2019), https://doi.org/10.1007/s00023-019-00774-7, https://arxiv.org/abs/1807.01266.
- S. Lee, *Every two-ququart PPT state has Schmidt number at most three*, https://arxiv.org/abs/2612.11228.
- G. Singh, *Schmidt number of two-ququart PPT states and indecomposable 2-positive maps*, https://arxiv.org/abs/2612.20617.
- A. Diebra, J. Romero-Pallejà, and A. Sanpera, *Bounding the maximal Schmidt Number of PPT entangled states*, https://arxiv.org/abs/2612.24949.
- QIQCOP Zoo catalog pointer: `op_2fdc3ca9a31fbc50`, https://qiqc-op.com/problem/op_2fdc3ca9a31fbc50/.
