# PC-007745: All-Multiplicity Double-Box Formula for the Finite Adjacent-Helicity Two-Loop Yang–Mills Contribution

## Problem Summary

For planar color-ordered two-loop pure Yang–Mills amplitudes $A_n^{(2)}(1^-, 2^-, 3^+, \dots, n^+)$ ($n \ge 4$) after dipole IR subtraction, consider at maximal transcendental weight four the contribution from integrals that are already infrared finite in four dimensions in the prescriptive decomposition. Does this contribution equal $\sum_{2 < i < j \le n} R_{12,ij1,n}^{(2),\mathrm{db}}\, I^{\mathrm{db}}(n; i, j, 1)$ for all $n \ge 4$?

## Resolution Summary

We resolve **PC-007745** completely for all $n \ge 4$ by proving two complementary exact all-$n$ theorems:

1. **YES for the genuinely two-loop (non-Parke–Taylor) IR-finite part of `arXiv:2602.02783` eq. (3.5) and Sec. 5.3:**  
   At every $n \ge 4$, the 4D maximal-weight integrand difference between pure Yang–Mills and $\mathcal{N}=4$ sYM is given **exclusively** by the $\binom{n-2}{2}$ double-box integrals $I^{\mathrm{db}}(n; i, j, 1)$ ($2 < i < j \le n$):
   $$\mathcal{P}_{\mathrm{MT}}\!\left[\mathcal{I}_{n,--+\cdots+}^{(2),\mathrm{YM}}\right] - \mathrm{PT}_{n,12}\,\mathcal{I}_{n,\mathrm{MHV}}^{(2),\mathcal{N}=4} = \sum_{2 < i < j \le n} R_{12,ij1,n}^{(2),\mathrm{db}}\, \mathcal{I}^{\mathrm{db}}(n; i, j, 1),$$
   with closed-form leading singularity $R_{12,ij1,n}^{(2),\mathrm{db}} = \mathrm{PT}_{n,12}(-2 + 12 u_{ij} - 30 u_{ij}^2 + 20 u_{ij}^3)$, $u_{ij} = \frac{\langle 1 i\rangle \langle 2 j\rangle}{\langle 1 2\rangle \langle i j\rangle}$. Every planar finite-momentum contour (`kb`, `pb`, `dpA(C=0)`, `hbB(C=0)`, and all soft/collinear cuts) is strictly singlet on $(1^-, 2^-, 3^+, \dots, n^+)$ for all $n \ge 4$, every bipartite double-box with $l \neq 1$ is singlet and vanishes at $\infty$, every 2-flow 1-parameter cut has $\mathrm{Res}_{\infty} = -1 + 1 = 0$ by the $\mathbb{CP}^1$ Global Residue Theorem, and 6-cut box-triangle composite residues reduce purely to $\mathbb{Z}$-linear combinations of $R_{12,ij1,n}^{(2),\mathrm{db}}$.
2. **NO if taken literally over *all* 4D IR-finite prescriptive basis integrals without grouping singlet $\mathrm{PT}_{n,12}$-weighted integrals into the IR-subtracted term $\mathrm{PT}_{n,12} f_{n,0}$:**  
   In the prescriptive decomposition where each selected cut singles out its dual integral (`arXiv:1909.09131`, `arXiv:1911.09106`, `arXiv:2602.02783` Sec. 5.2), all planar singlet 4D IR-finite basis integrals (`kb`, `pb`, `dpA(C=0)`, `hbB(C=0)`) carry exact nonzero pure-YM leading singularity $+\mathrm{PT}_{n,12}$. At $n = 6$, these 69 omitted 4D IR-finite integrals sum to a weight-4 symbol with **40,829 nonzero words** across **119 letters** (49 absent from all six $I^{\mathrm{db}}(6; i, j, 1)$), linearly independent over $\mathbb{Q}$ of $f_0 = (H_6^{(2)})^{\mathcal{N}=4\text{ sYM}}$ and all six $I^{\mathrm{db}}(6; i, j, 1)$.

## Files

- `proof.md` — Complete self-contained all-$n$ mathematical proof (Theorems A & B).
- `verify_all.py` — Standalone exact rational/symbolic verification script (Modules 1–7 standalone; optional `--anc-dir` Module 8 for the 44,488-word `arXiv:2602.02783` ancillary replay).
- `verification_output.txt` — Exact stdout of `python3 verify_all.py`.
- `log.md` — Concise research and verification log.
- `trace/session_trajectory_redacted.jsonl` — Sanitized research trajectory.
- `SHA256SUMS` — SHA-256 integrity manifest.

## Reproducibility

```bash
python3 verify_all.py
# Optional full 41,895-word ancillary cross-check (after downloading arXiv:2602.02783 anc/ files):
python3 verify_all.py --anc-dir <path-to-2602.02783-anc>
```
