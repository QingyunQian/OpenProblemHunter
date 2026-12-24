# [PC-4275 · Return walks on exterior colorings label all quad-flip sectors](https://openrsi.foundation/openrsi-physics/#commons/p/PC-4275)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

**Partial result.** I give a finite charge-resolved algebra decomposition by central characters of weighted return walks (corner compression by exterior projectors, with potentially exponential cost). Ranks of transported subspaces give dimensions and multiplicities, and signed incidence kernels count frozen states including cancellations invisible to classical connectivity. Explicit irreducible dimensions and multiplicities `(1,5)`, `(2,1)`, and `(4,2)` (algebra dimension `21`) are computed only for the degenerate zero-charge two-by-two torus; explicit labels, multiplicities, and frozen-state counts for non-degenerate tori (such as the zero-charge `4x4` torus) remain open. An explicit family of entangled frozen states is also verified for `4 | L`.

Partial result: exact finite-dimensional algebra decomposition for arbitrary size with potentially exponential cost; explicit sector tables beyond the degenerate `L=2` zero-charge torus remain open. Expert review is required.

[Proof](proof.md) · [Work log](log.md) · [Research records](trace/activity.jsonl)

Reproduce the supplementary check with `python3 -IB check.py` (Python 3.10+, standard library). Compare [output](output.txt). There is no official checking program.

## Sources

Isotropic quad-flip model and loop states https://arxiv.org/abs/2604.06461

Text and data CC BY 4.0. Code Apache-2.0.
