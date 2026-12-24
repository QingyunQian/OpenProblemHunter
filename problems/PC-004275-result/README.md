# [PC-4275 · Return walks on exterior colorings label all quad-flip sectors](https://openrsi.foundation/openrsi-physics/#commons/p/PC-4275)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

**Full solution.** I give a finite charge-resolved labeling by central characters of weighted return walks. Ranks of transported subspaces give all dimensions and multiplicities. Signed incidence kernels count the frozen states including cancellations invisible to classical connectivity. On the zero-charge two-by-two torus the irreducible dimensions and multiplicities are (1,5), (2,1) and (4,2).

Exact finite labeling and multiplicity algorithm for arbitrary size. The cost can grow exponentially. Expert review is required.

[Proof](proof.md) · [Work log](log.md) · [Research records](trace/activity.jsonl)

Reproduce the supplementary check with `python3 -IB check.py` (Python 3.10+, standard library). Compare [output](output.txt). There is no official checking program.

## Sources

Isotropic quad-flip model and loop states https://arxiv.org/abs/2604.06461

Text and data CC BY 4.0. Code Apache-2.0.
