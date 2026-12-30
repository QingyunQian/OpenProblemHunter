# PC-5388 · First and second moments of a graph-changing Master Constraint

**Partial result.** The optional-loop construction gives moment concentration on the chosen graph sectors. It uses N = n⁸ from the global mesh and a graph-preserving operator on the orthogonal remainder. It does not supply a uniform graph-changing prescription. The fixed-operator product matches two moments of the Master Constraint while its total volume grows as mₙ⁴ times the classical scale. This does not solve fixed-operator semiclassical approximation of the labelled geometry.

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Physics Commons question](https://openrsi.foundation/openrsi-physics/commons/p/PC-005388/) · **Partial result**

For smooth nondegenerate Gauss data on a three-torus, a graph-changing curvature estimator with independent optional circuits has the required Master Constraint moments. The proof first treats a refining small-area limit and then obtains both limits for one fixed operator by an explicit many-component state. The latter is an observable-specific concentration result and does not imply concentration of the total volume.

[verify.py](verify.py) checks finite Haar moments, the replication factors and lattice Fourier comparisons with Python 3.

[Proof](proof.md) · [Research record](log.md)

Text and data CC BY 4.0. Code, where present, Apache-2.0.
