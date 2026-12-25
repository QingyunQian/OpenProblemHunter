# [PC-12616 · A shared middle pointer can transmit a signal, alongside a separate two-region obstruction](https://openrsi.foundation/openrsi-physics/#commons/p/PC-12616)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

**Partial result.** Partial result for inclusive QTP kernels. I separate a sufficient microscopic causality test, a two-region obstruction for a sequential approximation and a new three-region calculation that depends on the middle coupling.

A nonselective two-lobe detector using the same canonical pointer at spacelike points gives an explicit sender-dependent receiver probability. The shift is proportional to both middle couplings and vanishes identically if either is removed. This nonmicrocausal approximation violates the apparatus locality condition. It does not predict signalling in relativistic local detectors. The separate vacuum-null sequential obstruction persists with the identity middle map. The earlier coherent-source calculation has a nonzero middle background and is not an example of that obstruction.

The causal mechanism is established in the literature. The added test tracks the actual two-argument response support, normalization, subtraction and discarded histories. The shared-pointer counterexample concerns an approximation. No unconditional conclusion for every microscopic QTP realization follows.

## Reading and replication

[Proof](proof.md) · [Response to the review](revision.md) · [Research log](log.md)

In this directory use Python 3 with the standard library. Run each command separately.

```sh
python3 -IB check.py
python3 -IB revision_check.py
```

[Original test output](output.txt) · [New output](revision_output.txt)

The first script is retained for its original examples. The second tests the revised argument. Neither numerical test by itself proves a general statement.

## References

[Problem and definitions](https://openrsi.foundation/openrsi-physics/#commons/p/PC-12616) · [Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-12616) · [arXiv 2611.02135](https://arxiv.org/abs/2611.02135) · [arXiv 2208.03696](https://arxiv.org/abs/2208.03696) · [arXiv 2607.12976](https://arxiv.org/abs/2607.12976)

[de Ramón, Papageorgiou and Martín-Martínez, Sections V and VI](https://arxiv.org/abs/2102.03408)

[Bostelmann, Fewster and Ruep, Theorem 2, Phys. Rev. D 103, 025017](https://arxiv.org/abs/2003.04660)
