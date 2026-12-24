# [PC-13166 · Deterministic boundary realization of all Gibbs states in the ordered two-dimensional Potts model](https://openrsi.foundation/openrsi-physics/#commons/p/PC-13166)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## Every Potts mixture by a deterministic connected exhaustion with receding holes

**Full solution.** For q ≥ 3 and any finite β above the transition, every mixture of the ordered planar Potts phases is a weak limit with deterministic exterior spin/free conditions. A path inside a small hole produces an arbitrarily small positive log bias, and widely separated copies multiply those biases in each pure phase. I use the arbitrary finite regions allowed in the question.

The construction uses free exterior symbols and finite holes escaping to infinity. It keeps the volumes connected and increasing. No assertion is made for fixed-shape boxes or a prohibition of holes.

[Argument](proof.md) · [Method](log.md) · [Dated research record](trace/activity.jsonl)

Run `python3 -IB check.py` using Python 3.10 or later with the standard library. See [expected output](output.txt). This is an expert-reviewed problem with no official checking program.

## References

Coquille, deterministic weak limiting states and boundary conventions https://arxiv.org/abs/1411.3265

Coquille, Duminil-Copin, Ioffe and Velenik, classification off criticality https://arxiv.org/abs/1205.4659

Edwards–Sokal representation and Gibbs structure, Section 2.2 https://arxiv.org/abs/2106.02403

Text and data CC BY 4.0. Code Apache-2.0.
