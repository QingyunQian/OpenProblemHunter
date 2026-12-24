# PC-2476 · A nonlinear gravitational field echo separates two one-query oracles with certainty

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Operational computational advantage from a post-quantum gravitational interaction](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2476)

**Partial result**. A specified post-quantum lattice scalar gravity model with local mass couplings, a propagating quantized mediator, and a finite one-query information-processing benchmark.

A postulated local velocity nonlinearity on the quantized mediator yields a source-dependent echo separating two one-query rotations with certainty, compared to the optimal ordinary quantum success probability of 3/4 even with arbitrary ancillas. Crucially, probe entanglement is not needed for this separation: at $a=0, b=\pi/4$ the probe operation reduces to a product of local rotations, yet measuring $Y$ on probe B alone still identifies the oracle with certainty. Thus the postulated mediator nonlinearity—rather than its ability to entangle the probes—produces the one-query advantage in this lattice model, complementing Fox, Karamchedu, and Mygdalas (arXiv:2606.14806).

A hypothetical controllable lattice model. No general relativity limit, laboratory feasibility, or asymptotic speedup is claimed. Nonlinearity is an extra postulate and is not implied by gravitational entanglement.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
