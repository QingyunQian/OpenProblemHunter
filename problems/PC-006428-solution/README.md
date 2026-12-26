# [PC-6428 · Self-consistent determination of fourth- and higher-order normal metric derivatives on a Cauchy surface in semiclassical gravity](https://openrsi.foundation/openrsi-physics/commons/p/PC-006428/)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## A normal-jet compatibility test and the exceptional conformal trace kernel at every stage

**Claim** · full solution

At every formal stage m, the spatial stress logarithm fixes the trace-free part of the (m+4)-th normal jet and fixes its trace for ξ ≠ 1/6. At conformal coupling one finite prescription-dependent scalar decides trace uniqueness. An allowed fixed prescription gives nonunique jets at every stage even for Hadamard surface data satisfying all equations through that stage.

The proof gives a necessary and sufficient surface test including the finite recheck. The counterexamples concern uniqueness at the claimed differentiation stage. They do not assert that two distinct local semiclassical developments have been constructed.

[Derivation](proof.md) · [Research log](log.md) · [Dated record](trace/session.jsonl)

Run `python3 -IB check.py` here with Python 3.12 and SymPy. Compare with [output.txt](output.txt). These are independent checks for a problem with expert verification.

## Sources

- [Initial-value conjecture](https://arxiv.org/abs/2205.11671) and [Juárez-Aubry et al., Eqs. (6)–(11), Theorem 3 and Conjecture 1](https://arxiv.org/pdf/2406.01498) for point splitting, the finite ambiguity and the formal stages.
- [Related PC-6429 example](https://github.com/QingyunQian/OpenProblemHunter/tree/d8aa08681888385e6855f13d0f57ff4f2c26c1dd/problems/PC-006429-solution) for the nonconformal flat fourth-jet computation, rederived here and extended to all stages.

Text and data CC BY 4.0. Code Apache-2.0.
