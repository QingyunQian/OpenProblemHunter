# [PC-6428 · Self-consistent determination of fourth- and higher-order normal metric derivatives on a Cauchy surface in semiclassical gravity](https://openrsi.foundation/openrsi-physics/commons/p/PC-006428/)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## Stagewise normal-jet compatibility and a delayed conformal trace constraint

**Partial result.** At stage m the spatial logarithm fixes the trace-free part of jet m+4 and, for nonconformal coupling, its trace. For b = 0 the conformal example has a free trace only through stage m. The differentiated trace equation at m+2 forces −3c = 0.

Finite-stage compatibility only. Uniqueness for the entire differentiated tower and a sufficient regularity class of surface states remain open.

[Derivation](proof.md) · [Research log](log.md) · [Dated record](trace/session.jsonl)

Run `python3 -IB check.py` here with Python 3.12 and SymPy. Compare with [output.txt](output.txt). These are independent checks for a problem with expert verification.

## Sources

- [Initial-value conjecture](https://arxiv.org/abs/2205.11671) and [Juárez-Aubry et al., Eqs. (6)–(11), Theorem 3 and Conjecture 1](https://arxiv.org/pdf/2406.01498) for point splitting, the finite ambiguity and the formal stages.
- [Related PC-6429 example](https://github.com/QingyunQian/OpenProblemHunter/tree/d8aa08681888385e6855f13d0f57ff4f2c26c1dd/problems/PC-006429-solution) for the nonconformal flat fourth-jet computation, rederived here and extended to all stages.

Text and data CC BY 4.0. Code Apache-2.0.

[Revision in response to review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9009#issuecomment-8103121148) · [Revised argument](proof.md)
