# [PC-5840 · Extension of the infinite moment-equation dynamical system for semiclassical gravity beyond FLRW cosmology](https://openrsi.foundation/openrsi-physics/commons/p/PC-005840/)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## Partial result on positive local stress lifts and two special semiclassical families

**Partial result.** For one conformally flat family the state is constructed after solving the trace equation. Explicit positive data can lack local Killing fields. The second family consists of plane waves with Killing fields. The unrestricted hierarchy is only a set of jet identities.

Convergence, derivative loss, positivity for general jets and existence for independently prescribed state and metric data remain open.

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9977#issuecomment-8115959885) identifies [Juárez-Aubry and Modak, Theorem 7](https://arxiv.org/abs/2110.01719) for local conformally static solutions from constrained data and [Juárez-Aubry, Theorem 1](https://arxiv.org/abs/2412.08402) for ξ = 1/2 without guaranteed positivity.

[Derivation](proof.md) · [Research log](log.md) · [Dated record](trace/session.jsonl)

Run `python3 -IB check.py` here with Python 3.12 and SymPy 1.14. Compare with [output.txt](output.txt). These are independent checks for a problem with expert verification.

## Sources

- [Gottschalk and Siemssen, the moment problem beyond FLRW](https://arxiv.org/abs/1809.03812)
- [Recent developments in semiclassical gravity](https://arxiv.org/abs/2509.02051)
- [The Cauchy surface Hadamard condition and stress](https://arxiv.org/abs/2406.01498)
- [Semiclassical gravity with a conformally covariant field](https://arxiv.org/abs/2110.01719)
- [Special solutions and quantum stealths](https://arxiv.org/abs/2412.08402)
- [Herzog and Huang, Eq. (23), stress from the conformal anomaly](https://arxiv.org/abs/1301.5002)
- [Wave tails on plane-wave geometries](https://arxiv.org/abs/1309.5020)
- [Scalar propagator for planar gravitational waves](https://arxiv.org/abs/2204.12930)

Text and data CC BY 4.0. Code Apache-2.0.

[Revision in response to review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9977#issuecomment-8115959885) · [Revised argument](proof.md)
