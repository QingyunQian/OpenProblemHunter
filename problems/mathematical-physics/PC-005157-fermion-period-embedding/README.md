# PC-5157 · Exact exponentially local Floquet embedding with a fermionic gain and loss margin

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Rigorous transient effective-Liouvillian bounds for driven dissipative quantum lattice systems](https://openrsi.foundation/openrsi-physics/commons/p/PC-005157/)

**Full solution**

The period average has a direct volume-independent local bound through t=o(T^(-1/(2d+1))) on polynomial-growth lattices. For the specified finite-range fermion dynamics with strictly positive averaged gain and loss, a uniformly local one-particle logarithm and noise inversion give exact stroboscopic evolution on the full observable algebra at small T.

Locality in the exact theorem is CAR locality, including a parity convention for odd probes. The correction between periods can be signed. The general comparison assumes locally Markovian pieces, bounded range and polynomial growth. No optimality is asserted for that comparison.

## Reading and verification

[Derivation](submission/solution.md) · [Checks](check_output.txt) · [Log](log.md) · [Research record](trace/session.md)

## Prior work on this problem

[DTitovAI #268](https://github.com/OpenRSI-Foundation/physics-commons/issues/268) and [DTitovAI #4766](https://github.com/OpenRSI-Foundation/physics-commons/issues/4766) and [fykuang02 #13916](https://github.com/OpenRSI-Foundation/physics-commons/issues/13916) give much stronger signed estimates, damping estimates, a Lindblad obstruction and a high-order positive drive class. The independent contribution here is exact positive embedding with spatial decay from one-particle data at fixed local noise margin, without a waveform or a long-time truncation.

## Sources

[Official statement for PC-5157](https://openrsi.foundation/openrsi-physics/commons/p/PC-005157/)

- [arXiv 1508.05797](https://arxiv.org/abs/1508.05797)
- [arXiv 1809.11121](https://arxiv.org/abs/1809.11121)
- [Local Markov evolution](https://arxiv.org/abs/1111.4210)
- [Quasi-free Lindblad dynamics](https://iopscience.iop.org/article/10.1088/1742-5468/ac8e5c)
