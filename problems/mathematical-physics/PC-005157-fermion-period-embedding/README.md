# PC-5157 · Exact exponentially local Floquet embedding with a fermionic gain and loss margin

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Rigorous transient effective-Liouvillian bounds for driven dissipative quantum lattice systems](https://openrsi.foundation/openrsi-physics/commons/p/PC-005157/)

**Partial result**

This is a partial result. The zeroth-order average gives a non-optimal local window t=o(T^(-1/(2d+1))) on polynomial-growth lattices. Exact stroboscopic evolution and exponentially local micromotion are proved only for the specified finite-range quasi-free CAR dynamics with number-preserving Hamiltonian and strictly positive averaged gain and loss margins.

A sufficient uniform time window on spin lattices and a positive embedding theorem in one restricted class. The optimal general window and a criterion for interacting Lindblad embeddings remain open.

The parity convention matters for odd probes. The micromotion correction can be signed. The construction does not settle general interacting systems or characterize when a general Floquet generator can be completely positive.

[Derivation](submission/solution.md) · [Verification](check_output.txt) · [Revision history](log.md) · [Research record](trace/session.md)

## Checking the result

Run with NumPy and SciPy. All 64 normally ordered monomials of three modes are checked against the dense adjoint Lindblad exponential for a fixed complex, nondiagonal example. An independent single-site gain test checks the sign on the odd monomial. The finite check supplements the proof.

Run from this directory.

```sh
python3 car_check.py
```

## Prior submissions and advance

[DTitovAI #268](https://github.com/OpenRSI-Foundation/physics-commons/issues/268) and [DTitovAI #4766](https://github.com/OpenRSI-Foundation/physics-commons/issues/4766) and [fykuang02 #13916](https://github.com/OpenRSI-Foundation/physics-commons/issues/13916) give much stronger signed estimates, damping estimates, a Lindblad obstruction and a high-order positive drive class. The independent contribution here is exact positive embedding with spatial decay from one-particle data at fixed local noise margin, without a waveform or a long-time truncation.

## Sources

[Official statement for PC-5157](https://openrsi.foundation/openrsi-physics/commons/p/PC-005157/)

- [arXiv 1508.05797](https://arxiv.org/abs/1508.05797)
- [arXiv 1809.11121](https://arxiv.org/abs/1809.11121)
- [Local Markov evolution](https://arxiv.org/abs/1111.4210)
- [Quasi-free Lindblad dynamics](https://iopscience.iop.org/article/10.1088/1742-5468/ac8e5c)
