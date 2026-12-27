# [PC-12436 · K3 periods of the five-point two-loop tardigrade maximal cut](https://openrsi.foundation/openrsi-physics/commons/p/PC-012436/)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## Analytic periods on the massless tardigrade cut with marked transport through four nodes

**Claim** · full solution

I give the four-nodal quartic, the cut Jacobian and the gamma-series solution on a rational basis of its K3 resolution. A marked two-segment path and square-root lift specify the cycles. The revision computes the full period vector at the explicit external momenta of Section 2, including the cut volume.

The path is certified by modular polynomial gcds, allowing exactly the four endpoint nodes. Section 5 gives two numerical continuations, the terminal extrapolation test, and the positive and isotropic pairings in the primitive basis. The numerical error estimates are empirical.

[Derivation](proof.md) · [Response to review](revision.md) · [Research log](log.md) · [Dated record](trace/session.jsonl)

Run `OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 -IB check.py` from this directory with Python 3.12.3, SymPy 1.14.0, NumPy 2.2.6 and SciPy 1.15.3. The driver imports [example.py](example.py) for the algebraic examples, [path.py](path.py) for the exact path test and [gm.py](gm.py) for both continuations. Compare with [output.txt](output.txt) allowing for floating-point differences. The first coefficient test precedes the change of scale used in the two transports. See Section 5 of the derivation for the marking and volume factor.

## Sources

- [Prescriptive Unitarity and Rigidity at Two Loops, Appendix C](https://arxiv.org/pdf/2305.00394) poses the period problem.
- [Doran–Harder–Vanhove with Pichon-Pharabod, Section 8 and Appendix B](https://arxiv.org/pdf/2302.14840) treat the graph motive, a quartic and cycle lattices in the general-mass analysis.
- [The spectrum of Feynman-integral geometries at two loops, Section 4.5](https://arxiv.org/pdf/2512.13794) gives a general-mass cut via a sextic double cover.
- [Sertöz, Computing Periods of Hypersurfaces, Section 4](https://arxiv.org/pdf/1803.08068) gives the Fermat deformation and Pham cycle framework. The smooth-start period code and character test are shared with [my three-loop wheel solution](https://github.com/QingyunQian/OpenProblemHunter/tree/cbbb33f5b774840aad7a381b9065b2ef1b17014c/problems/PC-012438-solution).
- [Looijenga, Fermat periods, p. 6](https://webspace.science.uu.nl/~looij101/fermatperiod4.pdf#page=6) gives the Pham intersection pairing used for the independent check.

Text and data CC BY 4.0. Code Apache-2.0.
