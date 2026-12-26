# [PC-12436 · K3 periods of the five-point two-loop tardigrade maximal cut](https://openrsi.foundation/openrsi-physics/commons/p/PC-012436/)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## Analytic periods of the five-point tardigrade from a four-nodal cut quartic

**Claim** · full solution

I project the momentum-space cut from two points at infinity, retaining the exact Jacobian, and prove that the resulting quartic has four ordinary nodes at generic massless-internal kinematics. An explicit gamma series with square-root continuation computes all 22 periods on a marked rational homology basis. Local resolution charts justify the terminal evaluation at the singular quartic.

The basis is on the resolved compact K3. Some combinations of cycles have zero holomorphic period. The formulas are for generic external clusters with massless internal lines. The deformation parameter for the computation lies in coefficient space and need not preserve the graph topology at intermediate values.

[Derivation](proof.md) · [Research log](log.md) · [Dated record](trace/session.jsonl)

Run `python3 -IB check.py` here with Python 3.10 or later with SymPy. Compare with [output.txt](output.txt). These are independent checks for a problem with expert verification.

## Sources

- [Prescriptive Unitarity and Rigidity at Two Loops, Appendix C](https://arxiv.org/pdf/2305.00394) poses the period problem.
- [Doran–Harder–Vanhove with Pichon-Pharabod, Section 8 and Appendix B](https://arxiv.org/pdf/2302.14840) treat the graph motive, a quartic and cycle lattices in the general-mass analysis.
- [The spectrum of Feynman-integral geometries at two loops, Section 4.5](https://arxiv.org/pdf/2512.13794) gives a general-mass cut via a sextic double cover.
- [Sertöz, Computing Periods of Hypersurfaces, Section 4](https://arxiv.org/pdf/1803.08068) gives the Fermat deformation and Pham cycle framework. The smooth-start period code and character test are shared with [my three-loop wheel solution](https://github.com/QingyunQian/OpenProblemHunter/tree/cbbb33f5b774840aad7a381b9065b2ef1b17014c/problems/PC-012438-solution).

Text and data CC BY 4.0. Code Apache-2.0.
