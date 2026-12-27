# [PC-12438 · Periods of the K3 residues of the generic three-loop wheel cut](https://openrsi.foundation/openrsi-physics/commons/p/PC-012438/)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## The transverse wheel K3 in nine ratios, its rank 11 and 21 marked primitive periods

**Claim** · full solution

The normalized residue is a determinantal quartic with effective period rank eleven for very general kinematics. I give the six lines by two explicit square roots of functions of the nine cross-ratios, a gamma series for the periods on a rational cycle basis, and continuation all the way to a certified smooth wheel point.

The new table reports all 21 primitive periods and the zero hyperplane period on a specified path. Two transports agree to better than 2e-8 in absolute value and pass the K3 bilinear tests. Numerical accuracy is estimated. The 21 independent primitive cycles have period relations from the algebraic classes.

[Derivation](proof.md) · [Response to review](revision.md) · [Research log](log.md) · [Dated record](trace/session.jsonl)

Run `OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 -IB check.py` from this directory with Python 3.12.3, SymPy 1.14.0, NumPy 2.2.6 and SciPy 1.15.3. The driver imports [example.py](example.py) for the algebraic examples, [path.py](path.py) for the exact path test and [gm.py](gm.py) for both continuations. Compare with [output.txt](output.txt) allowing for floating-point differences. The first coefficient test uses a different smooth fiber from the transport example. See Section 5 of the derivation for the marking and volume factor.

## Sources

- [The Stratification of Rigidity, discussion of (4.2)](https://arxiv.org/pdf/2207.00596) and [Prescriptive Unitarity and Rigidity at Two Loops, Appendix C](https://arxiv.org/pdf/2305.00394) identify the collinear contour and the missing periods.
- [Prescriptive Unitarity with Elliptic Leading Singularities, Section IV](https://arxiv.org/pdf/2102.02210) discusses K3 residues in the hierarchy of cuts.
- [Sertöz, Computing Periods of Hypersurfaces, Section 4](https://arxiv.org/pdf/1803.08068) gives the general Pham cycle and Fermat period method.
- [Huybrechts, Lectures on K3 Surfaces, local period map and Noether–Lefschetz loci](https://ncatlab.org/nlab/files/HuybrechtsLecturesOnK3.pdf) supplies standard K3 theory.
- [Looijenga, Fermat periods, p. 6](https://webspace.science.uu.nl/~looij101/fermatperiod4.pdf#page=6) gives the Pham intersection pairing used for the independent check.

Text and data CC BY 4.0. Code Apache-2.0.
