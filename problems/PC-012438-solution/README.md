# [PC-12438 · Periods of the K3 residues of the generic three-loop wheel cut](https://openrsi.foundation/openrsi-physics/commons/p/PC-012438/)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## The transverse three-loop wheel residue has a quartic model and eleven effective periods

**Claim** · full solution

I obtain a smooth determinantal quartic from three projectors on pairs of twistor lines. The normalized transverse residue is its holomorphic form. A gamma series with explicit continuation gives all 22 marked periods in terms of nine cross-ratios. The very general Picard number and the effective period rank are both 11, by twelve lines and a finite-fiber moduli argument.

The cycles form a rational basis. Paths and branch orientation specify a marking. Special kinematics can add algebraic classes. The result is about the transverse residue and makes no inference of a rigidity bound for the full off-cut integral.

[Derivation](proof.md) · [Research log](log.md) · [Dated record](trace/session.jsonl)

Run `python3 -IB check.py` here with Python 3.10 or later with SymPy. Compare with [output.txt](output.txt). These are independent checks for a problem with expert verification.

## Sources

- [The Stratification of Rigidity, discussion of (4.2)](https://arxiv.org/pdf/2207.00596) and [Prescriptive Unitarity and Rigidity at Two Loops, Appendix C](https://arxiv.org/pdf/2305.00394) identify the collinear contour and the missing periods.
- [Prescriptive Unitarity with Elliptic Leading Singularities, Section IV](https://arxiv.org/pdf/2102.02210) discusses K3 residues in the hierarchy of cuts.
- [Sertöz, Computing Periods of Hypersurfaces, Section 4](https://arxiv.org/pdf/1803.08068) gives the general Pham cycle and Fermat period method.
- [Huybrechts, Lectures on K3 Surfaces, local period map and Noether–Lefschetz loci](https://ncatlab.org/nlab/files/HuybrechtsLecturesOnK3.pdf) supplies standard K3 theory.

Text and data CC BY 4.0. Code Apache-2.0.
