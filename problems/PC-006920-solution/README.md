# [PC-6920 · Reconstruction of terms invisible to four-dimensional massless unitarity cuts](https://openrsi.foundation/openrsi-physics/commons/p/PC-006920/)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## Massless three- and four-point input fixes Gram insertions through five loops in dimensionally reduced maximal Yang–Mills

**Claim** · full solution

I give a four-dimensional on-shell input rule for the complete tree-sewn cuts, including cut-invisible numerator terms, of two- through five-loop N=4 Yang–Mills amplitudes with any number of external gluons, in the supersymmetric spin scheme specified in the proof. Two complex massless samples at fixed longitudinal momenta fix each cubic. A four-point on-shell subtraction fixes the instantaneous contact. Rotating the multiplet state labels at cubic vertices and contracting the scalar insertions gives a finite Gram polynomial. The test reconstructs both invisible parity-even six-gluon coefficients on ninefold cuts, solving for all 495 quartic coefficients per topology in each of two prime fields.

Uses the full four-dimensional multiplet and a specified dimensional-reduction prescription. The rule keeps formal Gram variables. A four-dimensional restriction of an arbitrary final integrand would not specify its continuation. The light-cone action structure and published six-gluon coefficients are prior work. The two finite-field tests check the algorithm. The proof for general cuts is analytic and includes nonmaximal cuts. Revision to the materials corrects a displayed sign in six.md for the middle cut. The test code, scalar labels, results and claim are unchanged.

[Derivation](proof.md) · [Research log](log.md) · [Dated record](trace/session.jsonl)

Run `python3 -IB check.py` here with Python 3.12 and NumPy 2.2.6 on 64-bit Linux. Compare with [output.txt](output.txt). These are independent checks for a problem with expert verification.

## Sources

- [Bern et al., motivating question](https://arxiv.org/abs/2304.07392)
- [Bern et al., six-gluon benchmark, Fig. 3 and Sec. III](https://arxiv.org/abs/0803.1465)
- [Ananth, Brink and Ramond, light-cone oxidation](https://arxiv.org/abs/hep-th/0405150)
- [Bern et al., generalized unitarity and six-dimensional helicity](https://arxiv.org/abs/1010.0494)
- [Kiermaier, Coulomb-branch amplitudes from soft scalars](https://arxiv.org/abs/1105.5385)
- [Plefka, Schuster and Verschinin, amplitude uplift](https://arxiv.org/abs/1405.7248)

Text and data CC BY 4.0. Code Apache-2.0.
