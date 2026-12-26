# [PC-4663 · Inverse-soft construction for the two remaining one-loop anomalous MHV sectors](https://openrsi.foundation/openrsi-physics/commons/p/PC-004663/)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## Inverse-soft interpolation for the zero- and one-minus anomalous MHV amplitudes

**Claim** · full solution

Both sectors follow from the known five-point seeds by an all-line rescaling and two square-spinor recoils per soft term. The charged scalar-graviton projection of the one-loop duality Ward identity gives a local insertion with tree attachments. After clearing graviton soft poles the stripped amplitude is a polynomial fixed by leading soft values and one first derivative. No sub-subleading loop theorem is required.

This is the anomalous amplitude before the finite cancellation counterterm, in the seed conventions. The physical inputs include the local one-loop duality Ward breaking and ordinary supersymmetric factorization. The construction applies to both sectors at all multiplicities starting from the four- and five-point data. Finite-field computations check the six-point implementation.

[Derivation](proof.md) · [Research log](log.md) · [Dated record](trace/session.jsonl)

Run `python3 -IB check.py` here with Python 3.10 or later, standard library. Compare with [output.txt](output.txt). These are independent checks for a problem with expert verification.

## Sources

- [Bern, Parra-Martinez and Roiban, Eqs. (1)–(10)](https://arxiv.org/pdf/1712.03928) give the five-point seeds, soft normalization and open inverse-soft question.
- [Bossard, Howe and Stelle, Section 4.1](https://arxiv.org/pdf/1304.7753) give the anomalous one-loop duality Ward identity. See also [Carrasco et al., Section 2.4](https://arxiv.org/pdf/1303.6219) for scalar and gravitational backgrounds and [Witten, abelian dualization](https://arxiv.org/pdf/hep-th/9505186).
- [Cheung et al., Eq. (5)](https://arxiv.org/pdf/1509.03309) introduce the rescaling momentum shift.
- [Cachazo and Strominger, soft operators](https://arxiv.org/pdf/1404.4091) and [Laddha and Sen, tree theorem with nonminimal couplings](https://arxiv.org/pdf/1706.00759) supply the soft input. [Bern, Davies and Nohle](https://arxiv.org/pdf/1405.1015) discuss subtleties for loop soft theorems.

Text and data CC BY 4.0. Code Apache-2.0.
