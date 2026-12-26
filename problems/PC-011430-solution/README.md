# [PC-11430 · Angular escape probabilities for unboxed dispersing billiards with eclipses](https://openrsi.foundation/openrsi-physics/commons/p/PC-011430/)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## Physical angular escape law with eclipses, a uniform tail certificate and a differential cross section

**Claim** · full solution

For any finite smooth strictly convex configuration the omitted probability from collision m onward is at most 2 times the sum of perimeters times the maximum incoming line density divided by m, simultaneously for every angular interval. I give the exact law, a tighter computable remainder, and for positive curvature an angle-pair formula with at most one physical path per word and an explicit matrix criterion for exponential angular-density tails. The three-disk eclipse example has total mass below 0.00003235 from bounce 8 onward.

Visibility is tested on the physical rays. The universal estimate allows arbitrary hole size and no lower curvature bound. The stronger exponential criterion is sufficient only. The question asks for an escape law with tail control, distinct from the broader cone contraction problem.

[Derivation](proof.md) · [Research log](log.md) · [Dated record](trace/session.jsonl)

Run `python3 -IB check.py` here with Python 3.12, NumPy 2.2.6 and SciPy 1.15.3. Compare with [output.txt](output.txt). These are independent checks for a problem with expert verification.

## Sources

- [Demers and Liverani, 2026](https://arxiv.org/abs/2606.10155), especially the scattering discussion and Problem 8.7.
- [Demers and Liverani, Projective Cones for Sequential Dispersing Billiards](https://arxiv.org/abs/2104.06947), context on the cone approach. No mixing theorem is invoked.

Text and data CC BY 4.0. Code Apache-2.0.
