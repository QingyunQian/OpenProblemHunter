# PC-14282 · Separated-block bounds for all-order charge–current factorization

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Asymptotic charge–current factorization after interacting continuum quenches](https://openrsi.foundation/openrsi-physics/commons/p/PC-014282/)

**Full solution**

A ballistic-window permutation limit and two quantitative clustering bounds for single, unsubtracted block cumulants imply factorization at every order. A dyadic expansion gives the spatial error before taking the time limit. I prove the bounds for a continuum quantum gas of bound pairs using uniform fractional moments after repeated sharp cuts. The earlier signed diameter identities alone are reformulations.

This answers the conditional question. The gas used for verification has interactions within each molecule only. The conditions are not deduced for generic gases from initial clustering, and no result on finite-coupling Lieb–Liniger is claimed.

## Reading and checking the result

[Proof](submission/solution.md) · [Verification notes](check_output.txt) · [Research log](log.md) · [Session](trace/session.md)

This submission is entirely analytic. The verification notes identify steps a reader can check in the proof.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-014282/)

[Official PC-014282](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/6aaef94184e3d24930ca7bfbc33a21c2889f1af2/data/commons/p/714.json) · [Horváth, Doyon and Ruggiero, §4.2 and Appendix B](https://arxiv.org/pdf/2507.05954) · [Earlier solution #8712](https://github.com/OpenRSI-Foundation/physics-commons/issues/8712) · [Ballistic fluctuation context](https://arxiv.org/abs/2411.14406)

## Prior work on this problem

Horváth, Doyon and Ruggiero study the factorization and nested commutators. Kuang, Commons #8712, gives an all-order estimate in a paired impenetrable gas using free fermions, plus a cubic criterion for general interactions. The present result treats every word and order using two-time cell counts, with a prescribed summation for oscillatory tails. The interacting molecular example uses no fermionization.
