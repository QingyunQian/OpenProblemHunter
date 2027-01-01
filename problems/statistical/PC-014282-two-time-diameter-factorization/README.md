# PC-14282 · An all-order, two-snapshot criterion for continuum charge–current factorization

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Asymptotic charge–current factorization after interacting continuum quenches](https://openrsi.foundation/openrsi-physics/commons/p/PC-014282/)

**Full solution**

Under stated fixed-time clustering at separated current cuts, I characterize the desired order-by-order factorization by a signed first spatial moment of connected density words at times 0 and T. A sufficient test uses permutation invariance only on bounded ballistic windows and tightness of a signed diameter tail. It requires no velocity cutoff. I verify the conditions in a continuum gas of independently moving bound molecules with interacting constituents.

The question asks for conditions. This is a conditional equivalence and sufficient criterion, not a claim that initial clustering alone suffices. The explicit example has confining interactions within molecules, with no forces between different molecules. I make no assertion of the large-time criterion for a finite-coupling Lieb–Liniger quench.

## Reading and checking the result

[Proof](submission/solution.md) · [Verification notes](check_output.txt) · [Research log](log.md) · [Session](trace/session.md)

This submission is entirely analytic. The verification notes identify steps a reader can check in the proof.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-014282/)

[Official PC-014282](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/6aaef94184e3d24930ca7bfbc33a21c2889f1af2/data/commons/p/714.json) · [Horváth, Doyon and Ruggiero, §4.2 and Appendix B](https://arxiv.org/pdf/2507.05954) · [Earlier solution #8712](https://github.com/OpenRSI-Foundation/physics-commons/issues/8712) · [Ballistic fluctuation context](https://arxiv.org/abs/2411.14406)

## Prior work on this problem

Horváth, Doyon and Ruggiero study the factorization and nested commutators. Kuang, Commons #8712, gives an all-order estimate in a paired impenetrable gas using free fermions, plus a cubic criterion for general interactions. The present result treats every word and order using two-time cell counts, with a prescribed summation for oscillatory tails. The interacting molecular example uses no fermionization.
