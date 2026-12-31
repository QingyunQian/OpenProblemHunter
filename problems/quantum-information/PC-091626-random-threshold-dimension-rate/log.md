# Research log for PC-91626

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Timestamped research record](trace/session.md) · [Proof](submission/solution.md)

I compared the two prior deterministic approximations with the question about random dimension. The tree edge inequality holds uniformly in the auxiliary size. The interpolation estimate freezes the auxiliary coefficients while varying the sampling dimension. Concentration and a covering argument then make the matrix test bound simultaneous, including tests selected from the observed triple. The two directions of transfer of a parent use different approximations.

## Verification

Clearing the denominator in the single-edge bound leaves 4(x−1/3)². For the rational interpolation, the degree bound is quadratic in q and h is inverse quadratic in that bound. Two Markov inequalities thus cost order q^16. In the lower transfer k m is O(d^(1/64) log^4 d), giving O(d^(−3/4) log^64 d) for the failure probability before concentration of the optimum. The upper transfer uses words through length 2n+1, including the extra distinguished letter. Concentration is applied after the expectation estimates, avoiding an invalid direct summation of the weaker probabilities.

## Scope

Titov [2] established convergence and computability. The lower bound and the deterministic approximation rates used here are from [3]. The new bounds concern the physical random matrix dimension and the dimension of arbitrary matrix tests. They do not shrink the numerical bracket established in [3].

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-091626/) · [Original proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/15711)

[1] Xiaotian Li, [proposal and discussion](https://github.com/OpenRSI-Foundation/physics-commons/issues/15711), including the Pauli bound.

[2] Denis Titov, [#16075](https://github.com/OpenRSI-Foundation/physics-commons/issues/16075), [fixed proof](https://github.com/DTitovAI/physics-commons-research/blob/81ac484e65387040d45b3954b29558f7016a1644/pc-91626/proof.md), §§1–4.

[3] 曹皓玮, [#16112](https://github.com/OpenRSI-Foundation/physics-commons/issues/16112), [fixed proof](https://github.com/gitchw/physics-commons-contributions/blob/6408e2d8de73c7dea896291493a511ca6a2cb635/pc91626/proof.md), §§2–3 and 6.

[4] Collins and Male, [The strong asymptotic freeness of Haar and deterministic matrices](https://arxiv.org/pdf/1105.4345), Theorem 1.4. The balanced diagonal converges strongly to a symmetric involution. Its free Haar conjugates have the regular tree law since the trace of a nonempty reduced word vanishes by freeness.

[5] Chen, Garza-Vargas, Tropp and van Handel, [A new approach to strong convergence](https://tropp.caltech.edu/papers/CGV%2B26-New-Approach.pdf), especially §2 and Lemmas 4.1–4.3 on interpolation and rational Markov bounds.

[6] Collins, Matsumoto and Novak, [The Weingarten Calculus](https://arxiv.org/pdf/2109.14890), unitary integration formula and Theorem 4.3.

[7] E. Meckes and M. Meckes, product unitary concentration, [statement in E. Meckes's lecture notes](https://case.edu/artsci/math/mwmeckes/elizabeth/web/Meckes_SAMSI_Lecture2.pdf#page=92).

## Prior work on this problem

[Titov, #16075](https://github.com/OpenRSI-Foundation/physics-commons/issues/16075) gives convergence and a computable limit. [#16112](https://github.com/OpenRSI-Foundation/physics-commons/issues/16112) improves its lower approximation and deterministic convergence rates. This paper transfers those estimates to random dimension and proves a simultaneous bound for small auxiliary tests.
