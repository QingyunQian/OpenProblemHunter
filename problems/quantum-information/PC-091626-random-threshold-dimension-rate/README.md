# PC-91626 · Random-dimension rates and a sharp size barrier for joint-measurement witnesses

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Do random balanced binary quantum measurements reach the worst-case threshold for joint measurability?](https://openrsi.foundation/openrsi-physics/commons/p/PC-091626/)

**Partial result**

For the limit $L$ of [2], almost surely $-O((\log\log d)/\log d)\le \tau_d-L\le O((\log\log d)^{4/3}/(\log d)^{2/3})$. Moreover all optimized matrix tests with auxiliary size $2\le r=o(\sqrt d)$ give limiting threshold exactly $\sqrt{3/8}$, even with data-dependent test matrices. If $L$ is strictly smaller then excluding a fixed intermediate visibility needs auxiliary size at least $c_t\sqrt d$.

Titov [2] established convergence and computability. The lower bound and the deterministic approximation rates used here are from [3]. The new bounds concern the physical random matrix dimension and the dimension of arbitrary matrix tests. They do not shrink the numerical bracket established in [3].

## Reading and checking the result

[Proof](submission/solution.md) · [Verification notes](check_output.txt) · [Research log](log.md) · [Session](trace/session.md)

This submission is entirely analytic. The verification notes identify steps a reader can check in the proof.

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
