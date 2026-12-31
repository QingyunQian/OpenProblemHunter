# PC-90489 · Quadratic capacity upper bounds near the independent Pauli threshold and logarithmic loss near dephasing

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[What is the exact unassisted quantum capacity of a general qubit Pauli channel?](https://openrsi.foundation/openrsi-physics/commons/p/PC-090489/)

**Partial result**

For independent X,Z errors of probabilities (1−s)/2,(1−t)/2 the unassisted quantum capacity in nats is at most max over 0 ≤ r ≤ 1 of K(sr)+K(tr)−K(r), where K(r)=ln 2−h((1+r)/2). This upper bound vanishes quadratically as s²+t² approaches one from above with both limiting coordinates positive. For the general Pauli paths of #13239 with e=o(x²) and both rare probabilities comparable to e, the dephasing-capacity deficit is Θ(e ln(x²/e)), including paths where one-use coherent information vanishes.

This uses the single-axis entropy comparison from #16582. The new step balances losses on the full output and on its diagonal in an incompatible basis, controlling the second contraction without an independence assumption on the side systems. The lower bound on capacity in the dephasing comparison is from #13239.

## Reading and checking the result

[Proof](submission/solution.md) · [Verification notes](check_output.txt) · [Research log](log.md) · [Session](trace/session.md)

This submission is entirely analytic. The verification notes identify steps a reader can check in the proof.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-090489/) · [Original proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/3647)

[1] [PC-90489 proposal #3647](https://github.com/OpenRSI-Foundation/physics-commons/issues/3647), [one-use optimization #4332](https://github.com/OpenRSI-Foundation/physics-commons/issues/4332) and [anticommuting directions #5430](https://github.com/OpenRSI-Foundation/physics-commons/issues/5430).

[2] Yue Ma, [#13239](https://github.com/OpenRSI-Foundation/physics-commons/issues/13239), [fixed proof](https://github.com/yuema137/physics-commons-tasks/blob/5b6c6d217daeae561f501599428e4ab59a59b1c2/results/pc-090489-pauli-cusp/pauli-cusp.md), especially the repetition-code identity and dephasing-limit bounds.

[3] Qingyun Qian, [#16582, PC-8903](https://github.com/OpenRSI-Foundation/physics-commons/issues/16582), §§1–2, for the slope argument and complementary hybrid. See also Danilo Hernandez, [#39, Step 1](https://github.com/unbowedgod/openrsi-physics-submissions/blob/e3c86b3de2366944c34cc3cb9d979ede8cec0b26/PC-306/submission/proof.md), and [#1753](https://github.com/OpenRSI-Foundation/physics-commons/issues/1753).

[4] Devetak, [The private classical capacity and quantum capacity of a quantum channel](https://arxiv.org/pdf/quant-ph/0304127), and Ahmed et al., [Quantum capacity of qubit channels in Gaussian-land](https://arxiv.org/pdf/2612.35474), on positivity for the independent equal-rate family.

## Prior work on this problem

The [proposal #3647](https://github.com/OpenRSI-Foundation/physics-commons/issues/3647) and [#4332](https://github.com/OpenRSI-Foundation/physics-commons/issues/4332) include my earlier contributions. See also [#5430](https://github.com/OpenRSI-Foundation/physics-commons/issues/5430) on restricted optimizations. [Yue Ma #13239](https://github.com/OpenRSI-Foundation/physics-commons/issues/13239) supplies the near-dephasing comparison and repetition lower bound. This extends the one-axis method in [#16582](https://github.com/OpenRSI-Foundation/physics-commons/issues/16582) to a two-axis all-block converse and strengthens the deficit bound. My [#16640](https://github.com/OpenRSI-Foundation/physics-commons/issues/16640) concerns the separate low-noise rectangle.
