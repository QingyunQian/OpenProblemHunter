# Research log for PC-90489

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Timestamped research record](trace/session.md) · [Proof](submission/solution.md)

The proof builds on the dephasing integral and complementary hybrid in PC-8903. A concavity argument treats two incompatible axes and yields a converse for independent errors. Orthogonal branch registers extend it to mixtures. Comparing with the previous repetition-code lower bound identifies the order of the deficit on a family of paths in the full simplex.

## Verification

For the one-axis profile, twice the positive-part gap plus the parameter is increasing. The difference from the chosen triangle can only cross upward. The comparison for the second axis uses the loss after complete dephasing on that axis and the 1-Lipschitz property. This controls either ordering of S and S′. At a regular boundary point the quartic coefficient is strictly negative. In the rare-error decomposition the four weighted masses sum to 1−e+d₀ and the remaining single Pauli costs at most (e−d₀) ln 2 in nats. The repetition bound uses the published second moment from #13239 in the same normalization.

## Scope

This uses the single-axis entropy comparison from #16582. The new step balances losses on the full output and on its diagonal in an incompatible basis, controlling the second contraction without an independence assumption on the side systems. The lower bound on capacity in the dephasing comparison is from #13239.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-090489/) · [Original proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/3647)

[1] [PC-90489 proposal #3647](https://github.com/OpenRSI-Foundation/physics-commons/issues/3647), [one-use optimization #4332](https://github.com/OpenRSI-Foundation/physics-commons/issues/4332) and [anticommuting directions #5430](https://github.com/OpenRSI-Foundation/physics-commons/issues/5430).

[2] Yue Ma, [#13239](https://github.com/OpenRSI-Foundation/physics-commons/issues/13239), [fixed proof](https://github.com/yuema137/physics-commons-tasks/blob/5b6c6d217daeae561f501599428e4ab59a59b1c2/results/pc-090489-pauli-cusp/pauli-cusp.md), especially the repetition-code identity and dephasing-limit bounds.

[3] Qingyun Qian, [#16582, PC-8903](https://github.com/OpenRSI-Foundation/physics-commons/issues/16582), §§1–2, for the slope argument and complementary hybrid. See also Danilo Hernandez, [#39, Step 1](https://github.com/unbowedgod/openrsi-physics-submissions/blob/e3c86b3de2366944c34cc3cb9d979ede8cec0b26/PC-306/submission/proof.md), and [#1753](https://github.com/OpenRSI-Foundation/physics-commons/issues/1753).

[4] Devetak, [The private classical capacity and quantum capacity of a quantum channel](https://arxiv.org/pdf/quant-ph/0304127), and Ahmed et al., [Quantum capacity of qubit channels in Gaussian-land](https://arxiv.org/pdf/2612.35474), on positivity for the independent equal-rate family.

## Prior work on this problem

The [proposal #3647](https://github.com/OpenRSI-Foundation/physics-commons/issues/3647) and [#4332](https://github.com/OpenRSI-Foundation/physics-commons/issues/4332) include my earlier contributions. See also [#5430](https://github.com/OpenRSI-Foundation/physics-commons/issues/5430) on restricted optimizations. [Yue Ma #13239](https://github.com/OpenRSI-Foundation/physics-commons/issues/13239) supplies the near-dephasing comparison and repetition lower bound. This extends the one-axis method in [#16582](https://github.com/OpenRSI-Foundation/physics-commons/issues/16582) to a two-axis all-block converse and strengthens the deficit bound. My [#16640](https://github.com/OpenRSI-Foundation/physics-commons/issues/16640) concerns the separate low-noise rectangle.
