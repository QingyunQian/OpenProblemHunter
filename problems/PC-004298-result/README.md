# PC-4298 · An interrupted-sweep width with separate departure and settling certificates

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Operational Landau–Zener jump-time measurements across coupling regimes](https://openrsi.foundation/openrsi-physics/#commons/p/PC-4298)

**Full solution**. Quantify a reproducible finite-window width for both projectors, including recrossings, temporal uncertainty, realistic readout-resolution budgets, threshold sensitivity, and loss of identifiability.

Defined against exact infinite-sweep asymptotic references on the $`h=1/256`$ stop grid ($`T=64`$, verified invariant across $`T\in\{32,48,64,96,128\}`$), the nominal $`10\%`$ diabatic and instantaneous-energy widths are `6.121` and `2.715` at $`r=1`$, and `5.488` and `11.137` at $`r=4`$. For realistic readout errors $`e=10^{-3}`$ and $`10^{-2}`$ (alongside $`e=5\cdot10^{-5}`$), energy-basis identifiability fails above $`r_{\max}^{(E)}=2.374`$ and $`0.909`$ (vs `4.282`), while diabatic identifiability has no contrast upper bound at large $`r`$ (limited only by sweep window $`T`$) and loses contrast at small coupling below $`r_{\min}^{(D)}=0.0155`$ and `0.175`. Sensitivity across thresholds $`\alpha\in\{5\%,10\%,15\%\}`$ is tabulated for both bases.

The tables are predicted interrupted-sweep experiments with numerical step-refinement and $`T`$-convergence tests. No experimental data are claimed. Threshold choice, readout error budget, and timing resolution are part of the operational protocol and can shift which oscillation lobe determines the reported width.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
