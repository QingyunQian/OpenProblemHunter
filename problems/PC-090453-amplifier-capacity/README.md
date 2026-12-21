# PC-90453 · Exact quantum capacity on a larger thermal amplifier region

[Question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90453) · [Proposal #3586](https://github.com/OpenRSI-Foundation/physics-commons/issues/3586) · Partial solution with exact values

Let $\kappa>1$, $b>0$, $d=1-1/\kappa$, $\phi=(1+\sqrt5)/2$ and $g(x)=(1+x)\log_2(1+x)-x\log_2 x$. Our unassisted result in qubits per channel use is

$$Q=-\log_2 d-g(b)\qquad\text{if}\quad
 d+[2+2(1+\phi)b]d^2\le(\sqrt{1+b}-\sqrt b)^2.$$

This replaces $2+6b$ in the [previous condition, Corollary 2(b)](https://arxiv.org/pdf/2612.25094v1) with a strictly smaller coefficient for every positive bath population. For instance at $b=1/10$, $\kappa=717/500$ the previous dimensionless test exceeds 1.007 and ours is below 0.995. The answer there is exactly $\log_2(717/217)-g(1/10)$. Outside the enlarged range the unresolved part of the question remains.

The [shared proof](proof.md) combines the environmental identity in that work with the gain and loss estimates from [Zhuang, Appendix F](https://arxiv.org/pdf/2612.27473v1). It also gives the finite-energy result for all sufficiently large budgets at strict interior points. The [additive specialization](../PC-090320-additive-capacity) uses the same theorem.

Run `python3 check.py` for the rational endpoint and example checks. [Sample output](check.txt) rounds the displayed decimals. The proof uses no numerical optimization.

## Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver<br>
Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Text and original data under CC BY 4.0. Code under Apache-2.0. External sources retain their respective terms. The trajectory records selected commands and results in UTC with third-party excerpts and unrelated material omitted.
