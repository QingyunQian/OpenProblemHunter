# PC-90320 · A larger interval of exact random-displacement quantum capacity

[Question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90320) · [Proposal #3030](https://github.com/OpenRSI-Foundation/physics-commons/issues/3030) · Partial solution with exact values

Use the **variance** $\xi=\sigma^2$ in the problem's convention. With $\phi=(1+\sqrt5)/2$, we obtain

$$
Q(\mathcal N_\sigma)=-\log_2(\mathrm e\,\xi)
\quad\text{for}\quad 0<\xi\le \frac{1}{2(1+\sqrt{1+2(1+\phi)})}.
$$

The endpoint lies strictly between 0.14297102 and 0.14297103. This covers the new interval above $(\sqrt7-1)/12$ from [Pirandola, Corollary 2(c)](https://arxiv.org/pdf/2612.25094v1). For instance at $\xi=7/50$ the exact capacity is $\log_2(50/(7\mathrm e))$ qubits per use. The old test gives 1.0304 and the new one is below 0.971.

[Earlier solution #3224](https://github.com/OpenRSI-Foundation/physics-commons/issues/3224) establishes non-Gaussian improvements in a different regime above $1/\sqrt8$ in variance. Our proof does not use it or assert thermal optimality there. The exact intermediate function beyond our sufficient condition remains open.

See the [shared proof, §§1–5](../PC-090453-amplifier-capacity/proof.md), including the finite-energy version and the equality endpoint. It uses the general environmental identity above and the filtered receiver estimates of [Zhuang, Appendix F](https://arxiv.org/pdf/2612.27473v1). This is the gain-one specialization of the theorem also used for [PC-90453](../PC-090453-amplifier-capacity). Run the [standard-library Python check](../PC-090453-amplifier-capacity/check.py) for the variance endpoint and example using rational enclosures. See [sample output](../PC-090453-amplifier-capacity/check.txt).

## Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver<br>
Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Text and original data under CC BY 4.0. Code under Apache-2.0. External sources retain their respective terms. The trajectory records selected commands and results in UTC with third-party excerpts and unrelated material omitted.
