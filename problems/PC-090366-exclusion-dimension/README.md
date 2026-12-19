# PC-90366 · Sharp asymptotic observation count for diffusive exclusion and exact later plateaus

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90366) · [Complete proof](proof.md) · [Work log](log.md) · [Selected tool records](trace/commands.jsonl)

For every fixed $\tau>0$ and $0<\varepsilon<1/2$, we obtain the matching upper bound and hence $d_\varepsilon(L,\tau)\sim\sqrt{2\log L/\tau}$. The upper bound works for all strongly Rayleigh preparations with the given particle number and site-mean bounds. At logarithmic scaled times strictly between consecutive mode thresholds, with diverging margins, the least count is eventually exactly twice the number of surviving positive frequencies.

This uses the exact-expectation convention. Applying the inverse finite-state semigroup to test functions can be ill-conditioned. No claim about sample complexity or finite-precision reconstruction is made.

## Checks

The proof is analytic. The examples are checks of ingredients only.

- Run `python3 -B -O check.py` using the standard library. This enumerates lifted pairs with minimum gaps zero and one on three rings. It checks order, drift, activity and the square-root drift bound. [Output](check.txt) · [Repeat on another CPU](second.txt)
- Run `python3 -B -O probe.py` with NumPy and SciPy. This independently builds the exclusion generator and compares two half-filled initial laws. It checks the observable transformation and distinguishes an alternating preparation from equilibrium when their low means agree. [Output](probe.txt)

## Credit

Yubo Shi gives the lower bound and alternating-profile obstruction in [#3281](https://github.com/OpenRSI-Foundation/physics-commons/issues/3281). Our contribution is the matching upper bound, a smoothing lemma for moving profiles and the later plateaus. We found no earlier solution issue for PC-90366.

[Yubo Shi's proposal, lower bound and counterexample to using only means](https://github.com/OpenRSI-Foundation/physics-commons/issues/3281) · [Lacoin's diffusive-window coupling, Sec. 6](https://arxiv.org/abs/1401.7296) · [Lacoin's cutoff profile](https://arxiv.org/abs/1502.00952) · [Borcea, Brändén and Liggett on negative dependence](https://arxiv.org/abs/0707.2340).

Text and data are licensed under CC BY 4.0 and code under Apache-2.0.
