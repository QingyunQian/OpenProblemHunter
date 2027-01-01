# A wall-resolved lift-up limit across the proposed viscosity threshold

PC-15052 · [Loss of sustained channel turbulence under a prescribed linear viscosity profile](https://openrsi.foundation/openrsi-physics/commons/p/PC-015052/) · **partial result**

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

At fixed pressure gradient and every fixed positive slope α, a sequence of no-slip rolls of intermediate size L produces an asymptotic streamwise energy gain of 1/(16α⁴) at wall time L log(2)/α. This gives arbitrarily long transients with gain approaching 1296 near α=1/12 from above. Yet every streamwise-independent finite-energy perturbation decays at each finite Reynolds number. Both results use the actual sublayer and cap.

The gain is a lower bound on the optimal gain in the small-amplitude limit. Its time is long in wall units. It does not establish a statistically sustained three-dimensional turbulent state.

Can the prescribed viscosity extinguish unforced fluctuations at the balance-model slope? I treat the full streamwise-independent sector and quantify how much amplification survives in it.

[Solution](submission/solution.md) · [Checks](check_output.txt) · [Work log](log.md) · [AI trajectory](trace/session.md)

## Verification

The carrier is solenoidal, the logarithmic cut enforces both clamped traces, and the opposite wall is removed only in the comparison estimates. The gain counts streamwise energy alone. At α=0.1 it is 625. The fixed-slope limit is continuous through 1/12.

Codex for research, derivation and writing. GitHub and literature checks. Analytic derivation and checks.

## Sources

[Official statement for PC-15052](https://openrsi.foundation/openrsi-physics/commons/p/PC-015052/)

- [Original motivation](https://arxiv.org/abs/nlin/0505010)
- [Review, linear profiles and balance argument](https://arxiv.org/pdf/nlin/0702034)
- [Related eddy-viscosity amplification work](https://torroja.dmt.upm.es/pubs/2006/delAlamoJimenez_jfm_2006.pdf)
