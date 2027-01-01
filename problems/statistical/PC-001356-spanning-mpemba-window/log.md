# Research log for PC-1356

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Timestamped research record](trace/session.md) · [Proof](submission/solution.md)

I replaced a volume criterion by a connected crossing and used upper and lower couplings to deal with reversals at positive bath temperature.

## Verification

Verified the field convention and free-edge bounds, the refresh-clock independence, the use of the last guaranteed redraw versus the ever-attempted set, and both path counts.

## Scope

The indicator is the first connected crossing of the new phase. The construction uses finite, deliberately separated energy and time scales. It makes no claim of an ordering for all choices of temperature or kinetics.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-001356/)

- [Overview of anomalous thermal relaxation](https://arxiv.org/abs/2502.01758)

## Prior work on this problem

[#2749](https://github.com/OpenRSI-Foundation/physics-commons/issues/2749) and [#13743](https://github.com/OpenRSI-Foundation/physics-commons/issues/13743) study conversion fractions. I study connectivity, which depends on whole lattice paths. The bounds are for first passage with recrossings allowed, at positive final temperature, and give a rate-swap reversal with identical Gibbs measures.
