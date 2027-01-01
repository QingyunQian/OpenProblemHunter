# Research log for PC-11260

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Timestamped research record](trace/session.md) · [Proof](submission/solution.md)

I used the printed Type II rows as an explicit sample and changed the shape comparison to an analytic profile over monotone tails, retaining the cadence ambiguity.

## Verification

Checked the 18 midpoints and half spacings, both overlap endpoints and the extremal uniform against the wol bracket. The bound with misses allows the first negative to be spurious.

## Scope

No calibrated significance or population classification is claimed. The table is not necessarily identical to the paper’s selected sample. I give a miss-probability bound and identify where follow-up would change this comparison.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-011260/)

- [Bruch et al., Table 5](https://arxiv.org/abs/2212.03313)
- [Follow-up context](https://arxiv.org/abs/2403.02382)

## Revision · 2027-01-01 06:10:52 UTC

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/17734#issuecomment-8273196223)

Derived the whole split-sensitivity interval and its maximizing distribution. Removed the inference of late concentration from the post-selected value.

A descriptive split-dependent likelihood calculation under ignorable observation times, without a calibrated test for a late population.
