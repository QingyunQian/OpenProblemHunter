# Research log for PC-5410

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Timestamped research record](trace/session.md) · [Proof](submission/solution.md)

The proof separates convergence in total variation from entropy convergence. The simultaneous tails of the four marginal surprisals quantify this difference. The last application of the known score inequality estimates the total entropy on those tails.

## Verification

All five zero limits follow directly from the pair and triple coordinates. Conditional Pinsker is averaged before summing over a fixed finite set of labels. In the localization identity the joint divergence enters with a minus sign. Splitting into four minimizing subevents adds at most four vanishing binary-entropy errors. The product-law tail estimate concerns A and B alone. Integration to infinity is used only for exact independence. The score bound is applied to the conditional law itself, with entropy measured in nats.

## Scope

These are restrictions on raw entropy-vector approximations. They allow unbounded alphabets and leave existence for 0 < t ≤ 19/31 open. The stronger joint entropy estimate below uses Chang’s bound.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-005410/)

[Matúš and Csirmaz](https://arxiv.org/abs/1310.5957) for the segment. [Kaced and Romashchenko](https://arxiv.org/abs/1207.5742) for the distinction between entropic and almost-entropic conditional inequalities. [Chang, Theorem 2](https://arxiv.org/abs/2610.05168) for the score inequality used in the last step.

## Prior work on this problem

[Issue #10860](https://github.com/OpenRSI-Foundation/physics-commons/issues/10860) concerns the description of a previous bound. The known score inequality excludes t > 19/31. The result here concerns the distribution of the entropy on sequences inside the remaining interval.
