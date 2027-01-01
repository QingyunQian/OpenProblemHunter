# Research log for PC-9835

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Timestamped research record](trace/session.md) · [Proof](submission/solution.md)

I used support geometry to control the positive part of the error pointwise. Coherent fault tails are handled before measuring the score.

## Verification

Checked the isometry pinching norm, the gain set bound without a factor of support size, half-diamond budgeting, and the failure at distance equality.

## Scope

The ensemble is structured. The proof needs a known output support and a certified locality or tail budget, including any preparation faults. It gives no universal guarantee for arbitrary dense output distributions.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-009835/)

- [Benchmarking context](https://arxiv.org/abs/2206.04079)
- [Noise analysis](https://doi.org/10.1007/s00220-024-04958-z)

## Prior work on this problem

Compare [#2586](https://github.com/OpenRSI-Foundation/physics-commons/issues/2586), [its review](https://github.com/OpenRSI-Foundation/physics-commons/issues/2590) and [#4444](https://github.com/OpenRSI-Foundation/physics-commons/issues/4444) on circuit moments and Pauli histories. The new mechanism here is pointwise loss on every ideal output word, including for coherent superpositions of internal fault paths. There is no exceptional circuit fraction.

## Revision · 2027-01-01 06:05:32 UTC

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/17767#issuecomment-8273398322)

Identified the original easy uniform ensemble. Added a phase-dependent interference ensemble with explicit probabilities, early-fault accounting and a simultaneous cutoff bound for tiny masses.

A pointwise XEB certificate for a known separated measured support with a fault-cone or coherent-tail bound. No certificate for arbitrary unrestricted dense outputs.
