# PC-2766 · Charge relaxation versus frozen charge in a weak-field chiral plasma

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Nonlinear chiral magnetic evolution with charge damping in the radiation era](https://openrsi.foundation/openrsi-physics/commons/p/PC-002766/)

**Partial result**

At second order in amplitude, retaining longitudinal inertia gives a resonant generated-power peak larger by a factor asymptotic to 1/(e²g⁶) than Gauss-consistent Ohmic relaxation, but both give the same leading late generated field and transfer delay. The smaller peak ratio g²/e² and the g⁴ suppression of the late amplitude apply only against a frozen-charge driver. Strict quasineutrality deletes this drive.

Order-ε² charge-driven field (order-ε⁴ power) and integral scale in an explicitly specified weak-field closure. No unstable chiral mode, nonlinear saturation by feedback or developed turbulent inverse cascade is resolved.

## Reading and checking the result

[Proof](submission/solution.md) · [Verification notes](check_output.txt) · [Research log](log.md) · [Session](trace/session.md)

The proof is analytic. The verification notes include a supplementary [independent check](transient.cpp).

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-002766/)

- [PC-002766 in official shard 138](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/f4af2f6d799d487756b2f1cd2a4ead4eb0a35c97/data/commons/p/138.json) and [earlier archive #6550](https://github.com/OpenRSI-Foundation/physics-commons/issues/6550).
- [Charge-flow magnetic growth](https://arxiv.org/pdf/2607.22815) and [relativistic chiral MHD](https://arxiv.org/pdf/2607.22816) for the motivation and role of the longitudinal response. Equations (1) specify the closure used here.

## Prior work on this problem

[#6550](https://github.com/OpenRSI-Foundation/physics-commons/issues/6550) reports archived records. This benchmark separates transient resonance, charge decay and the slow magnetic field with explicitly different longitudinal closures.
