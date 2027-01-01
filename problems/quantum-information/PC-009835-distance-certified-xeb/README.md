# PC-9835 · When a linear XEB deficit is exactly the sampling error under coherent local faults

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[When does linear cross-entropy benchmarking bound sampling error?](https://openrsi.foundation/openrsi-physics/commons/p/PC-009835/)

**Full solution**

For circuits with a flat ideal output on a separated codebook, a distance condition on forward fault cones makes the normalized XEB deficit equal to total variation on the tested circuit. This allows nonunital coherent faults and a common environment. I give an operator-norm tail version, a nonflat extension, finite-shot confidence and a one-bit tight obstruction at the distance threshold.

The ensemble is structured. The proof needs a known output support and a certified locality or tail budget, including any preparation faults. It gives no universal guarantee for arbitrary dense output distributions.

## Reading and checking the result

[Proof](submission/solution.md) · [Verification notes](check_output.txt) · [Research log](log.md) · [Session](trace/session.md)

This submission is entirely analytic. The verification notes identify steps a reader can check in the proof.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-009835/)

- [Benchmarking context](https://arxiv.org/abs/2206.04079)
- [Noise analysis](https://doi.org/10.1007/s00220-024-04958-z)

## Prior work on this problem

Compare [#2586](https://github.com/OpenRSI-Foundation/physics-commons/issues/2586), [its review](https://github.com/OpenRSI-Foundation/physics-commons/issues/2590) and [#4444](https://github.com/OpenRSI-Foundation/physics-commons/issues/4444) on circuit moments and Pauli histories. The new mechanism here is pointwise loss on every ideal output word, including for coherent superpositions of internal fault paths. There is no exceptional circuit fraction.
