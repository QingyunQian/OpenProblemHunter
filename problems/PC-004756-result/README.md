# PC-4756 · Rotating-wave correlation erasure and a full bilinear covariance test for a bright mode

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Nonequilibrium polarization fluctuations and response in a collectively coupled molecular cavity](https://openrsi.foundation/openrsi-physics/#commons/p/PC-4756)

**Partial result**. Partial result for linear vibrational modes. The model excludes glassy aging at the outset. It does not test the microscopic correlated-molecule mechanism.

In the rotating-wave model alone the 300 K time-zero deficit is about $`5.8\times10^{-7}`$ of vacuum variance. Retaining counter-rotating terms gives about $`1.31\times10^{-4}`$ without the dipole self-energy, including a nonzero zero-temperature contribution. A particular self-energy reverses the sign. The order-one rotating-wave excess from photon displacement is proportional to the injected noise $`P`$ (set to one), so it supplies no evidence for sufficient equilibrium correlations.

An effective vibrational model at low excitation per molecule. It tests sufficiency for a reproducible deviation, not the presence of an electronic glass. The illustrative linewidth is a sensitivity choice. The erasure also removes molecule–photon covariance, whose later contribution is separated explicitly.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
