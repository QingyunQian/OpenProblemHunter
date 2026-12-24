# PC-3096 · Uniform probability-law bounds for photon counting windows and a sideband obstruction

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Operator-level validity bounds for the narrow-bandwidth negative-frequency approximation in quantum optics](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3096)

**Full solution**. Compare integrated intensities as observables, allowing virtual excursions outside the incident band and all photon sectors through m.

I give a bounded-Lipschitz estimate in terms of bandwidth and two Fourier norms, a separate short-window estimate, and a one-photon obstruction for rapid shutter modulation. A Gaussian window has an explicit specialization.

One traveling channel with delta-normalized frequency modes and electric-field amplitude proportional to the square root of frequency. The bounds are sufficient, with no optimality claim for the exponents. A separate prescription covers polynomially growing weights.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
