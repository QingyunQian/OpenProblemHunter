# PC-6524 · Ordered-photon overlap and flux bounds give opposite high-loading limits for a Raman cascade

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Nonlinear counting-error scaling of cascaded chiral-emitter photon detectors](https://openrsi.foundation/openrsi-physics/#commons/p/PC-6524)

**Partial result**. Two rigorous simultaneous limits for overlapping Gaussian Fock pulses and a correlated family at fixed loading. The central regime of fixed bandwidth times lifetime remains open.

Write $`W=\delta\gamma_g`$ with intensity standard deviation $`\delta`$. At nonzero fixed loading, relative mean undercount tends to zero for $`W\gg N^3`$, and tends to one for $`W\ll1/N`$. The uniform splitter tends to a strictly intermediate value. I also give a finite-input test using one-coordinate translation moduli of the ordered wavefunction.

The two sufficient regimes do not locate a sharp crossover. The assumptions are unidirectional Markov propagation, equal constant rates, no parasitic loss, distinct extraction channels, no Raman reinjection, and integration through complete ringdown. The asymptotic statements allow pulse width or rate to scale with size.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
