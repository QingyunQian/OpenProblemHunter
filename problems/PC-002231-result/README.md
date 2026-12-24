# PC-2231 · Three conserved expectations reconstruct both split-gas correlations in a two-rapidity benchmark

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Few-parameter statistical ensemble for stationary states of small isolated quantum systems with nonlocal symmetries](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2231)

**Full solution**. Develop and test a few-parameter stationary ensemble on a specified coherent-splitting family. The continuum calculation treats two particles with arbitrary complex mixing, with a separate symmetry-family extension to larger N.

Two population measurements and one nonlocal exchange observable give zero analytical error on both correlation functions in the benchmark. Discarding inversion coherences instead loses a strictly positive Fourier component. A uniform tail bound quantifies truncation.

This is a preparation-dependent benchmark, not a universal few-charge Gibbs ansatz. The larger-N extension requires a fixed seed response calibrated once per particle number. Two-body formulas need no fitted stationary data.

See [proof](proof.md) for the argument. Run `python3 -IB check.py` (Python 3.10+ standard library) and compare with [output](output.txt). The tests exercise finite instances or intermediate identities only. [Research record](log.md). Text and data CC BY 4.0, code Apache-2.0.
