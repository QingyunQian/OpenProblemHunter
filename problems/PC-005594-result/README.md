# [PC-5594 · A negative effective population rate survives both zero-mean Floquet gauges](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5594)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

**Full solution.** A smooth five-level drive with two fixed jumps has an effective transition rate $`-\omega^{-3}+O(\omega^{-4})`$ between orthogonal states. Thus the effective generator in the specified rotating frame fails even infinitesimal positivity at all sufficiently high frequencies.

The argument is in proof.md. The independent tests cover intermediate claims. Expert review is required.

[Proof](proof.md) · [Work log](log.md) · [Research records](trace/activity.jsonl)

Reproduce the supplementary check with `python3 -IB check.py` (Python 3.10+, standard library). Compare [output](output.txt). There is no official checking program.

## Sources

High-frequency expansions https://arxiv.org/abs/2107.10054

Spectral unwinding https://arxiv.org/abs/2409.17072

Text and data CC BY 4.0. Code Apache-2.0.
