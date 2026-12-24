# [PC-3408 · Sharp cutoff order for diffusive QND number monitoring with population-dependent phase feedback](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3408)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

**partial result.** Partial result for phase-covariant dynamics only. With photon loss, diffusive QND number monitoring and a number Hamiltonian controlled by the filter populations, the time-uniform worst-case trace-cost Wasserstein truncation error is of sharp order $`N^{-r/2}`$ on a positive r-th moment ball. Feedback changes phases alone. Vacuum stability comes entirely from open-loop loss.

Number rotations commute with the instrument and feedback in this special case. The result does not cover noncommuting measurements or feedback, including quadrature homodyne detection with linear feedback.

[Proof](proof.md) · [Work log](log.md) · [Research records](trace/activity.jsonl)

Reproduce the supplementary check with `python3 -IB check.py` (Python 3.10+, standard library). Compare [output](output.txt). There is no official checking program.

## Sources

Continuous-variable feedback and truncation problem https://arxiv.org/abs/2609.06111

Text and data CC BY 4.0. Code Apache-2.0.
