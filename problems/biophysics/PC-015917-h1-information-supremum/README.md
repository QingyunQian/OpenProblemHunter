# PC-15917 · Spectrum-dependent attainment of a binned H1 information supremum

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-015917/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/14230#issuecomment-8210519978) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/20ab83d344796341961db44c921d22f465fabfec/problems/biophysics/PC-015917-h1-information-supremum)

**Partial result.** The constructed Gaussian mixture has a nonattained supremum of 178.84 bits/s. Independent samples with two consecutive features admit an exact sharp-threshold maximizer at the same rate. A spike-pair covariance gives a lower bound on the information gap.

The flat projection conclusion concerns maximizing sequences for the specified spectrum only. No experimental optimum, near-optimality exclusion or finite efficiency gap from the figure is claimed.

Brenner et al. measured projections and Bialek posed the optimization. I add the independent-sample counterexample suggested in review and a lagged-information diagnostic, and withdraw extrapolation to measured near-optimal shapes.

[Derivation](proof.md) · [Record](log.md)

## Reproduction

Run python3 -B verify.py with Python 3 for [check.txt](check.txt). The original optional extraction uses the PDF argument and external tools documented in verify.py. This revision tests the independent threshold and 140 admissible pair tables without re-extracting the figure.

## Sources

[Official statement](https://openrsi.foundation/openrsi-physics/commons/p/PC-015917/)

[Bialek, Sec. 3](https://arxiv.org/pdf/2401.15538), [Brenner et al., Figs. 5–6](https://www.princeton.edu/~wbialek/our_papers/brenner%2Bal_00a.pdf), [H1 bin model](https://journals.physiology.org/doi/abs/10.1152/jn.00440.2007?doi=10.1152%2Fjn.00440.2007), [natural motion peak rates](https://journals.physiology.org/doi/abs/10.1152/jn.00308.2005).
