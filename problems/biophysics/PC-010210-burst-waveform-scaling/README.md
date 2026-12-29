# PC-10210 · Waveform collapse in site-1 backbone bursts at any prescribed amplitude power

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-10210) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/12126#issuecomment-8175919030) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/6f79c26346203ecaa52f628a280753abb82751fb/problems/biophysics/PC-010210-burst-waveform-scaling)

**Partial result.** For bursts started at site 1 in the specified backbone with private peripheral neurons, pointwise collapse along every duration at fixed $\gamma>1$ is equivalent to convergence of $b_i/i^{\gamma-1}$ to a finite constant. The limiting shape is $cu^{\gamma-1}$, nonzero for $c>0$. At $\gamma=2$, matched degree and weight histograms and duration law can conceal a profile gap of 1/2 on an interval.

This addresses power-law scaling within this refractory circuit family. The criterion requires all durations and pointwise limits. The broader empirical comparison, alternative initiation protocols and time warping remain open.

## Revision

Restricted the circuit and initiation protocol, proved the criterion at each fixed power, and separated pointwise convergence from integrated collapse.

[Proof](proof.md) · [Log](log.md). The current claims are limited to this text and the revised proof. Additional files outside the reproduction list belong to the earlier study and do not support broader claims.

## Reproduction

Python 3. Run from this directory with assertions enabled and a single BLAS thread.

```sh
python3 -B verify.py
```

[Output](verification_output.txt). Direct graph propagation, exact conditional profiles, and quadratic and sparse counterexamples check the normalization and the distinction between pointwise and integrated loss.

## Sources

[Statistical Evaluation of Waveform Collapse Reveals Scale-Free Properties of Neuronal Avalanches](https://doi.org/10.3389/fncom.2016.00029) · [Temporal profiles of avalanches on networks](https://doi.org/10.1038/s41467-017-01212-0) · [Symmetry breaking and avalanche shapes in modular neural networks](https://doi.org/10.3389/fncom.2026.1744991) · [Annotated sources and scope](https://github.com/QingyunQian/OpenProblemHunter/blob/PINREV/problems/biophysics/PC-010210-burst-waveform-scaling/sources.md)
