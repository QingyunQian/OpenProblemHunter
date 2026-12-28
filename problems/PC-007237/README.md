# PC-7237 · Phenomenological neutral entropy excess in a silicon mass estimator

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-7237) · [Proof](proof.md) · [Work log](log.md) · [Research record](trace/README.md)

**Partial result.** A fitted neutral entropy term can enhance an entropy-derived mass estimator without comparable broad band flattening. The model does not establish a separation of the two measured masses.

No independent microscopic origin or simultaneous finite-field fit is established.

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9991#issuecomment-8116335227) reports the finite-field estimate and off-peak comparison against [the oscillation regime](https://arxiv.org/abs/cond-mat/0105081) and the cited entropy data.

## Reproduction

Run `python3 verify.py` with NumPy and SciPy. [Densities, entropies, inversions and control](trace/check.txt).

## Sources

[Two-dimensional electron systems, Sec. 8.4 and Fig. 47](https://arxiv.org/abs/2611.08677). [Primary measurement](https://arxiv.org/abs/1511.05419).

[Revision in response to review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9991#issuecomment-8116335227) · [Revised argument](proof.md)
