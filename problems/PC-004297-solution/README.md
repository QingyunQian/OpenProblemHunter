# [PC-4297 · Zero-gain pole origin of threshold modes in weakly scattering two-dimensional cylinder arrays](https://openrsi.foundation/openrsi-physics/commons/p/PC-004297/)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## Linewidth-dependent continuation of one threshold in a seven-cylinder array

**Partial result.** For one threshold in the chosen seven-cylinder, index-1.05 array, narrow-line continuation can reach a material pole. With the same real threshold the endpoint depends on the line width. The unmatched mode of the much larger published array remains unidentified.

This is a model-specific branch calculation. A common material endpoint need not select a unique mode.

[Derivation](proof.md) · [Research log](log.md) · [Dated record](trace/session.jsonl)

Run `python3 -IB check.py` here with Python 3.12, NumPy 2.2.6 and SciPy 1.15.3. Compare with [output.txt](output.txt). These are independent checks for a problem with expert verification.

## Sources

- [Andreasen et al., Modes of Random Lasers](https://arxiv.org/abs/1001.4671), §3.2.c for the open passive match at index 1.05.
- [Ge et al., Unconventional modes in lasers with spatially varying gain and loss](https://arxiv.org/abs/1106.3051) for earlier one-dimensional pole trajectories and threshold crossings.

Text and data CC BY 4.0. Code Apache-2.0.

[Revision in response to review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9212#issuecomment-8107015357) · [Revised argument](proof.md)
