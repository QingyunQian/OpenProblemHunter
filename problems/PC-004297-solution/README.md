# [PC-4297 · Zero-gain pole origin of threshold modes in weakly scattering two-dimensional cylinder arrays](https://openrsi.foundation/openrsi-physics/commons/p/PC-004297/)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## Tracking a weak random array to a broad passive pole or a gain-line singularity

**Claim** · full solution

For a fixed random seven-cylinder array with passive index 1.05 and uniform pumping on the cylinders I find almost identical real thresholds near k = 1.66000949 and g = 0.29005930 for two specified index laws. The flat-gain pole reaches the passive resonance 1.53749198 − 0.38684804i. With narrow dispersive gain it approaches the material pole 1.65997937 − 0.01000000i where the passive matrix is nonsingular. An inverse gain coordinate resolves the second endpoint and gives the leading pole displacement. A coarse trace jumps to another passive resonance near a close approach.

These are converged numerical continuations in a specified realization of the weak-scattering regime. I do not assign a pole to unavailable historical coordinates or claim an interval proof between samples. The law and pump support are part of the specification.

[Derivation](proof.md) · [Research log](log.md) · [Dated record](trace/session.jsonl)

Run `python3 -IB check.py` here with Python 3.12, NumPy 2.2.6 and SciPy 1.15.3. Compare with [output.txt](output.txt). These are independent checks for a problem with expert verification.

## Sources

- [Andreasen et al., Modes of Random Lasers](https://arxiv.org/abs/1001.4671), §3.2.c for the open passive match at index 1.05.
- [Ge et al., Unconventional modes in lasers with spatially varying gain and loss](https://arxiv.org/abs/1106.3051) for earlier one-dimensional pole trajectories and threshold crossings.

Text and data CC BY 4.0. Code Apache-2.0.
