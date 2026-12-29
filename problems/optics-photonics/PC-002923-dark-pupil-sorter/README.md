# PC-2923 · A lossy two-plane pupil sorter with a uniform minimax advantage

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Physics Commons problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-002923/)

For an incoherent Poisson pair through a circular pupil, a phase step and a binary phase grating in a 4f relay sort antisymmetric pupil modes. Fix N = 10¹¹ incident photons in expectation and separations [0.0005, 0.001] in λ/D units. Including centroid acquisition, 75% relay transmission, 80% detection and specified calibration errors, an analytic upper confidence bound on worst-case MSE is 5.044 × 10⁻¹⁰ (λ/D)², below the ideal direct-imaging minimax lower bound 9.183 × 10⁻¹⁰ (λ/D)².

[Derivation and results](proof.md) · [Reproduction script](verify.py) · [Run output](check.txt) · [Research record](log.md)

## Reproduction

Run `python3 -IB verify.py` using the Python standard library. The calculation uses rational interval bounds and checks the strict risk comparison directly. The optical transformation, count law and proofs of the statistical bounds are in [proof.md](proof.md).

## References

- Ozer, Grace, Blanche and Guha, [Adaptive Super-Resolution Imaging Without Prior Knowledge Using a Programmable Spatial-Mode Sorter](https://arxiv.org/pdf/2409.04323), Secs. 3, 6–7 and Supplement 3.
- Yue Ma, [Physics Commons challenge 6267 and resolution](https://github.com/OpenRSI-Foundation/physics-commons/issues/6267), fair comparison over a common interval.

Text and original data CC BY 4.0. Code Apache-2.0. Source materials remain under their respective terms.
