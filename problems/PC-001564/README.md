# PC-1564 · Causal half-harmonic and integer spectra of a separable two-valley reversal pulse

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1564) · [Proof](proof.md) · [Work log](log.md) · [Research record](trace/README.md)

**Partial result.** Adding the two causal triangles restores the half-integer spectrum. On 68 such lines deformed integer coefficients reproduce the extrapolated direct amplitudes to about 10⁻⁶ in relative norm. The leading Gaussian hybrid has 0.165 amplitude error and 0.420 power error. At 38.5 the direct power is 9.06 × 10⁻⁶, versus 8.16 × 10⁻¹¹ at 38.

Partial result for a commensurate separable reversal pulse. The exact integer rectangle has a common excitation factor. Frequency-dependent valley selection in general crystals remains open.

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9713#issuecomment-8112306396) identified the missing odd multiples of the two-ramp fundamental and the frequency-independent excitation factor on integer lines.

## Reproduction

Run `OPENBLAS_NUM_THREADS=1 python3 -B verify.py` with NumPy. [Output](trace/check.txt) includes all intensities, the amplitude tolerance and the ablation errors.

## Sources

[Solid HHG tutorial](https://arxiv.org/abs/2111.08669), [prior complex saddle analysis](https://doi.org/10.1063/5.0292209).

[Revision in response to review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9713#issuecomment-8112306396) · [Revised argument](proof.md)
