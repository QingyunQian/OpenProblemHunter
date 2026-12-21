# PC-2673 · Dual recycling, mirror birefringence and classical force noise

The [two-sided extension](proof.md#two-sided-coating-perturbation-at-fixed-substrate) includes a common coating drive in both reflection blocks and reciprocal transmission. The original spectra are the arm-side specialization. See [additional checks](both.txt).

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

[Question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2673) · [Proof](proof.md) · [Work record](log.md) · [Trace](trace/development.jsonl) · [Check output](check_output.txt)

[Main description and data](proof.md) · [Hidden-force drive](diagnostic.txt) · [Spectrum CSV](spectra.csv)

![Predicted responses for the synthetic example](spectra.png)

The example uses two spatial dimensions, both polarizations, six noisy maps and four moving test masses. No input data from an actual detector are assumed.

## Reproduction

On a compute server with Python 3.12, NumPy, SciPy and Matplotlib, run

```sh
export OPENBLAS_NUM_THREADS=4 OMP_NUM_THREADS=4 MKL_NUM_THREADS=4
python3 -B spectrum.py
python3 -B diagnostic.py
```

The first command runs the checks in [verify.py](verify.py), regenerates the data and plot and prints the refinement study. The second solves independently for the force first and reports a phase-canceling drive. Output logs have extra shell-generated timestamps and interpreter version. CSV columns follow the definitions in the paper. The phase cross term is signed PSD in rad²/Hz. Gain is rad/m and feedback norm is dimensionless. Other response fields are amplitude spectra per square root Hz in rad, N, m or W according to column. Calibrated motion is phase divided by the differential free-displacement gain.

Text and data are CC BY 4.0. Code is Apache-2.0.
