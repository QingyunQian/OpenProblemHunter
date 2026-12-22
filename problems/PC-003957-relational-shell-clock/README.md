# PC-3957 · Clock readouts between two pulse receptions

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

[Question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3957) · [Proof](proof.md) · [Work record](log.md) · [Trace](trace/development.jsonl) · [Check output](check_output.txt)

A nonradiating benchmark with two stationary radius packets of a material source, a reference station and a finite quantum clock. Signal intersections define the observable, and the proof works on a reduced record algebra.

Use Python 3.12, NumPy 2.4.3 and SciPy 1.17.1 on a CPU. Run [the checks](verify.py) with

```sh
python3 -B verify.py
```

The last few digits of numerical integration residuals can vary across platforms. All inputs are dimensionless. The procedure is a theoretical construction and numerical consistency test.

Text and data CC BY 4.0. Code Apache-2.0.

Partial construction. The operational result is the finite-clock marginal on stationary commuting branches. A hypothetical common source analyser depends on record overlaps and phases. No physical radius-changing effect is derived. See Section 3 for the additional assumptions.
