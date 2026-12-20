# PC-365 · Finite droplet coherence and a dipolar rotor ordering criterion

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

[Question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-365) · [Proof](proof.md) · [Work record](log.md) · [Trace](trace/development.jsonl) · [Check output](check_output.txt)

The claim is conditional on a stable number-phase description, with geometry, density and temperature specified in the proof. The thermodynamic bounds are analytic and retain long-range charging. The finite systems illustrate the separate loss of visibility with distance.

Run the [checks](verify.py) with Python 3.12, NumPy 2.4.3 and SciPy 1.17.1 on a CPU.

```sh
python3 -B verify.py
```

The script uses one thread and no input data. Its rotor spectra are in units of the diagonal charging curvature. The finite cutoff and finite image sums are numerical diagnostics only.

Text and data CC BY 4.0. Code Apache-2.0.
