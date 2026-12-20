# PC-3275 · Post-drive winding from a moving incoherent grating

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

[Question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3275) · [Proof](proof.md) · [Work record](log.md) · [Trace](trace/development.jsonl) · [Check output](check_output.txt)

The theory uses an annular gain band, local reservoir depletion and zero conservative photon interaction. Circulation is measured after replacing the rotating grating by a uniform maintenance pump.

Run the [checks](verify.py) with Python 3.12, NumPy 2.4.3 and SciPy 1.17.1 on a CPU.

```sh
python3 -Bu verify.py
```

Inputs are dimensionless. The stationary stability proof and the preparation argument do not require a continuum extrapolation of the numerical example.

Text and data CC BY 4.0. Code Apache-2.0.
