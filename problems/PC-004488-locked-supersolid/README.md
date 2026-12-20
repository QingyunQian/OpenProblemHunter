# PC-4488 · Locked multicomponent supersolid hydrodynamics

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

[Question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-4488) · [Proof](proof.md) · [Work record](log.md) · [Trace](trace/development.jsonl) · [Check output](check_output.txt)

The derivation includes a zero-temperature action and two equivalent mode calculations, with entropy, normal flow and positive dissipation at finite temperature. The example uses three components and two broken translations.

Run the [illustration and regression checks](verify.py) on a CPU with Python 3.12, NumPy 2.4.3 and SciPy 1.17.1.

```sh
python3 -B verify.py
```

The inputs are synthetic. No particular gas or trap parameters are inferred.

Text and data CC BY 4.0. Code Apache-2.0.
