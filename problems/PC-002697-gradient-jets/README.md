# PC-2697 · How many derivatives determine warm-start gradient variance?

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

[Question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2697) · [Proof](proof.md) · [Work record and sources](log.md) · [Trace](trace/development.jsonl) · [Check output](check_output.txt)

For bounded weighted initialization radius, a centered quadratic form in derivatives at the starting point detects inverse-polynomial gradient variance. The worst-case derivative order is sharp. Explicit particle-number-preserving examples show when a compact determinant helps, when a broad patch fails, and when even a shrinking patch fails.

On a remote CPU with Python 3 and assertions enabled run

~~~sh
python3 -B verify.py
~~~

The checks compare logical statevector energies against the two analytic products. The second test uses rational Taylor coefficients and rational moments for four angles, comparing standard deviations to the closed trigonometric formulas. In that test the grouped angles have one occurrence per logical rotation. All general statements are analytic.

Text and data CC BY 4.0. Original code Apache-2.0.
