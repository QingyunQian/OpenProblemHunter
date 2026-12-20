# PC-2265 · Boundary flux memory in hard-cutoff SU(2)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

[Question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2265) · [Proof](proof.md) · [Work record](log.md) · [Trace](trace/development.jsonl) · [Check output](check_output.txt)

The proof constructs exact invariant strip subspaces in the usual representation truncation, including an energy-shell embedding. It addresses the largest preparation dependence allowed at fixed energy and global center flux.

Run [the exact checks](verify.py) with Python 3.12 and SymPy 1.14.0.

```sh
python3 -B verify.py
```

The fully frozen small tori test the local blocking geometry. The large-volume proof uses just two saturated columns and keeps an extensive dynamical exterior.

Text and data CC BY 4.0. Code Apache-2.0.
