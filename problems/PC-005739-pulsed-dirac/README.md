# PC-5739 · Pair spectra for localized electromagnetic pulses

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

[Question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5739) · [Proof](proof.md) · [Work record](log.md) · [Trace](trace/development.jsonl) · [Check output](check_output.txt)

[Continuum bound calculations](bounds.py) · [Bound output](bounds.txt) · [Dirac and Taylor evolutions](verify.py)

Use Python 3.12, NumPy 2.4.3 and SciPy 1.17.1. On a CPU run

```sh
python3 -B bounds.py
python3 -B verify.py
```

The proof is for a continuum with prescribed sources allowed. The finite Fourier calculation tests the time evolution on a common momentum box and a homogeneous normalization limit. It is not used as an approximation to the continuum yield.

Text and data CC BY 4.0. Code Apache-2.0.
