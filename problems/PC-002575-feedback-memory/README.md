# PC-2575 · Causal quantum feedback with a weighted occupation cutoff

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

[Question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2575) · [Proof](proof.md) · [Work record](log.md) · [Trace](trace/development.jsonl) · [Check output](check_output.txt)

This solves alternative (a) for Gaussian colored fields with mean-square Hölder regularity and an independent plant detector. The finite instrument retains memory across the complete record. Sections 2–3 give the record-uniform error, memory dimension, posterior error in mean and a causal homodyne discretization. The estimate is uniform over controllers on the joint record-state output. A posterior conditioned on a rare record event can have larger error.

On a compute server with Python, NumPy and SciPy, run

```sh
python3 -B verify.py
python3 -B weighted.py
```

The first script tests a continuous count controller with a damped bosonic mode and a separate homodyne Kraus normalization check. The second implements the weighted occupation algorithm for a [feedback echo](weighted.txt) with an exact independent benchmark. The logs have shell timestamps and interpreter versions.

Text and data are CC BY 4.0. Code is Apache-2.0.
