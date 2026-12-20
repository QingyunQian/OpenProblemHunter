# PC-15143 · A disordered harmonic particle model with a dark affine tail

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

[Question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-15143) · [Proof](proof.md) · [Work record](log.md) · [Trace](trace/development.jsonl) · [Check output](check_output.txt)

The result is a counterexample to the stated dichotomy for the model class in the question. It uses a deliberately tuned amorphous network with local many-body forces. The analytic result is uniform in sample size. The finite numerical patch tests the operator construction and the angular transform.

Run [verify.py](verify.py) with Python 3.12, NumPy and SciPy on a CPU. The command is `OPENBLAS_NUM_THREADS=1 python3 -Bu verify.py`. No input files are needed.

Text and data CC BY 4.0. Code Apache-2.0.
