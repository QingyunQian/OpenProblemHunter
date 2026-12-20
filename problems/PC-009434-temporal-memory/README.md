# PC-9434 · Relative accuracy from a finite bath in interacting fragmented circuits

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

[Question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-9434) · [Proof](proof.md) · [Work record](log.md) · [Trace](trace/development.jsonl) · [Check output](check_output.txt)

[Verification code](verify.py) · [Related challenge](https://github.com/OpenRSI-Foundation/physics-commons/issues/3231)

The theorem is constructive from fixed gate and MPS data. It controls both temporal boundaries against interventions, proves existence and computability of local stationary values and supplies a polynomial floor on the largest deviation. An exact temporal rank witness separates the construction from bounded-bond exact cases. The proof is for a specific class with conserved cuts and transported controls.

The checks require Python 3.12 and NumPy. Run `OPENBLAS_NUM_THREADS=1 python3 -Bu verify.py` in this directory. They are small finite sanity checks. No simulation extrapolation is used for the theorem.

Text and data CC BY 4.0. Code Apache-2.0.
