# PC-9834 · Schedule-conditional TV laws and a fluctuation theorem at the noisy cutoff

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

[Question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-9834) · [Proof](proof.md) · [Work record](log.md) · [Trace](trace/development.jsonl) · [Check output](check_output.txt)

[Finite-size illustration](illustration.txt) · [Kernel and twirl checks](verify.py) · [Simulation](illustrate.py) · [Schedule clarification](https://github.com/OpenRSI-Foundation/physics-commons/issues/3232)

Section 1 of the proof gives a deterministic distributional approximation for any schedule and any one-site channel with uniform error control. Its replica count can be very large. Sections 2–6 give more explicit asymptotics for independent pair blocks, including a CLT for circuit-to-circuit fluctuations. No universality of the pair formula for other schedules is assumed.

Reproduce on a CPU with Python 3.12, NumPy 2.4.3 and SciPy 1.17.1.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python3 -Bu verify.py
python3 -Bu illustrate.py
```

Text and data CC BY 4.0. Code Apache-2.0.
