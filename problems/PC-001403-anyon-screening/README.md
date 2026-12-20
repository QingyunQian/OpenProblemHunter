# PC-1403 · A logical lifetime bound for a screened oscillator slab

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

[Question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1403) · [Proof](proof.md) · [Work record](log.md) · [Trace](trace/development.jsonl) · [Check output](check_output.txt)

The [proof](proof.md) distinguishes bounded local oscillator perturbations from small changes to the coefficients of unbounded terms. It gives an activation crossover and logical relaxation bounds in a specified reversible error model, together with a clean-initialization guarantee. It assumes rapid equilibration of the oscillator field. No hardware-specific bath law is inferred.

Run `python3 -B verify.py` with NumPy and SciPy. The [checks](verify.py) compare sparse resolvent solves with the sheet response and diagonal sums, then diagonalize the logical character sector on a three-by-three torus. The asymptotic result is analytic.

Text and data under CC BY 4.0. Code under Apache-2.0.
