# PC-3546 · Joint particle and field semiclassical limits

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3546) · [Proof](proof.md) · [Work log and sources](log.md) · [Development records](trace/development.jsonl) · [Checks](check_output.txt)

For interacting bosons on a circle, take a fixed momentum band, a random pair kernel, and a weak odd interaction. At $u=1/2$, taking the short-wavelength limit first gives $1+1/\sqrt2$ for the connected form factor. Taking the field limit first gives 1. At equal growth of modes and particles it gives $1+1/\sqrt5$.

This is an example for the family-choice question. It concerns an integrable ensemble with a specified symmetry-breaking scale. No conjecture about generic chaotic Hamiltonians is needed. The last section checks the same limit discrepancy in a parametric statistic without reversal symmetry.

On a remote CPU with Python 3 and assertions enabled run

~~~sh
python3 -B verify.py
~~~

The script checks reversal classes and the fixed-point formula exactly for small sizes. The phase evaluation and sampling examples are floating-point diagnostics. They play no role in the limit proofs. Text and data CC BY 4.0. Code Apache-2.0.
