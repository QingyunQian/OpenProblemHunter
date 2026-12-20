# PC-3088 · A local commutator criterion for diffusion

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

[Question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3088) · [Proof](proof.md) · [Work record](log.md) · [Trace](trace/development.jsonl) · [Check output](check_output.txt)

Read [the derivation](proof.md) for the theorem. Run `python3 -B moments.py` for [six exact recursion steps](moments.txt) and `python3 -B verify.py` for independent matrix and tridiagonal checks. Use Python 3.12 and NumPy 2.4. The finite examples illustrate the input data required by the criterion. They cannot settle its asymptotic hypothesis for a particular chain.

Text and data under CC BY 4.0. Code under Apache-2.0.
