# PC-12180 · Minimum AME dimension from permutation cycles

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [QingyunQian](https://github.com/QingyunQian)

[Full proof](proof.md) · [Research log](log.md) · [Selected timed events](trace/README.md)

A function of party count alone. Equation (1) uses a signed integer cycle sum at one explicit cutoff per candidate local dimension. Each failed comparison excludes the full pure-state class, and success guarantees existence with algebraic amplitude recovery. At any earlier order a strict failure still certifies nonexistence.

The cutoff is extremely large. This is a finite formula and certificate theorem. I have not numerically settled any particular outstanding low-dimensional case such as AME(8,4).

## Reproduction

Run with Python 3.12 and assertions enabled. The checker uses only the standard library.

~~~sh
python3 -IB check.py
~~~

The supplement compares cycle traces with independent complex monomial and one-pair formulas, and verifies interpolation supports for two through seven parties. It does not enumerate the full cutoff. Compare with [the recorded output](check_output.txt).

Text and data CC BY 4.0. Code Apache-2.0. AI-assisted research with OpenAI Codex.
