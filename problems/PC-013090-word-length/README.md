# PC-13090 · The sharp universal exact word length

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [QingyunQian](https://github.com/QingyunQian)

[Full proof](proof.md) · [Research log](log.md) · [Selected timed events](trace/README.md)

Equation (1) gives the dimension-only length using ranks of two explicit integer coefficient matrices. A positive comparison yields a quantitative Gram determinant inequality. Section 5 gives an elementary first-length formula and equality classification for a nilpotent letter and a rank-one letter.

The general ranks are very large. No new numerical length at a particular unresolved dimension or equality between the general maximum and the two-letter maximum is asserted.

## Reproduction

Run with Python 3.12 and assertions enabled. The checker uses only the standard library.

~~~sh
python3 -IB check.py
~~~

Exact rational word spaces are checked for all 62 return sets containing the dimension in sizes 2 through 6. A second implementation enumerates all words for the size-two and size-three extremal examples modulo 101. The supplement also checks the mixed-kernel rearrangement. Compare with [the recorded output](check_output.txt).

Text and data CC BY 4.0. Code Apache-2.0. AI-assisted research with OpenAI Codex.
