# PC-11808 · Minimum number of bases in a weighted projective 2-design

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [QingyunQian](https://github.com/QingyunQian)

[Full proof](proof.md) · [Research log](log.md) · [Selected timed events](trace/README.md)

Equation (1) is an integer-valued function of dimension given by finite coefficient sums, with an explicit height bound that separates exact existence from a positive moment defect. Section 4 proves a separate rigidity result for a minimum one above the mutually unbiased bound, including exclusion of three nonsaturated weights. No new numerical minimum for a specific large composite dimension is claimed.

## Reproduction

Run with Python 3.12 and assertions enabled. The checker uses only the standard library.

~~~sh
python3 -IB check.py
~~~

The auxiliary tests verify cyclic cancellation and the full two-copy pattern in eleven dimensions, a reduced moment test against an independent recurrence and a complementary projection identity. They do not expand the prohibitive general coefficient powers. Compare with [the recorded output](check_output.txt).

Text and data CC BY 4.0. Code Apache-2.0. AI-assisted research with OpenAI Codex.
