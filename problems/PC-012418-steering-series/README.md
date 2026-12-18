# PC-12418 · A state-only criterion for arbitrary POVM steering

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [QingyunQian](https://github.com/QingyunQian)

[Full proof](proof.md) · [Research log](log.md) · [Selected timed events](trace/README.md)

An absolutely converging series and a countable list of polynomial signs characterize exactly the single-copy unsteerable states in every pair of finite dimensions. The coefficients are computed by finite polynomial operations. Section 4 gives uniform errors and turns a violation into a finite steering witness. Section 5 bounds the setting count and calibrates a maximally entangled qubit pair.

This addresses the analytical alternative. Equality of a computable real need not be decidable from approximations, so no general terminating boundary algorithm is claimed.

## Reproduction

Run with Python 3.12 and assertions enabled. The checker uses only the standard library.

~~~sh
python3 -IB check.py
~~~

Finite checks cover Bernstein inequalities, a toy two-angle update by two independent integration methods, and the guaranteed Bell sign level from the error theorem. The huge general polynomials are not expanded. Compare with [the recorded output](check_output.txt).

Text and data CC BY 4.0. Code Apache-2.0. AI-assisted research with OpenAI Codex.
