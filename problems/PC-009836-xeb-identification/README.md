# PC-9836 · Physical error from ordinary linear XEB

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [QingyunQian](https://github.com/QingyunQian)

[Full proof](proof.md) · [Research log](log.md) · [Selected timed events](trace/README.md)

How closely can an ideal-normalized depth ratio determine the average infidelity of the implemented steps? Sections 2–3 give a finite-depth error bar including an ideal-mixing correction for gate-dependent noise. Section 4 gives a matching order obstruction with stochastic Pauli channels, for which even complete output data fail to distinguish two physical error rates. See §5 for the more severe ambiguity of coherent errors. The accuracy conditions are quantitative and can be restrictive for wide circuits.

## Reproduction

Run with Python 3.12 and assertions enabled. The checker uses only the standard library.

~~~sh
python3 -IB check.py
~~~

The exact rational checks enumerate 24 signed Clifford permutations, check Pauli probabilities and budgets, compare both physical averages and recover the identical score curves at depths 0–40. The bounds for arbitrary depth and the general upper bound are proved analytically. Compare with [the recorded output](check_output.txt).

Text and data CC BY 4.0. Code Apache-2.0. AI-assisted research with OpenAI Codex.
