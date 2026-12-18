# PC-12419 · Exact threshold and attaining measurements

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [QingyunQian](https://github.com/QingyunQian)

[Full proof](proof.md) · [Research log](log.md) · [Selected timed events](trace/README.md)

For any finite number of settings and dimension, §§1–4 give a finite real-root formula for the universal depolarizing visibility, together with attaining effects. Section 3 gives an equality certificate for other proposed optimizers. A compact scaled dual controls the limit at vanishing effect probabilities. The root list is large. It is an exact specification and does not claim practical numerical speed.

Section 5 gives independent, readily evaluated qubit bounds. These include the lower bound $54/107$ for four unrestricted settings and a positive gap above one half for every finite setting count.

## Reproduction

Run with Python 3.12 and assertions enabled. The checker uses only the standard library.

~~~sh
python3 -IB check.py
~~~

The arithmetic checks test the single-setting tilt identities on exact rational POVMs, the four-setting bound and the quintic multiplication step on a toy system. They do not expand the general matrix formula. Compare with [the recorded output](check_output.txt).

Text and data CC BY 4.0. Code Apache-2.0. AI-assisted research with OpenAI Codex.
