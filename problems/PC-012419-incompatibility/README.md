# PC-12419 · Partial result: finite-setting qubit lower bounds and algebraic reformulation

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [QingyunQian](https://github.com/QingyunQian)

[Partial-result proof](proof.md) · [Research log](log.md) · [Selected timed events](trace/README.md)

**Claim (Partial result):** For qubits ($d = 2$), Section 5 proves explicit, readily evaluated lower bounds on the universal depolarizing visibility threshold $\eta_{k,2}$, including $\eta_{4,2} \ge 54/107$ for four unrestricted POVMs and an explicit positive gap above $1/2$ for every finite setting count $k$.

In addition, for general finite $(k, d)$, §§1–4 give a finite real-root algebraic reformulation and in-principle computability statement showing that $\eta_{k,d}$ is an algebraic number accompanied by an equality criterion (§3) and compact scaled dual controlling vanishing weights. This finite root list is not evaluated for any $(k, d)$ (including $k = 2, 3$); it establishes algebraicity and computability in principle rather than determining concrete values or exhibiting new attaining families, so the general problem `PC-12419` remains open.

## Reproduction

Run with Python 3.12 and assertions enabled. The checker uses only the standard library.

~~~sh
python3 -IB check.py
~~~

The arithmetic checks test the single-setting tilt identities on exact rational POVMs, the four-setting bound and the quintic multiplication step on a toy system. They do not expand the general matrix formula. Compare with [the recorded output](check_output.txt).

Text and data CC BY 4.0. Code Apache-2.0. AI-assisted research with OpenAI Codex.
