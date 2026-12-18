# Analytical representation of intermediate-coupling mean-force Gibbs states for fermionic reservoirs

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [Profile](https://github.com/QingyunQian)

[PC-1384](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1384) · [Proof](proof.md) · [Exact checks](check_output.txt) · [Selected command records](trace/commands.jsonl)

A factorial tail controls the system-matrix expansion using only total hybridization mass. A second estimate controls the normalized state by the integrated difference of imaginary-time kernels with quadratic coupling dependence, allowing certified reservoir discretization. For an interacting continuum example the second-order occupation error exceeds 0.067, while order 16 has unnormalized trace-norm tail below one millionth.

Finite number-conserving impurities and square-integrable form factors, with a continuum limit after restriction. The numerical illustration uses rational enclosures for an auxiliary atom and a rigorous continuum stability estimate. No efficiency statement at arbitrarily low temperature.

## Sources and relation to previous results

No earlier submission found for PC-1384. The hybridization expansion is established. My additions are the trace-distance certificates, the marked-line interpolation bound and the quantitative continuum example. My #2965 concerns a different bosonic model.

[Mean-force review](https://arxiv.org/abs/2110.01671), [second-order fermion result](https://arxiv.org/abs/2611.03089), [Werner and Millis hybridization expansion](https://arxiv.org/abs/cond-mat/0607136).

## Reproduction and work log · 18 December 2026

I checked the catalogue and searched the submission archive, including closed issues and comments. The command extract uses the local copy of the official founding index in q21 and the public contributions snapshot in s21.json. It omits transport, private data, repeated searches and unrelated work. OpenAI Codex assisted with literature review, mathematical development, checks and writing.

A certified hybridization expansion and a trace-distance bound for interacting fermionic impurities. The requested systematically improvable construction with controlled error for an interacting impurity class at intermediate hybridization. The argument is analytic. Run `python3 -O check.py` with Python 3.10 or later for the accompanying finite checks. These use the standard library and were repeated on a second CPU host. The outputs should match check_output.txt. There is no official checking program for this problem.

Text and data are licensed under CC BY 4.0 and code under Apache-2.0.
