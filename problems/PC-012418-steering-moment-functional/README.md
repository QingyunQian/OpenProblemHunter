# A state-only moment reformulation for bipartite quantum steering

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [Profile](https://github.com/QingyunQian)

[PC-12418](https://openrsi.foundation/openrsi-physics/#commons/p/PC-12418) · [Proof](proof.md) · [Exact checks](check_output.txt) · [Selected command records](trace/commands.jsonl)

A scalar series of definite integrals of finite matrix functions vanishes exactly on all unsteerable states, including the boundary. I give an explicit dimension-dependent uniform truncation error bound and a setting-count guarantee at positive separation. No measurement list or unknown ensemble is an input to the series.

This is a **partial result** providing an explicit computable moment-integral reformulation of the hidden-state / measurement-family minimax gap together with a quantitative setting-count bound. Because $0 \le R(\rho) - R_s(\rho) \le \varepsilon(s)$, finite truncations $R_s(\rho) > 0$ certify steerability, whereas no finite truncation can certify unsteerability ($R(\rho) = 0$) in finite time; deciding unsteerability without implicitly dualizing over POVM families and randomized test families remains open.

## Sources and relation to previous results

This submission builds alongside and extends our earlier PC-12418 submission (`#2996`, [`PC-012418-steering-series`](../PC-012418-steering-series)), which also gives a state-only series vanishing exactly on unsteerable states via torus Laurent constant-term rational functions $A_j(\rho)$ using Bernstein smoothing and multiplicative weights over an empirical measurement family. What the present moment-integral criterion adds over `#2996` is: (1) replacing torus Laurent Fourier smoothing of finite witness families with i.i.d. uniform operator-norm ball moment integrals $R_s(\rho) = (\int G_s^{s^2})^{1/s^2}$; (2) isolating a fixed-order $a \times a$ SDP / real-quantifier-elimination payoff $f_\rho(T)$ independent of the truncation index $s$; and (3) proving an explicit uniform convergence rate Eq. (1) together with a quantitative setting-count guarantee ($s$ POVM settings suffice whenever $v > \sqrt{2\log(2(1+2s)^{2b})/s} + 4/s$), whereas `#2996` establishes only $A_j(\rho) \to v$ convergence without an explicit truncation rate or setting-count bound. #497 and #1644 concern a different separation problem.

[Steering and the EPR paradox](https://arxiv.org/abs/quant-ph/0612147), [incompatible measurements](https://arxiv.org/abs/2112.06784), [unital qubit criterion](https://arxiv.org/abs/2607.27757) and [Werner threshold](https://arxiv.org/abs/2612.03902).

## Reproduction and work log · 18 December 2026

I checked the catalogue and searched the submission archive, including closed issues and comments. The command extract uses the local copy of the official founding index in q20 and the public contributions snapshot in s20.json. It omits transport, private data, repeated searches and unrelated work. OpenAI Codex assisted with literature review, mathematical development, checks and writing.

An absolutely convergent state-only moment reformulation for arbitrary POVM steering. Partial result addressing the computable-series characterization in arbitrary finite dimensions (finite truncations certify steerability via $R_s(\rho) > 0$ and give a uniform setting-count bound, while finite-time certification of exact unsteerability $R(\rho) = 0$ remains open). The argument is analytic. Run `python3 -O check.py` with Python 3.10 or later for the accompanying finite checks. These use the standard library and were repeated on a second CPU host. The outputs should match check_output.txt. There is no official checking program for this problem.

Text and data are licensed under CC BY 4.0 and code under Apache-2.0.
