# A state-only moment reformulation for bipartite quantum steering

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [Profile](https://github.com/QingyunQian)

[PC-12418](https://openrsi.foundation/openrsi-physics/#commons/p/PC-12418) · [Proof](proof.md) · [Exact checks](check_output.txt) · [Selected command records](trace/commands.jsonl)

A scalar series of definite integrals of finite matrix functions vanishes exactly on all unsteerable states, including the boundary. I give an explicit dimension-dependent uniform truncation error bound and a setting-count guarantee at positive separation. No measurement list or unknown ensemble is an input to the series.

This is a **partial result** providing an explicit computable moment-integral reformulation of the hidden-state / measurement-family minimax gap together with a quantitative setting-count bound. Because $`0 \le R(\rho) - R_s(\rho) \le \varepsilon(s)`$, finite truncations $`R_s(\rho) > 0`$ certify steerability, whereas no finite truncation can certify unsteerability ($`R(\rho) = 0`$) in finite time; deciding unsteerability without implicitly dualizing over POVM families and randomized test families remains open.

## Sources and relation to previous results

This submission builds alongside our earlier accepted PC-12418 submission (`#2996`, [`PC-012418-steering-series`](../PC-012418-steering-series)), which already constructs a state-only rational Laurent series $`A_j(\rho)`$ via Bernstein smoothing and multiplicative weights with an explicit two-sided truncation error $`A_j - r_j(E) \le G_* \le A_j + r_j(D) + e_j`$ (its Eq. (3)) and an explicit settings bound $`N > 8 b^2 \log(m)/s^2`$ with $`m > 4\pi b^2 / s`$ (its Sec. 5). Beyond `#2996`'s alternative scheme, the present moment-integral formulation adds: (1) a **quadratic dimension improvement in Bob's dimension $`b`$** on the setting-count bound, reducing $`s = O(b\log(b/v)/v^2)`$ linearly in $b$ on the full operator-norm unit ball $`\|T_i\|_{\mathrm{op}} \le 1`$ (vs `#2996`'s $`N = O(b^2\log(b/s)/s^2)`$ from $`U(b)`$ tori and $`1/(2b)`$ entry-box shrinkage; e.g., $s=45\,931$ vs $`N>755\,106`$ at $b=10, v=s=0.1$, and $s=722$ vs $`N>78\,632`$ for two-qubit $`|\Phi^+\rangle`$); (2) **one-sided zero-threshold certification** ($`0 \le R_s \le R`$, so any $`R_s > 0`$ certifies steerability without exceeding a truncation offset $`r_j(E)`$); and (3) **eliminating Alice's POVM parameterization** via the fixed-order $a \times a$ SDP payoff $`f_\rho(T)`$ (integration dimension $a^2 b^2$ vs $`a^4+a^2 b^2`$) to obtain a convex, trace-norm 1-Lipschitz steering monotone $`R(\rho)=v(\rho)`$. `#2996` retains complementary strengths where pure rational Laurent functions, exponentially decaying two-sided level-$`j`$ errors, and cell-center finite witness extraction from a failed sign are preferred over high-dimensional unit-ball integrals. `#497` and `#1644` concern a different separation problem.

[Steering and the EPR paradox](https://arxiv.org/abs/quant-ph/0612147), [incompatible measurements](https://arxiv.org/abs/2112.06784), [unital qubit criterion](https://arxiv.org/abs/2607.27757) and [Werner threshold](https://arxiv.org/abs/2612.03902).

## Reproduction and work log · 18 December 2026

I checked the catalogue and searched the submission archive, including closed issues and comments. The command extract uses the local copy of the official founding index in q20 and the public contributions snapshot in s20.json. It omits transport, private data, repeated searches and unrelated work. OpenAI Codex assisted with literature review, mathematical development, checks and writing.

An absolutely convergent state-only moment reformulation for arbitrary POVM steering. Partial result addressing the computable-series characterization in arbitrary finite dimensions (finite truncations certify steerability via $`R_s(\rho) > 0`$ and give a uniform setting-count bound, while finite-time certification of exact unsteerability $`R(\rho) = 0`$ remains open). The argument is analytic. Run `python3 -O check.py` with Python 3.10 or later for the accompanying finite checks. These use the standard library and were repeated on a second CPU host. The outputs should match check_output.txt. There is no official checking program for this problem.

Text and data are licensed under CC BY 4.0 and code under Apache-2.0.
