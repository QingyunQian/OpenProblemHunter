# Effective matter-field dynamics on spacetime reconstructed from bulk entanglement

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [Profile](https://github.com/QingyunQian)

[PC-13394](https://openrsi.foundation/openrsi-physics/#commons/p/PC-13394) · [Proof](proof.md) · [Numerical checks](check_output.txt) · [Selected command records](trace/commands.jsonl)

A local autonomous link-oscillator model produces a curved two-dimensional expanding spatial geometry. A product-state error estimate and entropy continuity establish reconstruction, and the low modes converge to Klein–Gordon propagation on that same metric.

A designed constitutive relation, fixed square topology and ordered large-link then continuum limits. The matter sector is low energy relative to a coherent geometry. No Einstein dynamics is claimed.

## Sources and relation to previous results

No prior submission found. The example ties both kinetic and mass coefficients to local microscopic link occupations and controls the approximation by Duhamel.

[Bulk entanglement](https://arxiv.org/abs/1712.02803), [emergent geometry](https://arxiv.org/abs/1606.08444), [code approach](https://arxiv.org/abs/2112.00199). Uses standard entropy continuity and quadratic evolution.

## Reproduction and work log · December 2026

I checked the catalogue and searched the submission archive, including closed issues and comments. The command extract uses the local copy of the official founding index in q22 and the public contributions snapshot in now22-contributions.json. It omits transport, private data, repeated searches and unrelated work. OpenAI Codex assisted with literature review, mathematical development, checks and writing.

A time-independent link model giving one metric for cut entropy and field propagation. An explicit microscopic system with entropy geometry and induced propagating quantum matter in a controlled semiclassical regime. The proof gives the argument and specifies the scope of the checks. Run `python3 -O check.py` with Python 3.10 or later for the accompanying finite checks. These use the standard library and were repeated on a second CPU host. The outputs should match check_output.txt. There is no official checking program for this problem.

Text and data are licensed under CC BY 4.0 and code under Apache-2.0.
