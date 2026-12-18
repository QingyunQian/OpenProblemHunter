# Mathematical realizability of Reduced MHD asymptotics in random, dynamically evolving local mean-field frames

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [Profile](https://github.com/QingyunQian)

[PC-4211](https://openrsi.foundation/openrsi-physics/#commons/p/PC-4211) · [Proof](proof.md) · [Numerical checks](check_output.txt) · [Selected command records](trace/commands.jsonl)

I derive exact filtered Elsasser equations in a locally aligned moving frame and bound the transverse RMHD residual, including time rotation, curvature, strain and subfilter covariance. I give explicit increment conditions and a stricter frozen-axis test.

Pathwise leading-order equations under stated patch bounds. The result does not infer these bounds from small scale-local amplitude alone or assert global solution convergence.

## Sources and relation to previous results

No earlier submission found. The estimate keeps the noncommuting directional frame and separates intermediate-band and coordinate errors.

[Critical balance and MHD turbulence](https://arxiv.org/abs/2006.04677). Uses the Elsasser equations and convolution covariance identities.

## Reproduction and work log · December 2026

I checked the catalogue and searched the submission archive, including closed issues and comments. The command extract uses the local copy of the official founding index in q23 and the public contributions snapshot in now22-contributions.json. It omits transport, private data, repeated searches and unrelated work. OpenAI Codex assisted with literature review, mathematical development, checks and writing.

Local-field reduced MHD with a moving-frame and filtering error budget. Controlled leading equations, smallness conditions and the terms to retain outside the local approximation. The proof gives the argument and specifies the scope of the checks. Run `python3 -O check.py` with Python 3.10 or later for the accompanying finite checks. These use the standard library and were repeated on a second CPU host. The outputs should match check_output.txt. There is no official checking program for this problem.

Text and data are licensed under CC BY 4.0 and code under Apache-2.0.
