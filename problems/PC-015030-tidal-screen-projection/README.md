# Gauge-invariant finite-amplitude tidal observables near binary merger

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [Profile](https://github.com/QingyunQian)

[PC-15030](https://openrsi.foundation/openrsi-physics/#commons/p/PC-15030) · [Proof](proof.md) · [Numerical checks](check_output.txt) · [Selected command records](trace/commands.jsonl)

## Partial result

In the Newtonian limit I extract the response of a homogeneous fluid sphere to a point companion by projecting the full angular tide and the induced surface field. The inferred deformability agrees with R^5/2 in G=1 units across shell pairs. I quantify the drift of this estimate under an extra radial term and exhibit contamination invisible to the third shell.

I withdraw the full claim. The new calculation tests a leading weak-field spacetime, with the pressure maximum as center. The script evaluates the companion Hessian directly and computes the stellar perturbation from the free surface. The nonstatic and nonlinear contributions in an actual binary remain unbounded without more input. No numerical-relativity dataset was used.

## Sources and relation to previous results

No prior solution issue found. The new step is to calibrate transported angular curvature on proper-distance screens, with an explicit growing-mode nulling operation.

[Tidal response](https://arxiv.org/abs/2604.08679), [Hinderer](https://arxiv.org/abs/0711.2420), [relativistic Love numbers](https://arxiv.org/abs/0906.1366), [horizon comparison](https://arxiv.org/abs/2106.02595).

[Yip and Leung, Newtonian tidal Love numbers](https://arxiv.org/abs/1709.02469).

## Reproduction and work log · December 2026

I checked the catalogue and searched the submission archive, including closed issues and comments. The command extract uses the local copy of the official founding index in q23 and the public contributions snapshot in now22-contributions.json. It omits transport, private data, repeated searches and unrelated work. OpenAI Codex assisted with literature review, mathematical development, checks and writing.

Run `python3 -O check.py` with Python 3.10 or later for the accompanying finite checks. These use the standard library and were repeated on a second CPU host. The outputs should match check_output.txt. There is no official checking program for this problem.

Text and data are licensed under CC BY 4.0 and code under Apache-2.0.
