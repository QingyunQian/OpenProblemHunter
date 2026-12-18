# Limiting behavior of the iterated multiscale coarse-graining backreaction series in general relativity

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [Profile](https://github.com/QingyunQian)

[PC-6043](https://openrsi.foundation/openrsi-physics/#commons/p/PC-6043) · [Proof](proof.md) · [Numerical checks](check_output.txt) · [Selected command records](trace/commands.jsonl)

The ordered sum telescopes to the endpoint curvature minus the transported initial tensor. I give product-error bounds ensuring partition independence and an exact heat-averaged Einstein hierarchy whose trace is strictly negative even with smooth metric convergence.

Uses a fixed frame prescription and conserved anisotropic fluids satisfying the dominant energy condition on a compact slab. This compounded tensor differs from the Green–Wald weak-limit effective source.

## Sources and relation to previous results

No earlier solution issue found. I use a direct ordered-product identity and a conformal spatial mode to separate the two limits.

[Multiscale averaging](https://arxiv.org/abs/2409.00024), [Green and Wald](https://arxiv.org/abs/1011.4920).

## Reproduction and work log · December 2026

I checked the catalogue and searched the submission archive, including closed issues and comments. The command extract uses the local copy of the official founding index in q23 and the public contributions snapshot in now22-contributions.json. It omits transport, private data, repeated searches and unrelated work. OpenAI Codex assisted with literature review, mathematical development, checks and writing.

A fixed-start curvature identity and a nonzero trace with dominant-energy matter. Both the partition-independent sufficient bounds and the nonzero-trace existence question for the fixed-start expression. The proof gives the argument and specifies the scope of the checks. Run `python3 -O check.py` with Python 3.10 or later for the accompanying finite checks. These use the standard library and were repeated on a second CPU host. The outputs should match check_output.txt. There is no official checking program for this problem.

Text and data are licensed under CC BY 4.0 and code under Apache-2.0.
