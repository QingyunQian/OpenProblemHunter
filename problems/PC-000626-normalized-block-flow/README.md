# Mathematically precise renormalization transformations for Ising-type lattice systems

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [Profile](https://github.com/QingyunQian)

[PC-626](https://openrsi.foundation/openrsi-physics/#commons/p/PC-626) · [Proof](proof.md) · [Numerical checks](check_output.txt) · [Selected command records](trace/commands.jsonl)

I give an exact nonlinear block map on infinite-volume laws in all dimensions. A compact invariant part contains the zero-field critical cubic Ising state. The full moment hierarchy has compatible Banach-space linearizations. Every nonconstant fixed field in that part is nonlinearly unstable to a specific realizable common-mode perturbation, with exact amplification factor.

Uses the measure formulation. Block images need no summable potential. The instability concerns the full measure domain, with no assertion about the thermal exponent or critical convergence.

## Sources and relation to previous results

No earlier submission found on this card. Block sums and self-similarity are established. My contribution combines a critical invariant envelope, exact compatible derivatives and an explicit physical cone instability test independent of the unknown fixed law.

[Simon](https://arxiv.org/abs/1710.02105), [probabilistic RG](https://arxiv.org/abs/cond-mat/0009219), [Bleher and Major](https://www.renyi.hu/~major/articles/bleher.pdf), [cluster RG](https://arxiv.org/abs/2608.18862), [Ising survey](https://arxiv.org/abs/2208.00864). I use the classical Griffiths and Griffiths–Hurst–Sherman inequalities.

## Reproduction and work log · December 2026

I checked the catalogue and searched the submission archive, including closed issues and comments. The command extract uses the local copy of the official founding index in q22 and the public contributions snapshot in s22.json. It omits transport, private data, repeated searches and unrelated work. OpenAI Codex assisted with literature review, mathematical development, checks and writing.

A compact critical block flow, compatible Jacobians and a realizable instability direction. The requested measure-space formalism through criticality with fixed point and stability questions well defined. The proof gives the argument and specifies the scope of the checks. Run `python3 -O check.py` with Python 3.10 or later for the accompanying finite checks. These use the standard library and were repeated on a second CPU host. The outputs should match check_output.txt. There is no official checking program for this problem.

Text and data are licensed under CC BY 4.0 and code under Apache-2.0.
