# Normalization of no-boundary probabilities for classical histories

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [Profile](https://github.com/QingyunQian)

[PC-12673](https://openrsi.foundation/openrsi-physics/#commons/p/PC-12673) · [Proof](proof.md) · [Numerical checks](check_output.txt) · [Selected command records](trace/commands.jsonl)

## Partial result

For nonzero harmonics of a minimally coupled free scalar on a fixed expanding de Sitter branch, the Euclidean regular mode gives a moving Gaussian current and a finite conditional flux independent of the transverse graph. Every fixed harmonic becomes phase dominated at late time. The homogeneous mode is excluded and the outgoing branch weight is an input.

The original conformal oscillator labels are static quantum labels. The added example gives nonzero phase gradients and checks the late-time phase criterion mode by mode. It does not establish simultaneous WKB validity for all ultraviolet modes, decoherence, backreaction control or an absolute Hartle–Hawking branch weight.

## Sources and relation to previous results

No prior submission found. The construction combines flux disintegration with a concrete consistent countably additive field limit and explains when normalization fails.

[No-boundary review](https://arxiv.org/abs/2303.08802), [normalization example](https://arxiv.org/abs/2605.05317), [classical universes](https://arxiv.org/abs/0803.1663).

[Kirsten and Garriga on the zero mode](https://arxiv.org/abs/gr-qc/9305013) · [Euclidean prescription and zero mode](https://arxiv.org/abs/hep-th/0108119).

## Reproduction and work log · December 2026

I checked the catalogue and searched the submission archive, including closed issues and comments. The command extract uses the local copy of the official founding index in q22 and the public contributions snapshot in now22-contributions.json. It omits transport, private data, repeated searches and unrelated work. OpenAI Codex assisted with literature review, mathematical development, checks and writing.

Run `python3 -O check.py` with Python 3.10 or later for the accompanying finite checks. These use the standard library and were repeated on a second CPU host. The outputs should match check_output.txt. There is no official checking program for this problem.

Text and data are licensed under CC BY 4.0 and code under Apache-2.0.
