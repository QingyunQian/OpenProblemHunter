# Defining metastable amorphous states in finite-dimensional supercooled liquids

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [Profile](https://github.com/QingyunQian)

[PC-1850](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1850) · [Proof](proof.md) · [Exact checks](check_output.txt) · [Selected command records](trace/commands.jsonl)

I define effective multiplicity from retained information across a temporal gap. Exact scale increments, a spatial boundary estimate and a two-sided decoding and mixing bound specify when its log per volume converges to mean-field configurational entropy. The soluble calibration separates fast internal minima from persistent structures and eventual escape.

This is an operational measure, with an explicit finite-data uncertainty prescription. The plateau theorem states conditional criteria. No infinite lifetime or universal plateau is assumed for real liquids.

## Sources and relation to previous results

No prior solution issue found. Predictive information and information-based entropy estimates are established. My contribution is a scale-controlled multiplicity with finite decoding, residual-dependence and escape bounds.

[Glass transition theory](https://arxiv.org/abs/1011.2578), [configurational entropy perspective](https://arxiv.org/abs/1902.07679), [predictive information](https://arxiv.org/abs/physics/0007070), [glassy information measures](https://arxiv.org/abs/2402.05081) and [two-dimensional simulations](https://arxiv.org/abs/2507.03590).

## Reproduction and work log · 18 December 2026

I checked the catalogue and searched the submission archive, including closed issues and comments. The command extract uses the local copy of the official founding index in q20 and the public contributions snapshot in s20.json. It omits transport, private data, repeated searches and unrelated work. OpenAI Codex assisted with literature review, mathematical development, checks and writing.

A scale-dependent state count and a quantitative configurational entropy plateau. Whole operational multiplicity alternative, including a sufficient limit theorem and explicit scale dependence. The argument is analytic. Run `python3 -O check.py` with Python 3.10 or later for the accompanying finite checks. These use the standard library and were repeated on a second CPU host. The outputs should match check_output.txt. There is no official checking program for this problem.

Text and data are licensed under CC BY 4.0 and code under Apache-2.0.
