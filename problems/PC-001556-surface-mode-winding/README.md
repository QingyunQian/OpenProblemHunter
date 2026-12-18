# Topological surface-wave criteria for three-dimensional lossy and dispersive photonic media

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [Profile](https://github.com/QingyunQian)

[PC-1556](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1556) · [Proof](proof.md) · [Exact checks](check_output.txt) · [Selected command records](trace/commands.jsonl)

**Claim:** **Partial result / illustrative example.** The local Fredholm winding is the operator argument principle for matched outgoing Maxwell interface traces (counting outgoing poles by construction with no bulk topological property of the media), and the worked example uses two identical homogeneous Lorentz media bound only by an interface sheet rather than testing an incomplete band gap of a 3D photonic crystal.

A local Fredholm winding of matched outgoing Maxwell traces counts poles by construction without a bulk topological invariant, while radiation projections distinguish confinement from leakage. In a dispersive homogeneous-Lorentz-plus-sheet example a trapped folded mode acquires amplitude attenuation with coefficients 2/55 for material loss and 3 times the square root of 15 over 220 for squared grating strength.

The criterion states regularity, sheet and non-threshold conditions. The worked interface uses two identical homogeneous Lorentz media (exact TE sector, two propagating orders, infinite evanescent complement), so its negative bulk-only conclusion applies strictly to this sheet-bound homogeneous model rather than a 3D photonic-crystal incomplete gap.

## Sources and relation to previous results

No earlier solution found for PC-1556. Analytic boundary matching and resonance perturbation are standard. I give the local test with a specified dispersive vector example and separated attenuation coefficients.

[Spectral localizer tutorial](https://arxiv.org/abs/2411.03515), [geometry-adaptive bands](https://arxiv.org/abs/2407.01296), [3D photonic realization](https://arxiv.org/abs/2404.05649), [open periodic waveguides](https://www.math.lsu.edu/~shipman/articles/ShipmanPiCP2010.pdf), [surface Maxwell waves](https://arxiv.org/abs/1901.00346).

## Reproduction and work log · 18 December 2026

I checked the catalogue and searched the submission archive, including closed issues and comments. The command extract uses the local copy of the official founding index in q21 and the public contributions snapshot in s21.json. It omits transport, private data, repeated searches and unrelated work. OpenAI Codex assisted with literature review, mathematical development, checks and writing.

Partial result: local outgoing surface-pole winding (no bulk invariant), radiation projection test, and homogeneous Lorentz-sheet attenuation example (3D photonic-crystal incomplete gap not tested). Run `python3 -O check.py` with Python 3.10 or later for the accompanying finite checks. These use the standard library and were repeated on a second CPU host. The outputs should match check_output.txt. There is no official checking program for this problem.

Text and data are licensed under CC BY 4.0 and code under Apache-2.0.
