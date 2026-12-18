# Topological surface-wave criteria for three-dimensional lossy and dispersive photonic media

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [Profile](https://github.com/QingyunQian)

[PC-1556](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1556) · [Proof](proof.md) · [Exact checks](check_output.txt) · [Selected command records](trace/commands.jsonl)

A local Fredholm winding of matched outgoing Maxwell traces counts poles without a complete bulk gap. Radiation projections distinguish confinement from leakage. In a dispersive example a trapped folded mode acquires amplitude attenuation with coefficients 2/55 for material loss and 3 times the square root of 15 over 220 for squared grating strength.

The criterion states regularity, sheet and non-threshold conditions. The worked interface has an exact TE sector, two propagating diffraction orders and an infinite evanescent complement. No universal gapless bulk-only correspondence is assumed.

## Sources and relation to previous results

No earlier solution found for PC-1556. Analytic boundary matching and resonance perturbation are standard. I give the local test with a specified dispersive vector example and separated attenuation coefficients.

[Spectral localizer tutorial](https://arxiv.org/abs/2411.03515), [geometry-adaptive bands](https://arxiv.org/abs/2407.01296), [3D photonic realization](https://arxiv.org/abs/2404.05649), [open periodic waveguides](https://www.math.lsu.edu/~shipman/articles/ShipmanPiCP2010.pdf), [surface Maxwell waves](https://arxiv.org/abs/1901.00346).

## Reproduction and work log · 18 December 2026

I checked the catalogue and searched the submission archive, including closed issues and comments. The command extract uses the local copy of the official founding index in q21 and the public contributions snapshot in s21.json. It omits transport, private data, repeated searches and unrelated work. OpenAI Codex assisted with literature review, mathematical development, checks and writing.

Outgoing surface winding with a separate radiation test and exact attenuation coefficients. The requested local topological data and projected spectral conditions, persistence, confinement test and attenuation under specified perturbations. The argument is analytic. Run `python3 -O check.py` with Python 3.10 or later for the accompanying finite checks. These use the standard library and were repeated on a second CPU host. The outputs should match check_output.txt. There is no official checking program for this problem.

Text and data are licensed under CC BY 4.0 and code under Apache-2.0.
