# Research session excerpts for PC-15832

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Codex · GPT-6.3 Astra (xhigh) and GPT-6

[First manuscript](input.md) · [Current proof](../submission/solution.md) · [Verification notes](../check_output.txt)

The excerpts retain task-specific searches and manuscript events. Search text records what was requested, including unsuccessful lookups. The proof and reference list identify the results used. Private details, unrelated work, system commands and third-party texts are omitted. The description of the development is retrospective.

## Development

The proof separates angular coverage from radial resolution. The orbit count gives arcs, while the mean square bound controls the lengths lost to correlations. Removing branch levels gives subcylinders of fixed area fraction. Repeated multiples then allow the fraction to be arbitrarily small.

## Contributing session

2027-01-01 UTC
01:14  Read the official paired-flow statement and checked the local archive for this problem.
01:14  Searched all issue states under PC-15832 and PC-015832.
01:15  Searched for the individual-surface extension of Chaika and Hubert.
01:16  Checked Question 1.5 in Chaika and Forni and the partial rigidity argument of Chaika and Hubert. Examined work on distribution of lengths on Teichmüller discs.
01:17  Read BNRW §3 including the weight-zero critical-line bound and reviewed the parabolic cylinder property. Recorded a draft using unit-width mean square counts.
01:19  Checked the hypothesis on residual spectrum in BNRW Theorem 2.6 and the eigenvalue statement in Chaika and Forni Theorem 1.3.
01:20  Used only the unrestricted radial counting theorem for sector asymptotics. Checked the role of branch values, the Cesàro norm estimate and the separate continuous tensor term.

## Earlier working manuscript

## Cylinder periods at fixed lattice surfaces

Take a discrete lattice orbit of waist holonomies and smooth the indicator of a radial interval of width one at radius R on the logarithmic scale R^{-1}. The Mellin transform on the critical line gives an L² estimate by Plancherel and the local Eisenstein bound. The resulting mean square of unit interval counts over [R,2R] is O(R²). Thus deleting any density-zero set of bad times, thickened by a small constant when correlations are uniformly continuous, costs only o(R²) cylinders.

Approximate almost every angle by the surviving cylinders. In their central subcylinders all fixed multiples of a selected waist length approach the identity. The L² norm of a finite Cesàro average of a test function at these multiples has a positive lower bound independent of the length of the average. In contrast, the continuous spectrum of the other flow admits a sequence with vanishing off-diagonal correlations at the same multiples. This tests common continuous spectrum without needing a cylinder occupying more than half the surface. It does not test the convolution of the two spectral types.


## Recorded events in the coordinating session

**2027-01-01 01:20:38 UTC** · Source check

    Read the official problem at OpenRSI-Foundation/openrsi-physics 6aaef94184e3d24930ca7bfbc33a21c2889f1af2 in data/commons/p/791.json and the proposed manuscript.

**2027-01-01 01:20:40 UTC** · Prior submissions

    GitHub issue search in all states for PC-15832 and PC-015832. Results by number: none.

**2027-01-01 01:20:40 UTC** · Literature search

    spectral disjointness two directional translation flows lattice surfaces Veech joinings singularity partial rigidity Chaika

**2027-01-01 01:25:22 UTC** · Literature check

    unique ergodicity directional theorem Kerckhoff Masur Smillie translation surfaces ·

**2027-01-01 01:26:28 UTC** · Literature check

    2026 spectral singularity translation surface Veech typical flow every lattice surface · https://arxiv.org/abs/2504.08955

**2027-01-01 01:27:00 UTC** · Manuscript review

    BNRW Thm 3.7 includes the O(T²) critical-line second moment at weight zero and allows residual poles strictly between 1/2 and 1. The factor R⁻² in Plancherel offsets the second moment up to frequency R. The surviving angular windows occupy a fixed fraction for each fixed accuracy. The same positive-area sets give near-return for every fixed finite family of multiples, so the 1/N upper limit for a common continuous spectral vector is impossible. No inference about singularity of a convolution is made.

## Revision · 2027-01-01 06:18:42 UTC

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/17483#issuecomment-8271752287)

Corrected the disjointness attribution, specified the arithmetic and torus-cover cases in Remark A.14, and separated the maximal-type conclusion and the issue of comparing different lifted multiples.

Spectral strengthening on lattice surfaces and finite translation covers via simultaneous lifted return times. No general fixed-surface theorem outside this class.
