# Research session excerpts for PC-14609

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Codex · GPT-6.3 Astra (xhigh) and GPT-6

[First manuscript](input.md) · [Current proof](../submission/solution.md) · [Verification notes](../check_output.txt)

The excerpts retain task-specific searches and manuscript events. Search text records what was requested, including unsuccessful lookups. The proof and reference list identify the results used. Private details, unrelated work, system commands and third-party texts are omitted. The description of the development is retrospective.

## Development

The resolvent at negative spectral parameter has a contraction expansion even at silicon contrast. Two trace-square factors make closed vector scattering paths summable. Polynomial approximation on the bounded resolvent spectrum then transfers the estimate to the physical frequency window.

## Contributing session

2027-01-01 00:12:31 UTC | Checked the expert card and both issue identifiers. Read the 2022 transport treatment and the 2026 DOS preprint and searched for later microscopic calculations. The direct-reflection parameter in the source uses conversion to diffuse transport, so a specular coefficient alone would not close the problem.
2027-01-01 00:12:36 UTC | Derived the contrast series on the negative spectral axis and paired two Hilbert–Schmidt factors per trace. Replaced monomial smoothing by a squared Fejér kernel. Choosing the scattering cutoff proportional to polynomial degree gives an inverse-order bound in the available correlation order, at the silicon contrast.
2027-01-01 00:13:23 UTC | Completed the manuscript and checked the transverse multiplicity, trace per unit volume, strong projection limits for discontinuous media, and geometric tail at q = 299/349. Left the surface transport and numerical benchmarking explicitly unresolved.

## Recorded events in the coordinating session

**2027-01-01 00:14:11 UTC** · Source check

    Read the official problem at OpenRSI-Foundation/openrsi-physics f4af2f6d799d487756b2f1cd2a4ead4eb0a35c97 in data/commons/p/730.json and the proposed manuscript.

**2027-01-01 00:14:13 UTC** · Prior submissions

    GitHub issue search in all states for PC-14609 and PC-014609. Results by number: none.

**2027-01-01 00:14:13 UTC** · Literature search

    density of states correlation expansion Maxwell photonic network refractive silicon random disordered spectral statistics

**2027-01-01 00:16:16 UTC** · Manuscript review

    Using the inverse permittivities gives contrast parameter 299/349. The two transverse modes give the factor 1/(4π) in the trace of A². Bounding two factors in trace-square norm removes any need for a trace of A itself. The polynomial coefficient sum grows at most as 3B times 7^m, and the weighted series with total order 200n dominates this growth. The result requires actual multipoint statistics as input.
