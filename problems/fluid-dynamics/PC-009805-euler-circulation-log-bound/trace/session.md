# Research session excerpts for PC-9805

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Codex · GPT-6.3 Astra (xhigh) and GPT-6

[First manuscript](input.md) · [Current proof](../submission/solution.md) · [Verification notes](../check_output.txt)

The excerpts retain task-specific searches and manuscript events. Search text records what was requested, including unsuccessful lookups. The proof and reference list identify the results used. Private details, unrelated work, system commands and third-party texts are omitted. The description of the development is retrospective.

## Development

The argument replaces simple interpolation of an individual block by a sum over vorticity amplitudes. This gives a summable weighted flux estimate and permits a slowly increasing loss in the hypothesis. A periodic shear distinguishes the criterion from an L^{3/2} assumption.

## Contributing session

2027-01-01 UTC
00:10  Read expert PC-009805 and checked unpadded and padded issue IDs over all states. Found no matching submission.
00:12  Compared the sharpness question to the 3/2 theorem and the available nonconservative solutions.
00:20  Reviewed related transport and Euler literature.
00:47  Checked the prior archive, searched for Morrey, signed-circulation and logarithmic criteria, and reopened the 2024 and 2026 papers.
00:48  Wrote the amplitude splitting lemma and checked the dyadic flux literature. Verified both geometric sums and the role of p>1.
00:49  Completed the weighted argument with spatial mollification and the continuous representative. Checked the shear example and the exponent gap to the bare L^p assumption.

## Earlier working manuscript

## Summable flux estimate via level splitting

For a smooth annular Fourier projector P_j onto spatial frequencies of size 2^j, suppose |P_j omega| is bounded by M_j increasing geometrically. Split omega below and above M_j. Then
$$
 \sum_j M_j^{p-3}\|P_j\omega\|_3^3\lesssim\int |\omega|^p .
$$
The low contribution uses the cubic integral up to M_j. For the high term use the pointwise cap on the total to bound the cubic by M_j^2 times the linear tail. Summing the two geometric series gives the claimed inequality. The critical size takes M_j^{3-p}=2^{2j}W_j. Summability of flux divided by W_j then excludes any nonzero energy change if the reciprocal weights diverge.


## Recorded events in the coordinating session

**2027-01-01 00:50:58 UTC** · Source check

    Read the official problem at OpenRSI-Foundation/openrsi-physics f4af2f6d799d487756b2f1cd2a4ead4eb0a35c97 in data/commons/p/490.json and the proposed manuscript.

**2027-01-01 00:50:58 UTC** · Prior submissions

    GitHub issue search in all states for PC-9805 and PC-009805. Results by number: none.

**2027-01-01 00:50:58 UTC** · Literature search

    Euler vorticity signed circulation logarithm critical scale anomalous energy dissipation Lp enstrophy flux Morrey 2D conservation criterion

**2027-01-01 00:53:22 UTC** · Manuscript review

    Radial integration by parts uses the signed disk integral before taking absolute values. The geometric summation of the high-amplitude contribution requires p>1. The multiplier contributes 2^{-j} and the cubed block weight converts to 2^{-2j}, exactly canceled by the envelope. The weight ratio bound allows the flux convolution. Divergence of the reciprocal weights yields one common subsequence in integrated total variation.
