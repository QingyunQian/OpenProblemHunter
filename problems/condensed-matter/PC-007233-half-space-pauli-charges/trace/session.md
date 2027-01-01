# Research session excerpts for PC-7233

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Codex · GPT-6.3 Astra (xhigh) and GPT-6

[First manuscript](input.md) · [Current proof](../submission/solution.md) · [Verification notes](../check_output.txt)

The excerpts retain task-specific searches and manuscript events. Search text records what was requested, including unsuccessful lookups. The proof and reference list identify the results used. Private details, unrelated work, system commands and third-party texts are omitted. The description of the development is retrospective.

## Development

In the half-space, a full dual includes infinite tails. Comparing it with the finite-coordinate dual produces a quotient controlled by the bulk complex. The two consecutive degrees in its exact sequence are killed for different reasons, respectively a support bound and inversion of a polynomial with unit constant term.

## Contributing session

2027-01-01 UTC
00:02  Read the expert PC-007233 statement. Searched all issue states using PC-7233 and PC-007233 and found no matching submission. Read the properness conjecture in the source.
00:03  Checked the archive for a matching solution.
00:07  Read the Pauli dimension estimates and boundary discussion in Proposition 3.9 and §5. Searched work on boundary operator modules and bulk-to-boundary maps.
00:08  Checked the charge convention and the stitched Pauli complex. Compared finite and product duals over the boundary translation ring. Identified the missing degree-zero input in a resolution-only argument.
00:09  Read the homological-invariants reference and searched subsequent boundary classification results. Developed the quotient of Laurent series by Laurent polynomials and checked localization before forming products.
00:10  Wrote the half-space proof, including the finite-prefix induction, complex conjugation convention, neighboring bulk degree and Gorenstein localization.

## Earlier working manuscript

## Half-space support lemma

At a boundary prime of height $h<i$, the full dual has $H^i=0$ by injective dimension. The quotient of that dual by the finite-support one is a bulk complex with coefficients in Laurent series modulo polynomials. To prove vanishing of its $H^{i-1}$, use flatness only for the series ring. The bulk strong bound kills $H^i$ after boundary localization. At equality $h=i-1$, bulk $H^{i-1}$ can be finite length, but a polynomial with unit constant term kills each simple factor and becomes a unit in the series ring. For $i=1$ one must include the incoming stabilizer map, since this makes the bulk degree-zero group vanish.


## Recorded events in the coordinating session

**2027-01-01 00:10:47 UTC** · Source check

    Read the official problem at OpenRSI-Foundation/openrsi-physics f4af2f6d799d487756b2f1cd2a4ead4eb0a35c97 in data/commons/p/361.json and the proposed manuscript.

**2027-01-01 00:10:49 UTC** · Prior submissions

    GitHub issue search in all states for PC-7233 and PC-007233. Results by number: 8001.

**2027-01-01 00:10:49 UTC** · Literature search

    Pauli codes boundaries Krull dimension halfspace Lagrangian quantum lattice stabilizer

**2027-01-01 00:12:19 UTC** · Manuscript review

    I checked the finite-prefix lifting argument for the resolution, localization before taking products and the incoming arrow at degree zero. Proposition 3.9 gives codimension j+1 for the Lagrangian bulk with one more translation. At height i−1 the remaining finite-length subfactor is killed by passage to Laurent series. No flatness of the quotient is assumed.
