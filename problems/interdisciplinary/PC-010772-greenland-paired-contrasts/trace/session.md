# Research session excerpts for PC-10772

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Codex · GPT-6

[First manuscript](input.md) · [Current proof](../submission/solution.md) · [Verification notes](../check_output.txt)

The excerpts retain task-specific searches and manuscript events. Search text records what was requested, including unsuccessful lookups. The proof and reference list identify the results used. Private details, unrelated work, system commands and third-party texts are omitted. The description of the development is retrospective.

## Development

The comparison separates increases in individual contrast energies from changes of cross-site agreement. The complete screen led to a follow-up of DO-1 at the 20-year scale, varying the representation of NGRIP and the null symmetry across adjacent pairs. The follow-up uses the same underlying archives and is exploratory.

## Earlier working manuscript

Compare changes in signed cross products and in the fraction of sign agreements in disjoint early and late blocks. The first estimand retains amplitude information. The second is invariant to arbitrary positive changes in the scale of each contrast. Use one record per physical site for each comparison. Explore alignment shifts, thinning of blocks and larger exclusion bands. When a result stands out, compare it to the alternative method of resampling the same site.

## Recorded events in the coordinating session

**2027-01-01 00:11:42 UTC** · Problem and prior check

    Read the official question and searched both problem-number formats across open and closed issues. No solution title matching this card was returned. Compare literature concerning Common climate signal or site effect in Greenland early-warning signals before Dansgaard–Oeschger warmings.

**2027-01-01 00:39:39 UTC** · Data source and literature search

    Inspect the authors’ public data-processing repository and look for synchronized isotope series suitable for a cross-site covariance analysis.

**2027-01-01 00:42:01 UTC** · Analysis design before computing contrasts

    Use the GICC05 age and isotope columns and onset arrays specified in data_and_functions.jl. Compare signs and cross products of nonoverlapping adjacent-bin differences early and late within stadials. Examine the 10-year NGRIP–NEEM pair and the 20-year resampled records, allowing for changes in inter-site alignment. Separate late synchrony from an increase of synchrony. Avoid interpolation across a transition.

**2027-01-01 00:44:50 UTC** · Sensitivity analysis

    After inspecting the block counts, also aggregate the directions of change at the level of complete stadials to check sensitivity to within-stadial dependence. Report the full matrix of event and lag results. Treat changes of lag, guard interval and stride as descriptive.

**2027-01-01 00:45:46 UTC** · Follow-up on DO-1

    The smallest primary gain tail was the 20-year NGRIP–NEEM DO-1 row. Check contiguous group swaps, a direct raw NGRIP-2 rebinning and half-bin shifts. The follow-up is exploratory.

**2027-01-01 00:52:02 UTC** · Manuscript review

    The age arrays, sheet indices and isotope columns were compared against the pinned data source. The contrasts use disjoint blocks and pair them from opposite ends. The exact grouped sign enumeration reproduces the individual binomial calculation at group size one. Repeating the remote run after fixing the CSV line endings produced identical printed statistics. Large differences between shifts and the conditional nature of the tails are part of the result.
