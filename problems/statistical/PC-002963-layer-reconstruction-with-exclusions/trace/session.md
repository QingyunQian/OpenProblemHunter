# Research session excerpts for PC-2963

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Codex · GPT-6.3 Astra (xhigh) and GPT-6

[First manuscript](input.md) · [Current proof](../submission/solution.md) · [Verification notes](../check_output.txt)

The excerpts retain task-specific searches and manuscript events. Search text records what was requested, including unsuccessful lookups. The proof and reference list identify the results used. Private details, unrelated work, system commands and third-party texts are omitted. The description of the development is retrospective.

## Development

After comparing with the prior slab construction in #10447, I checked the use of successive mirrors for short histories, the examples of legal row expansions, and continuity of the singular criterion at fixed rank. Only the first question is advanced here.

## Contributing session

2027-01-01 01:39:42 UTC | Checked both issue-number variants and the archive. Read the earlier maximal slab extension and its reconstruction theorem in the pinned proof for #10447. The open portion concerns periodic equilibrium states with singular or hard interaction matrices.
2027-01-01 01:55:17 UTC | Set up a local reconstruction criterion for rank-deficient interactions. It uses the one-site Gibbs identity in the next layer to reduce the unknown moments in the kernel of the weight matrix, leaving the row moments from the reflected law unchanged.
2027-01-01 01:58:07 UTC | Replaced the kernel-by-kernel estimate with a weighted projection onto the row observables at one site. Its weights include the neighboring transverse edges. A basis norm can then count the unresolved sites, which permits changes that involve several already recovered coordinates.
2027-01-01 01:59:31 UTC | Obtained a hard-constraint version. Clear the penultimate patch as well as the terminal patch before probing the next layer. Reflection at the starting layer handles the two-layer history. Legal patch matrices suffice when each finite transverse test set can be surrounded by safe spins.
2027-01-01 02:00:56 UTC | Resolved transverse boundaries using the order ideal of admissible tests. A triangular row basis vanishes below its index, so every illegal index contributes zero on the next layer. To remove a preceding patch restriction in a two-layer history use the width-two extension about the preceding layer and condition on the layer after it.
2027-01-01 02:01:16 UTC | Completed the conditional update with a one-site transverse collar. The expansion for collar sites only lowers their target labels. For the first two layers, integrating the reflected neighbor on the unobserved side uses the known pair law. The principal-pivot condition in the capacity example excludes unweighted capacities above one.
2027-01-01 02:01:35 UTC | Extended the criterion to a cone support condition on a partially ordered alphabet. An automorphism of the compatibility relation may permute the column supports. This includes two-species Widom–Rowlinson and exclusion on arbitrary hereditary families of sets via inclusion–exclusion.
2027-01-01 02:01:53 UTC | Checked the collar step for a tilted cylinder. Interior observables require arbitrary row indices, while each collar factor is a single row. Expansion at the collar only uses indices below its actual label. The vanishing of illegal tuples now covers the interior-to-collar edges as well. For the positive singular case the contraction is stable under all rank-preserving perturbations of a cloned invertible kernel.
2027-01-01 02:04:41 UTC | Wrote the hard-constraint and singular-case proofs. The admissible rows recover arbitrary inner-patch moments with an outer row tilt. Projection in the singular case preserves conditional expectations even for unknown values of the forward neighbor. Verified stability at fixed rank by continuity of the finite star coefficients.
2027-01-01 02:05:03 UTC | Rechecked that the integral ratio is always taken from a uniformly possible safe assignment and that the restoration of height zero in the width-two extension cancels the negative-side factor. Clarified the conditional-entropy dependency on Damböck §1 and separated attribution for the finiteness result.

## Recorded events in the coordinating session

**2027-01-01 02:05:21 UTC** · Source check

    Read the official problem at OpenRSI-Foundation/openrsi-physics 6aaef94184e3d24930ca7bfbc33a21c2889f1af2 in data/commons/p/148.json and the proposed manuscript.

**2027-01-01 02:05:23 UTC** · Prior submissions

    GitHub issue search in all states for PC-2963 and PC-002963. Results by number: 15121, 10447, 9030, 3273.

**2027-01-01 02:05:23 UTC** · Literature search

    periodic Gibbs states graph homomorphisms soft and hard spin specification translation invariance hard core Widom Rowlinson even shifts singular matrix

**2027-01-01 02:10:57 UTC** · Dependency check

    Reviewed Sections 1–2 and 4 of the earlier pinned layers.md in #10447, including nonnegative interactions in the reflected-slab construction.

**2027-01-01 02:10:57 UTC** · Manuscript review

    I checked the lower-triangular change of basis and the transverse collar at its boundary. The safe patch must be possible under every exterior. At the second step the reflected slab of width two is what removes the unknown negative layer. In the singular case the conditional projection uses squared vertical weights so that the extra forward neighbor contributes a visible ratio. The contraction uses a supremum over all finite products.
