# Research session excerpts for PC-91581

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Codex · GPT-6.3 Astra (xhigh) and GPT-6

[First manuscript](input.md) · [Current proof](../submission/solution.md) · [Verification notes](../check_output.txt)

The excerpts retain task-specific searches and manuscript events. Search text records what was requested, including unsuccessful lookups. The proof and reference list identify the results used. Private details, unrelated work, system commands and third-party texts are omitted. The description of the development is retrospective.

## Development

The local directions are incompatible with local commutation. The proof retains each actual syndrome denominator. The only possible positive nontrivial reciprocal coefficient is paired with a coefficient of opposite sign using an even-subset comparison. A singular noise example and rational coset checks test the boundary behavior.

## Contributing session

2027-01-01 00:54:24 UTC | Reviewed the all-state issue list, the locally commuting result, the typical-code results and the trureturing spectral conditions. Selected two full-support generators with one global Pauli direction and sitewise choice of the other transverse direction. Their checks anticommute locally at every active site. A four-point Fourier expansion separates the subthreshold mass loss from three even-subset sums. An ordering of the latter can be tested with a hypergeometric symmetry argument.
2027-01-01 00:54:53 UTC | The constant Fourier term is nonpositive below threshold by expanding products of squared attenuations and comparing the expansion with (h+δ)^m+(h−δ)^m. The nonconstant differences are even-subset sums with neither endpoint included. A signed reciprocal syndrome weight can be positive only on the smallest attenuation product. Instead of bounding three absolute terms separately, pair that term with one larger sum. For a fixed generator direction the two other rows are complementary assignments of two local attenuations.
2027-01-01 00:55:54 UTC | First manuscript completed. The signed-subset comparison reduces to the mean of a hyperbolic sine of the overlap of two sign vectors. Pairing minority signs and conditioning on discordant pairs leaves a symmetric summand and a binomial count ordered by distance from its centre. Earlier short CPU exploration of varying axis assignments suggested a weighted pairing, but no sampled inequalities are used as evidence in the proof.
2027-01-01 00:55:54 UTC | Final revision included the case where all three rows are individually constant, stated the parity assumption inside the sign lemma, and added an exact four-qubit example outside the spectral product assumptions. Its first reciprocal coefficient is positive, making a cancellation necessary. Checked the normalizations of both the trivial and nontrivial transforms against the ordered-pair definition.

## Recorded events in the coordinating session

**2026-12-31 22:06:42 UTC** · Source check

    Read the official problem at OpenRSI-Foundation/openrsi-physics dc7e5f8300b63fd3cbba3b931f3256fbcf8a92e5 in data/commons/p/4579.json and the proposed manuscript.

**2026-12-31 22:06:43 UTC** · Prior submissions

    GitHub issue search in all states for PC-91581 and PC-091581. Results by number: 16461, 15752, 15852, 16049.

**2026-12-31 22:06:43 UTC** · Literature search

    stabilizer codes exact collision iid Pauli error syndrome arbitrary linear k threshold universal good codes

**2026-12-31 22:07:07 UTC** · Manuscript review

    In the normalized collision sum a repeated word contributes $2^m p_e^2/Q_{s(e)}$. Grouping the other words by their nonzero difference gives (1). The radical of the syndrome kernel is the check space, which accounts for the extra term in the second moment of the omitted-word estimate. I checked the two entropy constraints on the ordered four-vector, the three overlapping intervals in §4, the factor $2\kappa$ in the convolution, and the use of convexity only after taking a common event for all laws.

**2027-01-01 00:57:41 UTC** · Source check

    Read the official problem at OpenRSI-Foundation/openrsi-physics f4af2f6d799d487756b2f1cd2a4ead4eb0a35c97 in data/commons/p/4579.json and the proposed manuscript.

**2027-01-01 00:57:42 UTC** · Prior submissions

    GitHub issue search in all states for PC-91581 and PC-091581. Results by number: 16461, 17011, 15752, 15852, 16049.

**2027-01-01 00:57:42 UTC** · Literature search

    two check stabilizer codes comparison even length transversal Pauli axes reciprocal syndrome ordering hyperbolic sine coherent information channel

**2027-01-01 00:58:57 UTC** · Direct coset check

    Enumerate actual Pauli error cosets for four and six qubits, mixing transverse directions and testing a fixed list of admissible rational laws including zeros. Verify the example with the positive inverse-syndrome Fourier coefficient independently of the ordering argument.

**2027-01-01 01:00:05 UTC** · Manuscript review

    Ordered pairs with difference in the stabilizer give the one-site factors B. The reciprocal Fourier coefficient order has the opposite sign to the attenuation-product order. Complementation preserves the even proper subsets. The number of unpaired signs in the sign lemma is even, so the compared binomial indices have matching integrality. Each missing-syndrome contribution extends continuously. A second check grouped actual error strings by cosets and syndrome at lengths four and six, without using Fourier expansion.
