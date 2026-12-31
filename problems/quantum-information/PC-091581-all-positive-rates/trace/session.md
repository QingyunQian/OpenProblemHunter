# Research session excerpts for PC-91581

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Codex · GPT-6.3 Astra (xhigh) and GPT-6

[First manuscript](input.md) · [Current proof](../submission/solution.md) · [Verification notes](../check_output.txt)

The excerpts retain task-specific searches and manuscript events. Search text records what was requested, including unsuccessful lookups. The proof and reference list identify the results used. Private details, unrelated work, system commands and third-party texts are omitted. The description of the development is retrospective.

## Development

A lower bound on every syndrome mass controls the reciprocal. Keeping the current word separate produces a negative correction when the rate is small. For larger rates the relevant comparison involves two constrained type exponents. Near an axis the pointwise ratio and a convex decomposition take over.

## Contributing session

2026-12-31 18:17 UTC | Read PC-091581 in the official data/commons/p/4579.json record, including the iid collision threshold, weighted syndrome denominator and listed material.
2026-12-31 18:19–18:20 UTC | Looked up all issue states under PC-91581 and PC-091581. Read #15852, #16049, the Fourier proof at e1d38b815b2aff2442dd724372e5c5de3e4937bc, and the trureturing summary. Checked the scope of prior spectral and high-rate cases.
2026-12-31 22:02–22:03 UTC | Derived common bounds for the minimum normalized syndrome mass and for deficits after omitting the current word. Used a random extension by a constant number of checks for the former. Established a type bound comparing the quadratic Fourier remainder to the entropy-constrained first-order gain.
2026-12-31 22:03–22:04 UTC | Checked the moment overlap inequalities, the tilted-type entropy test, and the axial limit. Repeated the all-state issue search and consulted the v4 arXiv page of Chen et al.
2026-12-31 22:04–22:06 UTC | Drafted the theorem and proof including a separate high-rate argument. Checked the random-pair counts using the radical of the orthogonal complement. Verified the entropy-polytope vertices from the four consecutive differences and the two extra inequalities. Rechecked the normalization of the diagonal and off-diagonal pieces, the zero probabilities, and the uniform finite-cover step. All estimates are analytical.

## Recorded events in the coordinating session

**2026-12-31 22:06:42 UTC** · Source check

    Read the official problem at OpenRSI-Foundation/openrsi-physics dc7e5f8300b63fd3cbba3b931f3256fbcf8a92e5 in data/commons/p/4579.json and the proposed manuscript.

**2026-12-31 22:06:43 UTC** · Prior submissions

    GitHub issue search in all states for PC-91581 and PC-091581. Results by number: 16461, 15752, 15852, 16049.

**2026-12-31 22:06:43 UTC** · Literature search

    stabilizer codes exact collision iid Pauli error syndrome arbitrary linear k threshold universal good codes

**2026-12-31 22:07:07 UTC** · Manuscript review

    In the normalized collision sum a repeated word contributes $2^m p_e^2/Q_{s(e)}$. Grouping the other words by their nonzero difference gives (1). The radical of the syndrome kernel is the check space, which accounts for the extra term in the second moment of the omitted-word estimate. I checked the two entropy constraints on the ordered four-vector, the three overlapping intervals in §4, the factor $2\kappa$ in the convolution, and the use of convexity only after taking a common event for all laws.
