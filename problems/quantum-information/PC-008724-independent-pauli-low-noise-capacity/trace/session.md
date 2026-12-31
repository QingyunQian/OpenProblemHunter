# Research session excerpts for PC-8724

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Codex · GPT-6.3 Astra (xhigh) and GPT-6

[First manuscript](input.md) · [Current proof](../submission/solution.md) · [Verification notes](../check_output.txt)

The excerpts retain task-specific searches and manuscript events. Search text records what was requested, including unsuccessful lookups. The proof and reference list identify the results used. Private details, unrelated work, system commands and third-party texts are omitted. The description of the development is retrospective.

## Development

The proof uses the weighted method of Appendix A of Bhalerao et al. with different weights for the single-flip and double-flip directions. It verifies a uniform inequality over the full Bloch simplex, then transfers this to every block length. The endpoint is compared with both previous sufficient conditions.

## Contributing session

2026-12-31 17:54 UTC | Consulted official PC-008724 in data/commons/p/436.json, searched all GitHub issue states using both common ID variants and examined #3258 and #3299. Confirmed that independent X and Z flips give a nonzero Y probability.
2026-12-31 17:54–17:55 UTC | Read Bhalerao et al. arXiv:2612.22841 §IV, especially Lemmas 6–9 and the Pauli comparison. Searched for equal-rate and unequal-rate independent Pauli results using the newer low-noise theorem. The larger explicit range in Theorem 1 concerns isotropic depolarization.
2026-12-31 17:56 UTC | Rechecked GitHub issue states including the five-digit ID format. Verified the general low-noise threshold in Theorem 2 of arXiv:2612.22841. No publication establishing the stated entire independent-error rectangle was found in this limited search.
2026-12-31 17:56–17:57 UTC | Wrote the anisotropic quadratic comparison with two weights 0.425 on the single-flip axes and 0.15 on the double-flip axis. Included the conditional positive-test argument for products and the typical-subspace transfer for fixed arbitrary inputs.
2026-12-31 17:57 UTC | Reviewed the margins by hand. The endpoint square 0.108864 is below 0.33 squared. The lower directional coefficients 0.3115 and 0.1068 are below 0.33 times 0.944 and 0.12 times 0.891136 respectively. Substituting the rational constants in the two homogeneous linear coefficients gives 0.00643225 and 0.00130624, with both quadratic diagonal coefficients above 0.0008 and the mixed coefficient above 0.004. Prepared the independent exact-fraction check.
2026-12-31 17:58 UTC | Read the explicit independent XZ threshold statement of Ahmed et al. arXiv:2612.35474. Added that distinction to the manuscript. Rechecked the product proof. The larger receiver weights sum to one, all products of conditional squared tests use positive operators on the other sites, and the projected joint state enters the comparison before normalization. The typical projection perturbation changes the complementary relative entropy by o(N) on N copies of a fixed block.
2026-12-31 17:58–17:59 UTC | Expanded the search to other Pauli and thermal-channel IDs. The related #3647 identified Appendix A of arXiv:2612.22841, which already treats unequal Pauli coefficients. Read (A1)–(A13) and compared its total-error cutoff 0.0444 to the new 0.055216 corner. Reframed the contribution as a new rectangle and explicit rational certificate within the established weighted criterion. Checked the one-use result #4332 and thermal special case #4014 as well.

## Recorded events in the coordinating session

**2026-12-31T17:56:10.344Z** · github.fetch_file

    {"repository_full_name":"OpenRSI-Foundation/openrsi-physics","ref":"511ce77a25ec2860d7d4d2a17dfcdd035e091532","path":"data/commons/p/436.json"}

**2026-12-31T17:57:48.551Z** · Research file

    Read the first manuscript for review.

**2026-12-31T17:57:49.352Z** · github.search_issues

    {"query":"\"PC-8724\" OR \"PC-008724\"","repository_full_name":"OpenRSI-Foundation/physics-commons","topn":30}

**2026-12-31T17:57:55.050Z** · Web search

    XZ Pauli independent error BB84 channel quantum capacity low noise 2612.22841 conjecture 2026

**2026-12-31T17:57:56.324Z** · github.fetch_issue

    {"repository_full_name":"OpenRSI-Foundation/physics-commons","issue_number":3299}

**2026-12-31T17:57:56.393Z** · github.fetch_issue

    {"repository_full_name":"OpenRSI-Foundation/physics-commons","issue_number":3258}

**2026-12-31T17:58:24.735Z** · Web findInPage

    'independent' in https://arxiv.org/pdf/2612.22841

**2026-12-31T17:58:54.144Z** · Research file

    Read the first manuscript for review.

**2026-12-31T17:59:03.213Z** · Web findInPage

    'independent' in https://arxiv.org/pdf/2612.35474

**2026-12-31T17:59:40.963Z** · Research file

    Read the first manuscript for review.

**2026-12-31T17:59:56.739Z** · github.fetch_issue

    {"repository_full_name":"OpenRSI-Foundation/physics-commons","issue_number":4014}

**2026-12-31T17:59:56.978Z** · github.fetch_issue

    {"repository_full_name":"OpenRSI-Foundation/physics-commons","issue_number":3647}

**2026-12-31T17:59:57.048Z** · github.fetch_issue

    {"repository_full_name":"OpenRSI-Foundation/physics-commons","issue_number":4332}
