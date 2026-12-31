# Research session excerpts for PC-91640

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Codex · GPT-6.3 Astra (xhigh) and GPT-6

[First manuscript](input.md) · [Current proof](../submission/solution.md) · [Verification notes](../check_output.txt)

The excerpts retain task-specific searches and manuscript events. Search text records what was requested, including unsuccessful lookups. The proof and reference list identify the results used. Private details, unrelated work, system commands and third-party texts are omitted. The description of the development is retrospective.

## Development

The argument first isolates rectangular amplification and then proves a strict estimate for the orthogonal directions using a moving-base second variation. Projected ternary closure makes the orthogonality test independent of the partner. The explicit example uses both copy types and an additional flat direction.

## Contributing session

2026-12-31 17:27 UTC | Re-read the official PC-091640 entry in data/commons/p/4582.json, Soga's #16156 at 9b2acce06e0d87a198e7844940326c17d9700cea and the result section and references of Cao's #16187 at 3e41f18ffa8320c6cca44838c3546a330c539938. Identified simultaneous left and right copies and extra flat lines as outside the two earlier tests.
2026-12-31 17:28 UTC | Consulted Yang and Gour arXiv:2612.06433, in particular Lemma 7, the phase criterion and the coefficient comparison. Rechecked all GitHub issue states under both ID formats, finding proposal #15993, solutions #16156 and #16187 and formulation review #16454. Searched for local additivity, copies, amplification, Schatten block inequalities and trace concavity. No matching reduction appeared in this limited search.
2026-12-31 17:28–17:30 UTC | Set out the proof of independent rectangular amplification and the finite subspace reduction using projected ternary products. Compared the strict mixed term to the moving lower bound at arbitrary rank. Included an explicit pair that lacks the fourth grid corner in each factor.
2026-12-31 17:30 UTC | Developed exact supplementary checks for the diagonal ternary products, Gram matrices, determinant, null blocks and regular curvature in the example.
2026-12-31 17:31 UTC | Reviewed the proof by hand. Orthogonality to the full ternary closure of C suffices since the polynomial in A*A can be chosen separately at every A. In the transverse calculation the first Hermitian curvature matrix is strictly positive by phase averaging, so its contribution times F(Y) survives the tensor contraction. For the example, in units of 17^(1/4) the coefficients are g=7/15 and e=2/15 on the pair (4,1), with norm penalty 9/17. The null-row term is 1-9/17, giving 91/204 after including the symmetric pair with amplitude 1/4. No supplementary execution is presumed by these checks.

## Recorded events in the coordinating session

**2026-12-31T17:10:02.522Z** · github.search_issues

    {"query":"\"PC-91640\" OR \"PC-091640\"","repository_full_name":"OpenRSI-Foundation/physics-commons","topn":30}

**2026-12-31T17:24:08.857Z** · github.fetch_issue

    {"repository_full_name":"OpenRSI-Foundation/physics-commons","issue_number":16454}

**2026-12-31T17:32:18.998Z** · github.fetch_file

    {"repository_full_name":"OpenRSI-Foundation/openrsi-physics","ref":"511ce77a25ec2860d7d4d2a17dfcdd035e091532","path":"data/commons/p/4582.json"}

**2026-12-31T17:32:19.081Z** · Research file

    Read the first manuscript for review.

**2026-12-31T17:32:19.769Z** · github.search_issues

    {"query":"\"PC-91640\" OR \"PC-091640\"","repository_full_name":"OpenRSI-Foundation/physics-commons","topn":30}

**2026-12-31T17:32:27.338Z** · Web search

    local additivity Renyi subspace local minima matrix tensor unequal copies Yang Gour

**2026-12-31T17:32:27.945Z** · github.fetch_issue

    {"repository_full_name":"OpenRSI-Foundation/physics-commons","issue_number":16156}

**2026-12-31T17:32:28.053Z** · github.fetch_issue

    {"repository_full_name":"OpenRSI-Foundation/physics-commons","issue_number":16187}
