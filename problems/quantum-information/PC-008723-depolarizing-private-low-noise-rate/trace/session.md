# Research session excerpts for PC-8723

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Codex · GPT-6.3 Astra (xhigh) and GPT-6

[First manuscript](input.md) · [Current proof](../submission/solution.md) · [Verification notes](../check_output.txt)

The excerpts retain task-specific searches and manuscript events. Search text records what was requested, including unsuccessful lookups. The proof and reference list identify the results used. Private details, unrelated work, system commands and third-party texts are omitted. The description of the development is retrospective.

## Development

The argument first makes the environment-overlap bound uniform up to a growing cutoff. Two explicit record choices provide lower bounds, one for the regularized rate and one at block lengths proportional to log(1/p) divided by log log(1/p). The Pauli convention and conversion to bits are stated in the theorem.

## Contributing session

2026-12-31 17:49 UTC | Consulted official PC-008723 in data/commons/p/436.json and searched all issue states for PC-8723 and PC-008723. Read the status of #8269 and #3032. Searched for updated qubit depolarizing capacity bounds in the total Pauli error convention.
2026-12-31 17:49–17:50 UTC | Read Bhalerao et al. arXiv:2612.22841, Theorem 1 and Proposition 4. Examined Section VII, particularly the relation to the complementary channel, fixed-block purification argument and superposition of error operators.
2026-12-31 17:50–17:51 UTC | Derived the excitation-count version of the construction and bounds on the norm of the one-site eigenvector expansion. Compared the coefficient cost of a binary record with a one-excitation record and derived the uniform Bloch-overlap upper estimate.
2026-12-31 17:51–17:52 UTC | Checked the arXiv abstract and authors, repeated literature searches on low-noise rates and growing block lengths, and rechecked issue states including PC-08723. No explicit bound at the stated scale appeared in these records.
2026-12-31 17:52–17:53 UTC | Wrote the quantitative lower bound on the private rate and the uniform estimates on restricted block lengths. Kept the exact quantum-capacity statement of Bhalerao et al. separate from the private-rate estimate.
2026-12-31 17:54 UTC | Prepared a supplementary rational check of the fixed-excitation expansion, two record conventions and projection costs. Reviewed the orders by hand. With r approximately L ln L the log normalization is at most (1+o(1)) r ln L, whereas the log cost of the binary record is O(L ln r). The squared Pauli coefficients from the lowering terms total n/2 and the other one-site terms contribute o(n), giving a distinguishing probability asymptotic to 2rp/3. In the short construction r is asymptotic to alpha L/(3 ln L), and dividing the cost coefficient 2+3/alpha by 1/3 gives 6+9/alpha.

## Recorded events in the coordinating session

**2026-12-31T17:56:10.344Z** · github.fetch_file

    {"repository_full_name":"OpenRSI-Foundation/openrsi-physics","ref":"511ce77a25ec2860d7d4d2a17dfcdd035e091532","path":"data/commons/p/436.json"}

**2026-12-31T17:56:10.429Z** · Research file

    Read the first manuscript for review.

**2026-12-31T17:56:11.115Z** · github.search_issues

    {"query":"\"PC-8723\" OR \"PC-008723\"","repository_full_name":"OpenRSI-Foundation/physics-commons","topn":30}

**2026-12-31T17:56:18.634Z** · Web search

    private quantum depolarizing channel capacity difference 2612.22841 fixed block length low noise 2026
