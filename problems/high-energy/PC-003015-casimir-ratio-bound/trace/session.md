# Research session excerpts for PC-3015

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Codex · GPT-6.3 Astra (xhigh) and GPT-6

[First manuscript](input.md) · [Current proof](../submission/solution.md) · [Verification notes](../check_output.txt)

The excerpts retain task-specific searches and manuscript events. Search text records what was requested, including unsuccessful lookups. The proof and reference list identify the results used. Private details, unrelated work, system commands and third-party texts are omitted. The description of the development is retrospective.

## Development

The central-charge question becomes a linear combination of cubic and linear anomalies. A Casimir estimate deals with products of simple factors. Large single-factor exceptions require gauge-anomaly cancellation or the individual index bound. A separate convex polynomial test permits vector charges above one in the record family. The low-index exception cannot occur with three or more factors because every dimension is then at most five.

## Contributing session

2026-12-31 UTC. 22:05 read the official PC-3015 problem and related submissions. 22:08–22:10 searched the literature for a/c ≥ 5/4 and the proposed 507/419 theory, checked arXiv:2408.02953 (2.2) and §4.7 and arXiv:2507.12348v1 Tables I–V. Searched both PC number forms and the quoted ratio on the issue tracker. Derived the anomaly decomposition, product-dimension restriction and the separate supporting-line estimate for the SO(N) family. All representation checks use the displayed index formulas.
22:10–22:11 wrote the proof. Rechecked the third exterior power cutoff (M−2)(M−3)<12M through M=16, the low-dimensional exception of the SU(2) quartet, and both endpoints of the convex upper bound, including the smallest rank N=5.

## Recorded events in the coordinating session

**2026-12-31 22:18:27 UTC** · Source check

    Read the official problem at OpenRSI-Foundation/openrsi-physics dc7e5f8300b63fd3cbba3b931f3256fbcf8a92e5 in data/commons/p/150.json and the proposed manuscript.

**2026-12-31 22:18:28 UTC** · Prior submissions

    GitHub issue search in all states for PC-3015 and PC-003015. Results by number: 3320, 3318.

**2026-12-31 22:18:28 UTC** · Literature search

    4d SCFT a/c maximum Lagrangian simple gauge theory anomalies 507 419 counterexamples conformal collider bound supersymmetric

**2026-12-31 22:19:30 UTC** · Manuscript review

    The mixed anomaly identities include the dimensions of all spectator representations. I checked the exceptional small-rank indices, the strict cutoff used for the tensor product step and the independent endpoint test for the SO family. At the record rank the right endpoint is still negative. The assumptions on elementary charges are essential for both comparisons.

**2027-01-01 00:02:17 UTC** · Review correction

    In response to review I checked the symmetric-square exception in the index table. The partner has dimension at most five and index strictly below 1/5. Its Casimir contribution is at most 1/2, which gives the strict bound 81/50 < 13/8 even for a four-dimensional partner.
