# Research session excerpts for PC-91626

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Codex · GPT-6.3 Astra (xhigh) and GPT-6

[First manuscript](input.md) · [Current proof](../submission/solution.md) · [Verification notes](../check_output.txt)

The excerpts retain task-specific searches and manuscript events. Search text records what was requested, including unsuccessful lookups. The proof and reference list identify the results used. Private details, unrelated work, system commands and third-party texts are omitted. The description of the development is retrospective.

## Development

I compared the two prior deterministic approximations with the question about random dimension. The tree edge inequality holds uniformly in the auxiliary size. The interpolation estimate freezes the auxiliary coefficients while varying the sampling dimension. Concentration and a covering argument then make the matrix test bound simultaneous, including tests selected from the observed triple. The two directions of transfer of a parent use different approximations.

## Contributing session

2026-12-31 17:06–17:08 UTC | Examined accepted proposal #15711 and searched all GitHub issue states for PC-91626. Read #16075 and #16112, then their pinned proof.md files, versions 81ac484e65387040d45b3954b29558f7016a1644 and 6408e2d8de73c7dea896291493a511ca6a2cb635.
2026-12-31 17:08–17:09 UTC | Checked the weighted tree model and compared Pauli tests with the constrained word kernels. Searched random measurements, operator-weighted adjacency, quantitative Haar convergence and the Akemann–Ostrand literature.
2026-12-31 17:09–17:11 UTC | Read Chen et al. on rational moments and interpolation, Collins and Male Thm. 1.4, Collins et al. Thm. 4.3 and the product Haar concentration statement. Read official data/commons/p/4581.json showing both earlier solutions. No estimate in the random dimension or sub-square-root test threshold was found in these records.
2026-12-31 17:12 UTC | Rechecked all-state GitHub matches and drafted the random transfer bound and the matrix-test theorem. Separated the role of deterministic ball radii from physical dimension.
2026-12-31 17:27 UTC | Re-read the complete proof independently of the optional script. For the edge inequality, multiplying by 2x+1/3 leaves 4(x-1/3)^2. The two Markov steps give a factor D_0^4/h^2 of order q^16. For the net argument, r at most sqrt(d) and m of order d^(1/64) log d make the single-test failure O(d^(-1/4) log^16 d). For transfer of the lower certificate, the coefficient size is one and the additional logarithms give O(d^(-3/4) log^64 d). The upper certificate needs traces up to 2n+1, including the extra distinguished letter. No execution of the supplementary checks is claimed in this review.

## Recorded events in the coordinating session

**2026-12-31T17:15:01.284Z** · github.fetch_file

    {"repository_full_name":"OpenRSI-Foundation/openrsi-physics","ref":"511ce77a25ec2860d7d4d2a17dfcdd035e091532","path":"data/commons/p/4581.json"}

**2026-12-31T17:15:01.368Z** · Research file

    Read the first manuscript for review.

**2026-12-31T17:15:02.189Z** · github.search_issues

    {"query":"\"PC-91626\" OR \"PC-091626\"","repository_full_name":"OpenRSI-Foundation/physics-commons","topn":30}

**2026-12-31T17:15:06.274Z** · Web search

    joint measurability random projections free group spectral gap random reflections Borel
