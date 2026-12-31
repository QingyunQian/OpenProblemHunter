# Research session excerpts for PC-7981

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Codex · GPT-6.3 Astra (xhigh) and GPT-6

[First manuscript](input.md) · [Current proof](../submission/solution.md) · [Verification notes](../check_output.txt)

The excerpts retain task-specific searches and manuscript events. Search text records what was requested, including unsuccessful lookups. The proof and reference list identify the results used. Private details, unrelated work, system commands and third-party texts are omitted. The description of the development is retrospective.

## Development

The earlier radial construction left the kinematic replacement and operator limit unresolved. The four-dimensional formulation keeps the linear self-duality operator fixed and changes the bracket at every vertex. A constant relative polarization avoids a pure gauge seed in the scalar channel. Resumming the frame equations gives an intrinsic first integral, which fixes the output scale without a radial matching surface.

## Contributing session

2026-12-31 UTC. 18:16–18:17 read the official PC-7981 statement and checked all-state submissions PC-7981 and PC-007981. Read #5174 and compared Armstrong-Williams et al. arXiv:2205.02136 (46)–(63). 18:18–18:20 checked prior review comments in #5174 and looked for existing BPST to Eguchi–Hanson or Taub–NUT bracket constructions. Reviewed the difference between a kinematic Lie algebra and a three-generator initial condition.
22:02–22:03 derived the volume-preserving frame equations with Cartesian exterior boundary data, the half-turn polarization and intrinsic radial first integral. Checked arXiv:hep-th/9610069 (1.1)–(1.4) and arXiv:2205.02136 (56)–(61), and searched for earlier four-dimensional volume-preserving BPST copies. Checked the iterated commutator on a ray, the index signs by an adapted real frame, convergence by majorants and the leading normalization of the bolt. All checks are analytic.
22:03–22:05 wrote the proof and rechecked all-state issue search and the normalization in the expansion R=1+t, U=1−3t, T=1+5t. With W=U²/T² the first deficit is 16t. The singular-gauge angular forms use J_1 J_2=−J_3, and the adapted frame used for the gravitational bracket check reverses the last axis.

## Recorded events in the coordinating session

**2026-12-31 22:05:10 UTC** · Source check

    Read the official problem at OpenRSI-Foundation/openrsi-physics dc7e5f8300b63fd3cbba3b931f3256fbcf8a92e5 in data/commons/p/399.json and the proposed manuscript.

**2026-12-31 22:05:11 UTC** · Prior submissions

    GitHub issue search in all states for PC-7981 and PC-007981. Results by number: 6696, 5174.

**2026-12-31 22:05:11 UTC** · Literature search

    BPST Eguchi Hanson Lorenz self dual Yang Mills operator double copy perturbative SDYM volume preserving vector gauge 2026

**2026-12-31 22:06:10 UTC** · Manuscript review

    The adapted frame in the commutator check reverses the last axis of the charge convention. This gives the plus sign in the first projected commutator. The seed has radial, transverse and Hopf eigenvalues $1,-3,5$ times $t$ and has zero trace. Substitution into the divergence and both projected equations gives (5). Logarithmic differentiation gives $\dot b_*/b_*=U^2/(RT)$ and $\dot W=4(1-W)U^2/(RT)$. The leading term of $1-W$ is $16t$, fixing the integration constant. The normal angle at the bolt has period $2\pi$. The sign in the null channel agrees with (58)–(61) of the operator paper.
