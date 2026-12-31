# Research session excerpts for PC-10737

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Codex · GPT-6.3 Astra (xhigh) and GPT-6

[First manuscript](input.md) · [Current proof](../submission/solution.md) · [Verification notes](../check_output.txt)

The excerpts retain task-specific searches and manuscript events. Search text records what was requested, including unsuccessful lookups. The proof and reference list identify the results used. Private details, unrelated work, system commands and third-party texts are omitted. The description of the development is retrospective.

## Development

The disk matrix serves as an invertible change between the two relation spaces once its local inverse is constructed. The proof first treats residues of compatible products, then linearizes the factorization law by taking a filtered logarithm. Extracting one auxiliary weight at a time implements the symmetric exponent without assumptions about algebraic independence of zeta values.

## Contributing session

2026-12-31 UTC. 22:32 read PC-10737 and checked the issue tracker across all states under both spellings. 22:35 compared the four-point conjecture (2302.04895, equations 21–24) and finite-order hybrid constraints with the known Z-theory disk amplitudes.
22:35–22:36 reviewed 1609.07078, 1610.04230 and 1706.08527 for the two gluing inputs. Derived the residue-of-inverse identity, the logarithmic linearization and the weight cutoff from the degrees of the KK and BCJ violations.
22:36–22:37 wrote the all-multiplicity construction. Rechecked complementary-basis support including the anchor cases, the absence of poles in the formal inverse, the last contact-free BCJ check and the beta-integral normalization of the arbitrary odd coefficients. The classification keeps the monodromy spaces fixed.

## Recorded events in the coordinating session

**2026-12-31 22:38:15 UTC** · Source check

    Read the official problem at OpenRSI-Foundation/openrsi-physics dc7e5f8300b63fd3cbba3b931f3256fbcf8a92e5 in data/commons/p/536.json and the proposed manuscript.

**2026-12-31 22:38:16 UTC** · Prior submissions

    GitHub issue search in all states for PC-10737 and PC-010737. Results by number: none.

**2026-12-31 22:38:16 UTC** · Literature search

    all multiplicity hybrid double copy KLT kernels Wilson coefficients log crossing monodromy bootstrap 2302.04895

**2026-12-31 22:39:28 UTC** · Manuscript review

    Checked the residue of the inverse identity in fixed complementary bases. The leading inverse kills the residue on both sides and the first derivative restricts to the lower tensor inverse. The fixed complementary rows on a common channel contain a product of lower bases. This also kills the poles of the mixed block times the right sine kernel. On cuts the logarithm splits into commuting lower logarithms. The last possible obstruction has degree h+4−n. In the four-point mixed entry the even Gamma factors of the auxiliary sandwich cancel against q_z(s), leaving twice the odd logarithm. The argument uses the given relation spaces and formal weights only.
