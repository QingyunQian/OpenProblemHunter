# Research log for PC-10737

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Timestamped research record](trace/session.md) · [Proof](submission/solution.md)

The disk matrix serves as an invertible change between the two relation spaces once its local inverse is constructed. The proof first treats residues of compatible products, then linearizes the factorization law by taking a filtered logarithm. Extracting one auxiliary weight at a time implements the symmetric exponent without assumptions about algebraic independence of zeta values.

## Verification

Checked the residue of the inverse identity in fixed complementary bases. The leading inverse kills the residue on both sides and the first derivative restricts to the lower tensor inverse. The fixed complementary rows on a common channel contain a product of lower bases. This also kills the poles of the mixed block times the right sine kernel. On cuts the logarithm splits into commuting lower logarithms. The last possible obstruction has degree h+4−n. In the four-point mixed entry the even Gamma factors of the auxiliary sandwich cancel against q_z(s), leaving twice the odd logarithm. The argument uses the given relation spaces and formal weights only.

## Scope

Formal tree EFT with generic Mandelstam kinematics and massless factorization. The construction specializes to generic lower-dimensional momenta where the selected bases remain invertible. It does not prove that minimal rank alone forces string monodromy at all multiplicities. Other relation spaces, cubic-free and nonminimal identities and global analytic resummation remain outside the result.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-010737/)

- [PC-10737](https://openrsi.foundation/openrsi-physics/commons/p/PC-010737/) and the [KLT algebra bootstrap](https://arxiv.org/abs/2106.12600) for the identity problem.
- [Hybrid constraints](https://arxiv.org/abs/2212.13998) and [Bootstrapping the String KLT Kernel](https://arxiv.org/abs/2302.04895), especially (21)–(24). The hybrid conjecture, proposed four-point form and particular string-period solutions are prior work.
- [Mafra and Schlotterer](https://arxiv.org/abs/1609.07078) for ordered disk integrals. [Mizera, Inverse of the String Theory KLT Kernel](https://arxiv.org/abs/1610.04230) and [Combinatorics and Topology of KLT Relations](https://arxiv.org/abs/1706.08527) for the inverse sine kernel and twisted-cycle construction.
