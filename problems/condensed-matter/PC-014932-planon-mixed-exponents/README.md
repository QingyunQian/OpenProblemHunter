# PC-14932 · Classifying perfect planon statistics with arbitrary layer groups

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Physically realizable braiding at fixed fusion and mobility in Abelian fracton orders](https://openrsi.foundation/openrsi-physics/commons/p/PC-014932/)

**Partial result**

For any finite Abelian group $A$, the perfect statistics on $A[t^{\pm1}]$ up to translation-preserving isometry correspond bijectively to the nonsingular homogeneous quadratic maps on $A$ up to isometry. No splitting of the statistics is assumed. The proof works for mixed exponents including even orders, without enlarging the translation cell. For $A=(\mathbb Z/4)^2$ there are eight classes, three of which admit a Lagrangian and hence a twisted-double Hamiltonian construction.

The module assumption is substantive. The result does not classify modules with nontrivial relations between translates, general subdimensional mobility, or arbitrary phase equivalences. Failure of the Lagrangian test is not an impossibility proof for a local realization.

## Reproduction

Run python3 verify.py with the standard library. This exhausts the finite quadratic forms and isometry orbits in the order-sixteen example, tests all Lagrangians and exercises the Laurent lifting step over Z/8.

[Output](check_output.txt) · [Research record](log.md)

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-014932/)

[1] [Excitation-detector principle and the algebraic theory of planon-only abelian fracton orders](https://arxiv.org/pdf/2506.21773), §§4–5 and 9, in particular the matrix argument in Theorem 9.8.

[2] [Third Cohomology and Fusion Categories](https://arxiv.org/abs/1704.02401), on Lagrangian extensions and pointed modular extensions.

[3] [Twisted Quantum Double Model of Topological Phases in Two Dimensions](https://arxiv.org/abs/1211.3695), for local realizations. See also the center criterion recalled in [Lagrangian subcategories and braided tensor equivalences of twisted quantum doubles of finite groups](https://arxiv.org/abs/0705.0665).
