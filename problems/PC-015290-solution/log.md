# PC-15290 · Research log

I checked the precise two-proof theorem and compared the gate and input restrictions in the earlier sparse separable construction. The path-code note gives local stabilizers and exact logical controls. The next notes separate the small history scale from the allowed leakage and specify the binary promise bounds. The final audit checks gates across the proposed partition, illegal clock components and rounding. All estimates are analytic.

**Strengthening to two-local terms.** I revisited the locality restriction separately. The new construction uses a global singlet per proof, a product-basis form of gate verification and two idle clock lists. A first difficulty is how to enter the active list without a large verification cost. A sequence of small rotations transfers all labels, with the first constraint attenuating the head discrepancy. For soundness I used probability flow across a five-bit cut to get the required scale. This avoids dividing the product approximation by the small tail amplitude.

I verified the needed exchange algebras by exact finite field rank calculations. A second script checks a two-bit verifier matrix, every partial transfer in that example, the cut geometry and small conditional commutator identities. The general reduction, including all intermediate gates and finite input precision, is in [two-local.md](two-local.md).

[Research records](trace/activity.jsonl) · [Scope and omissions](trace/manifest.json)

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
