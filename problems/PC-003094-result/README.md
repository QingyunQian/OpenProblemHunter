# [PC-3094 · Scalar modular localization, exterior equalizers and ambiguity of the Fock identification](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3094)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

**Partial result.** Partial result. The abstract state axioms reformulate algebraic closure and locality. In the massive neutral scalar case I specify the one-particle localization by modular theory, assuming a compatible bosonic Fock identification and the antiunitary wedge reflections.

The real exterior test vectors can be generated from wedge boosts and reflections by the Brunetti–Guido–Longo construction before testing the states. A two-column argument identifies the full exterior equalizer. The quadrature test is exactly vacuum restriction to the corresponding Weyl algebra. I give an explicit obstruction to uniqueness on a given Hilbert space. Flipping just the two-particle sector fixes the vacuum and the Poincaré representation, even the one-particle vectors, but changes the localized-state family as detected by an exterior second moment.

I withdraw the claim of a general reconstruction. Axioms 2 and 3 express the desired operator properties in preparation language. The scalar implementation still assumes Fock kinematics. A canonical prescription from a bare representation and vacuum, or independent physical axioms selecting one, is unresolved.

## Reading and replication

[Proof](proof.md) · [Response to the review](revision.md) · [Research log](log.md)

In this directory use Python 3 with the standard library. Run each command separately.

```sh
python3 -IB check.py
python3 -IB revision_check.py
```

[Original test output](output.txt) · [New output](revision_output.txt)

The first script is retained for its original examples. The second tests the revised argument. Neither numerical test by itself proves a general statement.

## References

[Problem and definitions](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3094) · [Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3094) · [arXiv 2610.30473](https://arxiv.org/abs/2610.30473) · [arXiv 2108.01257](https://arxiv.org/abs/2108.01257)

[Brunetti, Guido and Longo, Modular localization and Wigner particles, Sections 2–3, especially Remark 3.6](https://arxiv.org/abs/math-ph/0203021)
