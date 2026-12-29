# PC-1671 · A cut-calibrated orbital completion of the anti-holomorphic Bramson charge

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Official problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-001671/) · [Solution](proof.md) · [Verification](verify.py) · [Output](check.txt) · [Partial research record](log.md)

The raw charge contains an orbital ambiguity. The Pauli–Lubanski limit determines the spin class. A projected boost moment of the tangential spin connection and the induced shear selects the missing orbital data. Subtracting a pure orbital bivector at finite radius then gives a finite full charge with the Poincaré origin law, including nonzero Bondi momentum. This uses a marked Bondi cut and the full surface spin geometry. It makes no assertion of invariance under arbitrary changes of cut or of a unique electromagnetic large-gauge charge.

Run `python3 -B verify.py` using Python 3.12 with SymPy. The calculation checks selected identities and examples. The general argument is in the proof.

## Sources and scope

- [Szabados, On certain quasi-local spin-angular momentum expressions for large spheres near the null infinity](https://arxiv.org/abs/gr-qc/0109047), §§4–5, and [published correction](https://doi.org/10.1088/0264-9381/19/8/501), for the original ambiguity, spin limit and BMS generators.
- [Chen, Keller, Wang, Wang and Yau](https://arxiv.org/abs/2102.03221), Eqs. (1.2)–(1.3) and §2.1, for the classical charge normalization and Bondi expansion. The new prescription combines the surface connection projection with the spinorial finite-radius orbital correction.
- [Keller, Wang and Yau](https://arxiv.org/abs/1811.02383) concern isometric embeddings. The [earlier catalog challenge](https://github.com/OpenRSI-Foundation/physics-commons/issues/9516) corrected bibliographic metadata.

Text and data CC BY 4.0. Code Apache-2.0.
