# PC-10733 · A double copy of open gluon numerators with a spin-connection background

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Official problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-010733/) · [Solution](proof.md) · [Verification](verify.py) · [Output](check.txt) · [Partial research record](log.md)

Two marked three-gluon symbols and two four-gluon contacts generate the Einstein interaction via an algebraic sewing rule. The exact graviton line on any Einstein background comes from a projected, shifted mixed-colour gluon resolvent. An AdS four-dimensional cubic boundary coefficient agrees with a separate metric calculation. This is a graph-level hybrid prescription with specified off-shell data and gauge completion. Unknown matter response cannot be determined from a metric alone.

Run `python3 -B verify.py` using Python 3.12 with SymPy. The calculation checks selected identities and examples. The general argument is in the proof.

## Sources and scope

* [Snowmass white paper on the double copy](https://arxiv.org/abs/2204.06547) sets out the curved-background question. [Ilderton and Lindved on arbitrary backgrounds](https://arxiv.org/abs/2405.10016), [their coherent-state construction](https://arxiv.org/abs/2505.16852) and [Adamo and Klisch on twistor KLT](https://arxiv.org/abs/2406.04539) give different background and amplitude prescriptions.
* [Cheung and Mangan, Covariant color-kinematics duality](https://arxiv.org/abs/2108.02276) includes the spin-connection/curvature identification. [Witzany, Einstein gravity as a theory with a SL(2,C) connection double copy](https://arxiv.org/abs/2109.14607) studies decomposition of the tetradic Palatini action. Neither the Palatini identity nor the interpretation of the frame connection as a gauge field is claimed as new.
* [Maldacena and Pimentel on graviton three-point functions](https://arxiv.org/abs/1104.2846) gives background for the cubic check. The specific polarizations, paired contractions and metric comparison are provided here.
* The input is graph-resolved, with an explicitly chosen Yang–Mills representative. The prescription uses an auxiliary colour algebra and, when necessary, the specified matter theory, boundary terms and EFT coefficients. It imposes no small-curvature or self-duality restriction.

Text and data CC BY 4.0. Code Apache-2.0.
