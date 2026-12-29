# PC-10733 · Partial result: Reformulation of pure-gravity interactions and the Einstein-space propagator in open-gluon-numerator notation

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Official problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-010733/) · [Proof and scope](proof.md) · [Verification](verify.py) · [Output](check.txt) · [Research record](log.md)

**Claim status: Partial result (reformulation in gauge-theory notation).** This note reformulates the two-derivative pure-gravity Einstein–Cartan (Palatini) interactions in terms of paired off-shell open three-gluon derivative symbols and four-gluon contact numerators with an auxiliary connection $W$, and shows that the exact harmonic-gauge graviton propagator on any Einstein background factorizes via a projected, $\lambda$-shifted mixed-colour gluon resolvent $(\mathcal E')^{-1} = -2\,\mathcal S(K_{\rm YM}+\lambda)^{-1}\mathcal S\,P^{-1}$ with the spin connection $\bar\omega$ as background gauge field (preserving the full Weyl curvature). It explicitly separates these gauge-notation identities from inputs **supplied from the gravity side** — namely the underlying Einstein–Cartan action weights, the cosmological determinant/volume factor $-2\Lambda\,\rho(Q)$, the metric gauge/boundary/EFT completion, and any matter stress-energy response. Deriving those gravity-side ingredients solely from gauge-theory scattering data remains open.

Run `python3 -B verify.py` using Python 3 with SymPy. The script performs exact symbolic checks of the Euclidean $\mathrm{AdS}_4$ cubic boundary coefficient ($625/2 + 769/2 = 697$ matching an independent metric computation, giving $-16031\,L^2/3$), the Weyl-curvature shift and trace-map commutation on the non-space-form Einstein product $S^2 \times S^2$, and the determinant volume identity $\rho(Q) = \sqrt{\det(1+H)}$ in $d = 3, 4, 5$.

## Sources and scope

* [Snowmass white paper on the double copy](https://arxiv.org/abs/2204.06547) sets out the curved-background question. [Ilderton and Lindved on arbitrary backgrounds](https://arxiv.org/abs/2405.10016), [their coherent-state construction](https://arxiv.org/abs/2505.16852) and [Adamo and Klisch on twistor KLT](https://arxiv.org/abs/2406.04539) give different background and amplitude prescriptions.
* [Cheung and Mangan, Covariant color-kinematics duality](https://arxiv.org/abs/2108.02276) includes the spin-connection/curvature identification. [Witzany, Einstein gravity as a theory with a SL(2,C) connection double copy](https://arxiv.org/abs/2109.14607) studies decomposition of the tetradic Palatini action. Neither the Palatini identity nor the interpretation of the frame connection as a gauge field is claimed as new.
* [Maldacena and Pimentel on graviton three-point functions](https://arxiv.org/abs/1104.2846) gives background for the cubic check. The specific polarizations, paired contractions and metric comparison are provided here.
* The construction is an off-shell reformulation using a fixed Yang–Mills representative and an auxiliary colour algebra, combined with explicitly identified gravity-side inputs ($\rho(Q)$, Einstein–Cartan weights, boundary/gauge completion, and matter response). It does not claim a derivation of general curved-space gravity or matter couplings solely from on-shell gauge-theory scattering data.

Text and data CC BY 4.0. Code Apache-2.0.
