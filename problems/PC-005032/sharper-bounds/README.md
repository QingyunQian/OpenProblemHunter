# PC-5032 · Sixth-order angular comparison and an improved global photon radius bound

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5032) · [Proof](proof.md) · [Work log](log.md) · [Research record](trace/README.md)

With $R=Q_{[\rho]}$ and $q=q_\rho$ I prove
$$ R\le\sqrt{3/2}\,q,\qquad
R\le\sqrt{1+121/(50m^6)}\,q
\quad (j\sigma\,\mathrm{sgn}(k_z)=-m,\ m\ge2).$$
The first estimate is global. The second improves the previous factor from $m=3$ onward.

This addresses the remaining direction of the Cartesian-root comparison in #9124. A localized rational multiplier strengthens the zero-sector inequality. For large angular index I compare the other pair of squares in a hyperbolic radial coordinate. A weighted root estimate cancels the leading potential, giving a sixth-order excess. Factor one in all complementary sectors is still open.

## Reproduction

Run `python3 verify.py` with Python 3 and compare the [captured results](trace/check.txt). Exact substitutions test the calculations. Positivity over the continuum follows from the factorizations in the proof.

The estimates are in closed form order including domain inclusion. This is a partial strengthening. Neither the converse of square-root monotonicity nor an eigenvalue argument on a single null fiber is used.

## Sources

- [Koczan, photon position and strings](https://arxiv.org/abs/2309.12125).
- [Earlier proof for #9124, Sections 1 and 4](https://github.com/QingyunQian/OpenProblemHunter/blob/2e4748348b431dbc75a56f8b830789f0ea2825ea/problems/PC-005032/proof.md).
