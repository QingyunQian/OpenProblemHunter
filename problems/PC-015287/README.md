# PC-15287 · Purification and trace-norm stability from a single monitored quadrature

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-15287) · [Proof](proof.md) · [Work log](log.md) · [Research record](trace/README.md)

Yes to both assertions, including zero spontaneous emission, for the well-posed ideal instrument in the question. The absolute continuity in the stability assertion is for the infinite record.

A failure of purification produces a stationary posterior distribution with an indistinguishable two-dimensional subspace. The barycenter has a factorial-square excitation tail. The real homodyne law recovers all moments of the observed quadrature and their products with one atomic Pauli matrix. The two resulting spectral densities have rank one in the atomic fibers, contradicting scalar compression on that subspace. A mixture of priors then converts purification into trace-norm stability.

## Reproduction

This is an analytic submission. See the [proof](proof.md) and the [checks of limiting cases and hypotheses](checks.md).

No rate is claimed. Efficiency is used for purity on the system plus inert reference. The argument identifying compressed effects may ignore the counts, but purification itself uses the whole available record.

## Sources

[Original question](https://arxiv.org/abs/quant-ph/9903030), [van Handel & Mabuchi on the cavity model](https://arxiv.org/abs/quant-ph/0503222), [Maassen & Kümmerer on the purification alternative](https://arxiv.org/abs/quant-ph/0505084), [van Handel on filter stability](https://arxiv.org/abs/0709.2216) and [the repeated-interaction maser](https://arxiv.org/abs/2403.20094). The proof develops its own moment and compactness arguments for the specified continuous model.
