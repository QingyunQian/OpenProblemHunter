# PC-15000 · Critical return divisors for every preperiod sequence without condition (H)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Physics Commons question](https://openrsi.foundation/openrsi-physics/commons/p/PC-015000/) · **full solution**

Yes. The full equation divisors converge with the stated normalization for every sequence of preperiods, including unbounded ones, on arbitrary holomorphic parameter manifolds. The proof removes the global curve hypothesis using a local boundary lemma for the activity measure.

I also give a second proof by inverse islands. If the preperiod m and period p both tend to infinity at arbitrary relative rates, the multiplicity-one part alone has the full limit. Requiring exact preperiod and exact period gives (1−1/d)T_c after division by d^(m+p), even keeping only simple components. The cases of one time fixed have separate explicit weighted limits.

The proof and the separate boundary.md are both part of the argument. I use Theorem 1.2 of the December 2026 Bianchi–He preprint. At a density point of a putative error measure, suitable parameter disks produce a phase-space potential with Laplacian proportional to the equilibrium measure. Attracting and parabolic basins give no contribution. On each eventual rotation component, mixing and interior rotation recurrence give incompatible limits for a localized nonzero mass. No quantitative convergence rate is asserted. The second proof in islands.md avoids the dynamical regularization preprint entirely. In that proof a graph limit controls critical-value collisions for the two growing times. The fixed-time formulas keep track of persistent ramification. The 150 polynomial tests in exactreturn.py illustrate these distinctions.

[Proof](proof.md) · [Independent proof and exact portraits](islands.md) · [Checks](audit.md) · [Research log](log.md) · [Dated development record](trace/session.jsonl)

## Sources

- [Dujardin–Favre](https://arxiv.org/abs/math/0601612), Theorem 4, Proposition 2.4 and the local part of Theorem 4.2.
- [Dujardin's survey](https://arxiv.org/abs/1111.3989) and [Okuyama](https://arxiv.org/abs/1408.2646), problem context and periodic case.
- [Bianchi–He, arXiv:2612.35111v1](https://arxiv.org/abs/2612.35111v1), Theorem 1.2 on arbitrary holomorphic families, used on parameter disks.
- [Cantat's survey](https://perso.univ-rennes1.fr/serge.cantat/Articles/survey-ctm.pdf), classical rational Fatou classification.
- [Eremenko, Ahlfors’ contribution to the theory of meromorphic functions, formula (5.4)](https://www.math.purdue.edu/~eremenko/dvi/ahl.pdf#page=18), background for the inverse-island count.

Text and data CC BY 4.0. Code, where present, Apache-2.0.
