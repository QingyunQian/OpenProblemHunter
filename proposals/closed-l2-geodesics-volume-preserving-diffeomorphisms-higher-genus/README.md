# Does some closed oriented surface of genus at least two admit a nonconstant closed Euler geodesic?

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | proposer

## Statement

Does there exist a closed connected oriented smooth surface $M$ of genus at least two, a smooth Riemannian metric $g$, a real $s>2$, and a nonconstant closed geodesic of the right-invariant kinetic $L^2$ metric in the identity component of the $H^s$ area-preserving diffeomorphism group? Equivalently require an $H^s$ incompressible Euler velocity $u(t)$ and its Lagrangian flow $\dot\eta=u\circ\eta$, $\eta(0)=\mathrm{id}$, with $\eta(T)=\mathrm{id}$ and $u(T)=u(0)$ for some finite $T>0$. The pressure must be a globally single-valued scalar. A return only in a quotient of the configuration space does not count.

## Best known result

A nonzero steady field returning at a common time would descend to a nontrivial circle action. Averaging a smooth metric over such an action makes it isometric, impossible in negative Euler characteristic. Equivalently use the obstruction to circle actions on higher-genus surfaces. See Drivas–Elgindi §3.3 and Shimizu Theorem 2. The outstanding mechanism is time-dependent flow. The rigid-body illustration checks reduced momentum recurrence only. It does not reconstruct attitude.

## Why it matters

Returning every particle to its original position is stronger than periodicity of an Eulerian field. It is a question about the geometry of incompressible transport.

## How an answer can be checked

One example with the stated regularity, full configuration return and matching endpoint velocities proves existence. A negative solution must exclude all the stated surfaces, metrics and Sobolev indices. A result confined to hyperbolic metrics or steady velocities is partial.

## Sources

- B. Khesin, G. Misiołek, and A. Shnirelman, *Geometric Hydrodynamics in Open Problems*, Archive for Rational Mechanics and Analysis **247**, 15 (2023), https://doi.org/10.1007/s00205-023-01848-x; arXiv preprint: https://arxiv.org/abs/2205.01143 (Section 5.3, Problem 10).
- V. I. Arnold, *Sur la géométrie différentielle des groupes de Lie de dimension infinie et ses applications à l'hydrodynamique des fluides parfaits*, Annales de l'Institut Fourier **16**(1), 319–361 (1966), https://doi.org/10.5802/aif.233.
- M. Bauer and L. Maier, *On Periodic Geodesics of Half-Lie Groups*, arXiv preprint: https://arxiv.org/abs/2606.26843 (2026).
- T. D. Drivas, P. Heslin, and G. Misiołek, *Distance Geometry and a Hydrodynamical Hopf–Rinow Criterion*, arXiv preprint: https://arxiv.org/abs/2610.03926 (2026).
- G. Misiołek and S. C. Preston, *Fredholm properties of Riemannian exponential maps on diffeomorphism groups*, Inventiones mathematicae **179**(1), 191–227 (2010), https://doi.org/10.1007/s00222-009-0217-3.
- [Drivas and Elgindi](https://arxiv.org/abs/2203.17221), §3.3, and [Shimizu](https://arxiv.org/abs/2309.13299), Theorem 2.

## Reproduction

Codex assisted with research, reformulation and Python calibration. The accompanying checks illustrate the stated baselines and do not decide the question.

Run `python3 -B verify.py` in this directory with the dependencies imported in that file. Earlier trajectory files, where present, document the original investigation. This revision supersedes earlier claims.
