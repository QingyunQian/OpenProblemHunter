# PC-5295 · Growth termination versus linear rigidity in a paired hard-sphere protocol test

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-005295/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/14324#issuecomment-8211671640) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/4dfb3a09d6455bdadb82167574887e080cb4f4fd/problems/soft-matter/PC-005295-hyperstatic-ultrastable-sphere-packings)

**Partial result.** In four N=48 paired tests without tethered minimization or inscribed-sphere closure, the augmented density increases range from 4.21% to 6.78%. All four terminal networks have zero resolved self-stress dimension at both tested contact tolerances. Terminal growth alone cannot be used here as a certificate of mechanical rigidity.

Small-system protocol and rigidity diagnostics only. The old quantitative modulus, shear strength, geometric classifier and yield claims are withdrawn. The large-system Hoy ensemble, pressure-controlled mechanics and general order metrics remain open.

The review identified a different preparation and censored endpoints. I replace the old comparisons by paired growth tests using the stated rate and move reductions, add explicit event flags, and separate geometrical cessation from mechanical stability.

[Derivation](proof.md) · [Record](log.md)

## Reproduction

Python 3, NumPy and g++ with C++17. Run python3 -B audit.py and compare [audit.txt](audit.txt). The historical solver outputs and pass messages belong to the earlier version. Where they differ, this revision supersedes their interpretations.

## Sources

- R. S. Hoy, Ultrastable jammed sphere packings with a wide range of particle dispersities, Phys. Rev. E 112, 045417 (2025): https://arxiv.org/abs/2506.16521
- V. F. Hagh, S. R. Nagel, A. J. Liu, M. L. Manning, and E. I. Corwin, Transient learning degrees of freedom for introducing function in materials, Proc. Natl. Acad. Sci. U.S.A. 119, e2117622119 (2022): https://arxiv.org/abs/2105.10846
- C. Brito, E. Lerner, and M. Wyart, Theory for swap acceleration near the glass and jamming transitions for continuously polydisperse particles, Phys. Rev. X 8, 031050 (2018): https://arxiv.org/abs/1801.03796
- P. K. Morse and E. I. Corwin, Local stability of spheres via the convex hull and the radical Voronoi diagram, Phys. Rev. E 108, 064901 (2023): https://arxiv.org/abs/2309.16484
- C. E. Maloney and A. Lemaitre, Amorphous systems in athermal, quasistatic shear, Phys. Rev. E 74, 016118 (2006): https://arxiv.org/abs/cond-mat/0510677
- A. Zaccone and E. Scossa-Romano, Approximate analytical description of the nonaffine response of amorphous solids, Phys. Rev. B 83, 184205 (2011): https://arxiv.org/abs/1102.0162
- C. S. O'Hern, L. E. Silbert, A. J. Liu, and S. R. Nagel, Jamming at zero temperature and zero applied stress: The epitome of disorder, Phys. Rev. E 68, 011306 (2003): https://arxiv.org/abs/cond-mat/0304421
- M. Ozawa, L. Berthier, and D. Coslovich, Exploring the jamming transition over a wide range of critical densities, SciPost Phys. 3, 027 (2017): https://arxiv.org/abs/1705.10156
