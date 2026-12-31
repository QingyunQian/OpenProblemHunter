# PC-4655 · Joint consistency tests for a three-term integrated memory reconstruction

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-004655/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/13625#issuecomment-8233321311) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/888098a4a22d0ed9d4b57888b54df5b9b60ac80f/problems/soft-matter/PC-004655-brownian-mct-small-k-cancellation)

**Partial result.** At fixed scalar S the admissible triplets lie on an affine line. A weighted median gives the smallest total absolute correction for a free memory, with a direct projection for nonnegative memory. I withdraw the WCA table and all numerical correction percentages.

An algebraic consistency and uncertainty test only. No claim of measured cancellation, independently obtained raw integrals, or glass scaling survives.

The reviewer identified inconsistency in the old WCA inputs. The third term shares the same memory parameter. The prior data directory is historical and excluded from this result.

[Derivation](proof.md) · [Record](log.md)

## Reproduction

Run python3 audit.py for 500 rational checks of the joint optimum. No correlator files enter. [Output](audit.txt).

## Sources

- https://arxiv.org/abs/2307.03443 (I. Pihlajamaa, V. E. Debets, C. C. L. Laudicina, and L. M. C. Janssen, SciPost Phys. 15, 217 (2023), "Unveiling the anatomy of mode-coupling theory")
- https://arxiv.org/abs/cond-mat/0508102 (E. Flenner and G. Szamel, Phys. Rev. E 72, 031508 (2005), "Relaxation in a glassy binary mixture: Comparison of the mode-coupling theory to a Brownian dynamics simulation")
- https://arxiv.org/abs/1212.5174 (E. Flenner and G. Szamel, J. Chem. Phys. 138, 12A523 (2013), "Dynamic heterogeneities above and below the mode-coupling temperature: Evidence of a dynamic crossover")
- https://arxiv.org/abs/1209.6622 (G. Szamel, Prog. Theor. Exp. Phys. 2013, 012J01 (2013), "Mode-coupling theory and beyond: A diagrammatic approach")
- https://arxiv.org/abs/1806.01369 (L. M. C. Janssen, Front. Phys. 6, 97 (2018), "Mode-Coupling Theory of the Glass Transition: A Primer")
- https://arxiv.org/abs/1803.02229 (B. Charbonneau, P. Charbonneau, and G. Szamel, J. Chem. Phys. 148, 224502 (2018), "A Microscopic Model of the Stokes-Einstein Relation in Arbitrary Dimension")
