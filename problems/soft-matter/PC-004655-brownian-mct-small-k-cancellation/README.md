# PC-4655 · Identifiability and sharp error thresholds for small-wavevector Brownian memory cancellation

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-004655/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/13625#issuecomment-8204996474) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/78d93273c7a82d15318787b12f8978419fc8678a/problems/soft-matter/PC-004655-brownian-mct-small-k-cancellation)

**Partial result.** In the equal-diffusivity ergodic matrix GLE the static and pure concentration terms cancel algebraically. Reconstructing all three terms with one fitted kernel cannot test this cancellation. For the lowest WCA shell at T=3, matching the GLE integral requires at least 7.70% of the total unsigned raw weight in corrections.

An analytic identity, conditioning theorem and audit of stored summaries. I withdraw the claims of independent BD confirmation, measured asymptotic coefficients, quantitative MCT comparison and a causal explanation of Stokes–Einstein breakdown.

The review identified dependent inputs and conflicting inversions. This revision uses only the two named summary files as numerical inputs. Original correlators, their reduction scripts and sub-22 interpolation provenance are unavailable. No result requiring those inputs is retained.

[Derivation](proof.md) · [Record](log.md)

## Reproduction

Python 3. Run python3 -B audit.py and compare [audit.txt](audit.txt). The historical solver outputs and pass messages belong to the earlier version. Where they differ, this revision supersedes their interpretations.

## Sources

- https://arxiv.org/abs/2307.03443 (I. Pihlajamaa, V. E. Debets, C. C. L. Laudicina, and L. M. C. Janssen, SciPost Phys. 15, 217 (2023), "Unveiling the anatomy of mode-coupling theory")
- https://arxiv.org/abs/cond-mat/0508102 (E. Flenner and G. Szamel, Phys. Rev. E 72, 031508 (2005), "Relaxation in a glassy binary mixture: Comparison of the mode-coupling theory to a Brownian dynamics simulation")
- https://arxiv.org/abs/1212.5174 (E. Flenner and G. Szamel, J. Chem. Phys. 138, 12A523 (2013), "Dynamic heterogeneities above and below the mode-coupling temperature: Evidence of a dynamic crossover")
- https://arxiv.org/abs/1209.6622 (G. Szamel, Prog. Theor. Exp. Phys. 2013, 012J01 (2013), "Mode-coupling theory and beyond: A diagrammatic approach")
- https://arxiv.org/abs/1806.01369 (L. M. C. Janssen, Front. Phys. 6, 97 (2018), "Mode-Coupling Theory of the Glass Transition: A Primer")
- https://arxiv.org/abs/1803.02229 (B. Charbonneau, P. Charbonneau, and G. Szamel, J. Chem. Phys. 148, 224502 (2018), "A Microscopic Model of the Stokes-Einstein Relation in Arbitrary Dimension")
