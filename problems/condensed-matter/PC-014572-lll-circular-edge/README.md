# PC-14572 · Counting vortices up to the circular edge and taking its microscopic limit

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Vortex distribution of the rapidly rotating lowest-Landau-level Gross–Pitaevskii minimizer](https://openrsi.foundation/openrsi-physics/commons/p/PC-014572/)

**Partial result**

For all restricted minimizers with $M=Ng/\omega\to\infty$, a disk of radius $l\ge1$ inside the Thomas–Fermi disk has $l^2+O(l)$ zeros, uniformly even for tangency. The estimate also holds up to bounded outward overshoot. Around any point on the circular edge there are subsequential microscopic limits. They are nonzero entire LLL fields minimizing a linear-potential energy against localized variations, and the zero divisors converge. I identify the smooth interior correction using the restricted class explicitly admitted in Part I after (3.7).

Di Fratta and Slastikov, Part II [3], already obtain the edge-field bound, subcell radius matching and a limiting edge variation in the full Gross–Pitaevskii setting. Here I give a restricted-LLL argument, add nonvanishing and uniform logarithm control, and count zeros in moving disks up to the circular boundary. I do not identify a universal last row of vortices.

## Reproduction

Run python3 verify.py with the standard library. The argument is analytic. The script independently checks the Landau-level moments, exact changes of energy units, mass normalization of localized competitors and the radial Laplacian factor.

[Output](check_output.txt) · [Research record](log.md)

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-014572/)

[1] Nguyen and Rougerie, [Thomas-Fermi profile of a fast rotating Bose-Einstein condensate](https://arxiv.org/abs/2201.04418), on the leading density.

[2] Di Fratta and Slastikov, [Vortex crystallization I](https://arxiv.org/pdf/2612.25476), (1.1)–(1.7), paragraph following (3.7), Proposition 4.3, Corollary 1.5 and §5.4. Preprint.

[3] Di Fratta and Slastikov, [Vortex crystallization II](https://arxiv.org/pdf/2612.37587), Proposition 3.3, (3.15), Appendix A.4 and Proposition 7.2(ii), for the near-edge bound, radius matching and limiting edge variations in the full-energy problem. Preprint.
