# Research log for PC-6469

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Timestamped research record](trace/session.md) · [Proof](submission/solution.md)

I checked the charge formulas against the cited thermodynamics and traced the core along a fixed energy excess. The second spin is monotone on this curve. This lets the first law compare the actual matched charges and separates the general test from the model of a thin ring. The leading string relations do not give uniform control of the error of a thick solution.

## Verification

In the core formulas, E−j₁−j₂ reduces to C times [2/(1+a)+2/(1+b)−1]. The charge constraint gives a′≥−2b(1−a²)/(1−b⁴)≥−2b/(1+b²)≥−1, using a≥b and (1−b)²≥0 and the positive term 1/b is strictly larger than 1/(1+a). For the ring, (J₁ᵣ/B)²−9x²=2x/(1+x). The upper comparison follows from 2x/(1+x)<9x+9/4. The entropy comparison uses (8√3)²=192<200. These are exact inequalities within the stated approximation.

## Scope

The limit of small transverse thickness is distinct from small total charges. The comparison includes arbitrarily large radii in the model. The finite inequality can separately test exact or numerical ring data with controlled errors.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-006469/)

[Bajaj et al.](https://arxiv.org/pdf/2412.06904), §§2–3 and Appendix A.2, for spherical thermodynamics and the Grey Galaxy prescription. [Caldarelli, Emparan and Rodríguez](https://arxiv.org/pdf/0806.1954), Eqs. (2.12)–(2.18), for thin AdS rings, including the already known superluminal angular velocity. [Figueras and Tunyasuvunakool](https://arxiv.org/pdf/1412.5680) study finite-thickness rings numerically. The new comparison is at matched charges against Grey Galaxies and uses neither an instability argument nor bare Kerr as comparator.

## Revision · 2027-01-01 06:10:51 UTC

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/16532#issuecomment-8261951824)

Corrected the implicit-derivative quotient in the proof, log and verification notes. The lower bound −1 used for spin monotonicity survives.

A sufficient entropy test in terms of exact charges and entropy within leading Grey Galaxy thermodynamics. The application to rings uses the leading thin-string effective model. It does not settle thick rings, interacting Saturns or finite-thickness corrections.
