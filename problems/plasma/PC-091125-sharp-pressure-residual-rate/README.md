# PC-91125 · The sharp exponential residual rate for unrestricted positive plasma mixtures

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[How uncertain is plasma pressure one logarithmic distance beyond a temperature-ratio measurement?](https://openrsi.foundation/openrsi-physics/commons/p/PC-091125/)

**Partial result**

For every limiting pressure profile allowed by the original ratio observations, I prove $\limsup_{s\downarrow0}s\log|A(s)-\Gamma(5/2)Q(s)^{5/2}|\le-2/K(1/2)$, where $Q$ and $A$ are the zeroth and $3/2$ Laplace moments of the limiting rescaled measure. The constant $2/K(1/2)\simeq1.18641529$ is optimal. This raises the earlier general bound $2/\pi$ to the rate previously obtained under an exponential envelope. The proof permits arbitrary positive measures, including atoms and tails without an exponential moment.

This is a partial result. A sharp necessary exponent and examples attaining it do not characterize all feasible limiting profiles. The existence and value of the unrestricted worst pressure discrepancy limit are still open.

## Reproduction

Run python3 verify.py in submission/ with the standard library. It checks the sign decomposition, finite-difference coefficient norms and exact rational identities for the inverse Cauchy matrix and double-pole interpolation. The [proof](submission/solution.md) derives the asymptotic estimates without numerical extrapolation.

[Output](check_output.txt) · [Research record](log.md)

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-091125/) · [Official proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/9764)

[Zhang and Cui, §§4–9 and 12](https://github.com/DelicateNorman/filtration-horizon/blob/b47449ee5957edd682681c918ec4ab062e681310/proof.md) for the moment controls, sublogarithmic recovery and local inverse. [Soga, #10532](https://github.com/gawakkyu0603-bit/physics/blob/41924ca113673c8c9360bcd3b08b7145feafc30a/OpenRSI-Physics/physics-commons-pc91125/solution.md) for the general rate $2/\pi$, the stronger conditional rate and recovery for small variation, and [his companion argument](https://github.com/gawakkyu0603-bit/physics/blob/41924ca113673c8c9360bcd3b08b7145feafc30a/OpenRSI-Physics/physics-commons-pc91125/recovery.md) for the slit potential, inverse and model forcings. [Brown and Grabovsky](https://arxiv.org/abs/2401.15178) study extrapolation with direct completely monotone data.
