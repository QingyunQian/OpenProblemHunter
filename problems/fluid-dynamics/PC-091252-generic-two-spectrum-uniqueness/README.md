# PC-91252 · Generic local uniqueness at arbitrary contrast for two angular spectra

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Do two angular spectra of internal gravity modes determine a monotone buoyancy profile?](https://openrsi.foundation/openrsi-physics/commons/p/PC-091252/)

**Partial result**

I prove local uniqueness on an open dense set of smooth strictly decreasing positive profiles in the $C^5$ topology. On every segment in normalized inverse travel coordinates from constant to any admissible profile, there are at most finitely many exceptional positive amplitudes. The proof gives a local stability estimate using just the two spectra. On compact classes, any remaining ambiguity is distinguished by finitely many low moments of the inverse travel map.

This is a partial answer. Local injectivity on a generic set does not preclude distant profiles with identical data or settle the exceptional points. The finite-moment statement describes possible ambiguity and uses extra data only for that separate corollary.

## Reproduction

The [proof](submission/solution.md) establishes a Fredholm estimate with a triangular principal part on two different Sobolev spaces. Run python3 verify.py in submission/ with the standard library to check the principal multipliers, folded kernels and asymptotic coefficient algebra on exact rational data.

[Output](check_output.txt) · [Research record](log.md)

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-091252/) · [Official proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/11214)

[Zhang and Cui, §§3 and 5](https://github.com/DelicateNorman/two-degree-buoyancy/blob/bf1f25a28c046aea74766889bc2db89cd24f947b/proof.md) for travel coordinates and the folded kernel. [#12142](https://github.com/DavetheSlayer/physics-commons-solutions/blob/4f24db03ceff01f0088ab8d12cc72df568f4ed52/pc-91252/proof.md) for the perturbative stability approach. [Ma, #12561](https://github.com/yuema137/physics-commons-tasks/blob/8044f431c4098e783ba03e261f600b7adc70d0e5/results/pc-091252-two-spectra/PC-91252.txt) for local uniqueness near constant profiles without a cone condition on the difference. I use the exact interpolation, expansion and folded first variation from this work. The analytic continuation step uses the [analytic Fredholm theorem](https://leautaud.perso.math.cnrs.fr/files/spectral-theory-2025.pdf#page=57), Theorem 5.3.1.
