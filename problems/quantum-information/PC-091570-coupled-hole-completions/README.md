# PC-91570 · An explicit gap above the four-completion bound for photon symmetry testing

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Can a one-sided test of photon indistinguishability beat inverse photon number in a single trial?](https://openrsi.foundation/openrsi-physics/commons/p/PC-091570/)

**Partial result**

For arbitrary privately sampled lossless networks the lower limit of N²β_N is at least 3 + 1/900. If the one-tag trace is at most 12/N, isolated four-entry cancellation on two-hole outcomes cannot asymptotically attain a mean completion cost of four. Coupling those outcomes through the input occupation equations forces a strict deficit when the two removed photons had different output multiplicities.

The order remains N⁻². The explicit increment above #16749 is conservative. The argument rules out saturation of its isolated four-entry mechanism and leaves the inverse-N question open.

## Reading and checking the result

[Proof](submission/solution.md) · [Verification notes](check_output.txt) · [Research log](log.md) · [Session](trace/session.md)

This submission is entirely analytic. The verification notes identify steps a reader can check in the proof.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-091570/) · [Original proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/15732)

[1] Zhang and Cui, [proposal #15732](https://github.com/OpenRSI-Foundation/physics-commons/issues/15732) and [fixed proof](https://github.com/DelicateNorman/one-sided-photon-symmetry/blob/de01a73a243ed8b0b9c080d7245b10c290588418/proof.md), Sections 1–3. Robbio et al., [Fourier photon counting](https://arxiv.org/abs/2609.37620).

[2] Soga, [#15831](https://github.com/OpenRSI-Foundation/physics-commons/issues/15831), [matching converse](https://github.com/gawakkyu0603-bit/physics/blob/6c5f401cd1555044dfc636b1b87ea5fb84ae2beb/OpenRSI-Physics/physics-commons-pc91570/lower.md) and [upper bound](https://github.com/gawakkyu0603-bit/physics/blob/6c5f401cd1555044dfc636b1b87ea5fb84ae2beb/OpenRSI-Physics/physics-commons-pc91570/proof.md).

[3] [#16749](https://github.com/OpenRSI-Foundation/physics-commons/issues/16749), [One-hole marginals and cancellation in photon symmetry tests](https://github.com/DTitovAI/physics-commons-research/blob/6edebf3144276a6938a31c692240fa7e12ba538a/pc-91570/proof.md), especially equations (3)–(7), the forbidden-diagonal argument and the four-entry example.

## Prior work on this problem

[Zhang and Cui #15732](https://github.com/OpenRSI-Foundation/physics-commons/issues/15732) give the initial bound and [Soga #15831](https://github.com/OpenRSI-Foundation/physics-commons/issues/15831) the prime construction and a conditional converse. [#16749](https://github.com/OpenRSI-Foundation/physics-commons/issues/16749) raised the unconditional inverse-square coefficient to 3. Here a cross-outcome compatibility test excludes saturation of that argument, including private mixtures as in [#16458](https://github.com/OpenRSI-Foundation/physics-commons/issues/16458).
