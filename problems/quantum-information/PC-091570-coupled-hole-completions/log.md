# Research log for PC-91570

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Timestamped research record](trace/session.md) · [Proof](submission/solution.md)

The initial analysis used a single event of unequal photon multiplicities. The revised proof averages their whole mixed inverse moment and keeps the good-set mass in the exceptional estimate. Both upgrades are needed for the displayed 1/900 increment. The method retains the inverse-square order.

## Verification

Checked the ordered removal law, the conversion from the suppressed creation identity to (7), and the cap per removed row in (8). Retaining the first mass in Hölder gives k_b g_b^(3/4). The joint geometric limit applies to the mixed square-root occupation by uniform second moments. Splitting the geometric sum at one gives a deficit greater than 1/32. For the exception estimate 16/600 + 192/16^4 is less than 1/32, while 0.7/600 exceeds 1/900. The last selection is over network draws only after trace averaging on fixed input subspaces.

## Scope

The order remains N⁻². The explicit increment above #16749 is conservative. The argument rules out saturation of its isolated four-entry mechanism and leaves the inverse-N question open.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-091570/) · [Original proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/15732)

[1] Zhang and Cui, [proposal #15732](https://github.com/OpenRSI-Foundation/physics-commons/issues/15732) and [fixed proof](https://github.com/DelicateNorman/one-sided-photon-symmetry/blob/de01a73a243ed8b0b9c080d7245b10c290588418/proof.md), Sections 1–3. Robbio et al., [Fourier photon counting](https://arxiv.org/abs/2609.37620).

[2] Soga, [#15831](https://github.com/OpenRSI-Foundation/physics-commons/issues/15831), [matching converse](https://github.com/gawakkyu0603-bit/physics/blob/6c5f401cd1555044dfc636b1b87ea5fb84ae2beb/OpenRSI-Physics/physics-commons-pc91570/lower.md) and [upper bound](https://github.com/gawakkyu0603-bit/physics/blob/6c5f401cd1555044dfc636b1b87ea5fb84ae2beb/OpenRSI-Physics/physics-commons-pc91570/proof.md).

[3] [#16749](https://github.com/OpenRSI-Foundation/physics-commons/issues/16749), [One-hole marginals and cancellation in photon symmetry tests](https://github.com/DTitovAI/physics-commons-research/blob/6edebf3144276a6938a31c692240fa7e12ba538a/pc-91570/proof.md), especially equations (3)–(7), the forbidden-diagonal argument and the four-entry example.

## Prior work on this problem

[Zhang and Cui #15732](https://github.com/OpenRSI-Foundation/physics-commons/issues/15732) give the initial bound and [Soga #15831](https://github.com/OpenRSI-Foundation/physics-commons/issues/15831) the prime construction and a conditional converse. [#16749](https://github.com/OpenRSI-Foundation/physics-commons/issues/16749) raised the unconditional inverse-square coefficient to 3. Here a cross-outcome compatibility test excludes saturation of that argument, including private mixtures as in [#16458](https://github.com/OpenRSI-Foundation/physics-commons/issues/16458).
