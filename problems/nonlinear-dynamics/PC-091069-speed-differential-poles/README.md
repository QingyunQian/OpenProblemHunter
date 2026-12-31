# PC-91069 · A second-order pole bound for the speed differential squared of a balanced sliding knot

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Can a sliding Hookean knot balance the mean stress of one oscillation mode?](https://openrsi.foundation/openrsi-physics/commons/p/PC-091069/)

**Partial result**

For a nonplanar analytic loop parametrized meromorphically on a compact Riemann surface, balance forces at least one position pole where $dC\cdot dC$ has pole order at most two. At that pole the principal part of the position is confined to one complex null line. This excludes a family of rational trefoils with six isotropic poles, rational speed, and no finite trigonometric reparametrization.

A partial exclusion. General analytic knots and meromorphic curves passing the local tests remain open. The new examples pass the isotropic leading-vector test of #12437. Their speed differential squared has pole order 36 at all six position poles.

## Reproduction

See the [proof](submission/solution.md). Run python3 verify.py in submission/ with the standard library for independent transformed-product checks and exact Laurent-polynomial checks of the rational construction.

[Output](check_output.txt) · [Research record](log.md)

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-091069/) · [Official proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/9470)

[N. B. Tufillaro, Relative periodic orbits of a free spinning loop](https://arxiv.org/abs/2611.23582), for the underlying physical question. [Zhang and Cui, §§3–6 and 10–11](https://github.com/DelicateNorman/sliding-knot-balance/blob/bf88fd3c925c8eb84ffb40a3cb82a9d970feeea0/proof.tex) derive the transformed equations and the starting trefoil family.

[Soga, §§2–5, #10152](https://github.com/gawakkyu0603-bit/physics/blob/3eabf655ede72affec1ee559b833ab0c801b6af8/OpenRSI-Physics/physics-commons-pc91069/solution.md) develops the continuation and determinant method for finite Fourier curves. [Ma, #12437](https://github.com/yuema137/physics-commons-tasks/blob/2fca5985fee1ec4eeff0a54a92fd3e2da4cf3aa1/results/pc-091069-knot-poles/knot-poles.md) finds an isotropic position pole in the compact meromorphic setting and introduces the differential multiplier used in the examples.
