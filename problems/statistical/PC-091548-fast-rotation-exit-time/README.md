# PC-91548 · A uniform positive uphill time excess through the fast-rotation diffusion scaling

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Does a biased active Brownian particle always take longer on average to exit uphill?](https://openrsi.foundation/openrsi-physics/commons/p/PC-091548/)

**Partial result**

For every finite F,A>0 I prove strict uphill delay simultaneously for 0<f≤F and 0<U≤A√ν once ν is sufficiently large. The leading asymptotic is explicit with relative error O(ν^(-1/2)) uniform even for vanishing f or U. It includes propulsion growing at any fixed multiple of √ν. A boundary identity eliminates the unknown half-cylinder response from the leading coefficient.

Partial solution. The threshold for ν is not numerical. The unrestricted question at arbitrary parameters remains open. The means are under the original law.

## Reproduction

See the [proof](submission/solution.md). Run python3 verify.py in submission/ using the Python standard library. The script tests the predicted scaling using independent Fourier truncation, short-interval transfer and interval doubling. These are numerical diagnostics only.

[Output](check_output.txt) · [Research record](log.md)

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-091548/) · [Official proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/15652)

[Zhang and Cui, supplied note §§1–3,9](https://github.com/DelicateNorman/active-uphill-escape/blob/cdf967daaaec89d997d4d22e6c9ae21a539895cf/proof.md) for the backward transform, the weak-propulsion formula and earlier regimes. [Tasinkevych, Le and Ryabov](https://arxiv.org/abs/2609.27425) for the physical model and path reweighting. [Basu et al.](https://arxiv.org/abs/1908.10624) for related free-displacement context.
