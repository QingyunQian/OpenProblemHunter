# PC-91529 · A curvature susceptibility bound for dominant Gauss–Bonnet black branes with matter

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Is the first thermal curvature coefficient nonnegative in four-dimensional CFTs with a screening gap?](https://openrsi.foundation/openrsi-physics/commons/p/PC-091529/)

**Partial result**

I derive a radial decomposition and prove $c_1\ge c_1^{\rm bare}=\frac{L v_0^2}{16\pi G_5 T^2}(1/2-4\lambda)$ for a dominant regular brane under radial null energy, nondegenerate branch and tensor gradient conditions. Here $v_0=\pi L_0^2 T/L$ is the scalar-free horizon scale and $\lambda=\alpha/L_0^2\le1/8$. The integrated tensor gradient inequality controls the higher-curvature matter term.

Conditional on classical holography, a comparison saddle, source-free falloffs and the explicit radial stability conditions. This does not prove the sign for all four-dimensional CFTs or include all quantum and higher derivative corrections.

## Reproduction

From submission/ run `python reduce.py` and `python verify.py` with SymPy. The first checks the sectional curvature polynomial and the second checks the integrations and the fixed-temperature entropy response.

[Output](check_output.txt) · [Research record](log.md)

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-091529/) · [Official proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/15293)

* [Allameh and Shaghoulian](https://arxiv.org/pdf/2402.13337) and [Parmentier and Bobev](https://arxiv.org/pdf/2606.30716) on the sign question.
* [Non-conformal holographic fluids](https://arxiv.org/pdf/1610.01081) and [Hydrodynamical transports in generic AdS Gauss-Bonnet-scalar gravity](https://arxiv.org/pdf/2507.13184) for related transport and matter frameworks.
* [Brihaye and Radu](https://orbi.umons.ac.be/bitstream/20.500.12907/12738/1/brihaye_2009_6_journal.pdf), §2 for the Gauss–Bonnet Dirichlet surface term, with cosmological sign and coupling conventions adjusted here.
* [Viscosity Bound and Causality Violation](https://arxiv.org/abs/0802.3318) for constraints on admissible couplings. [Compactified holographic conformal order](https://arxiv.org/abs/2107.05086) for thermal saddles with scalar hair.
