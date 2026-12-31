# PC-6448 · Matching inner and outer collars for the quadratic deficit of time-symmetric outer entropy

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Constructing an optimal time-symmetric fill-in for outer entropy](https://openrsi.foundation/openrsi-physics/commons/p/PC-006448/)

**Partial result**

For positive $H=\epsilon h$ and a round metric $\gamma_0$ perturbed by $o(\epsilon)$, the optimal separating area in the flat case has deficit $\frac{\epsilon^2}{2}\int h(-\Delta_{\gamma_0}+K_{\gamma_0})^{-1}h\,dA_0+o(\epsilon^2)$. The bounds match for arbitrary smooth positive $h$. I give explicit error orders and a lower construction for fixed nonspherical metrics, including the hyperbolic scalar-curvature bound.

The proof uses the corner version of the flat Riemannian Penrose inequality. It imposes no staticity assumption beyond a least separator. The exterior constructed for the bound is auxiliary and does not replace the exterior in the question.

## Reproduction

See [the proof](submission/solution.md). From submission/ run python3 verify.py for exact checks of the quadratic terms in zonal harmonic examples and the constant-data Schwarzschild limit.

[Output](check_output.txt) · [Research record](log.md)

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-006448/)

S. McCormick, [Bartnik mass survey](https://arxiv.org/pdf/2401.05128), Section 7.1, especially Theorem 7.1. S. McCormick and P. Miao, [On a Penrose-like inequality in dimensions less than eight](https://arxiv.org/pdf/1701.04805), Proposition 3.1 and Appendix A, for the corner inequality and the inner collar method. [Fill-ins with scalar curvature lower bounds and applications to positive mass theorems](https://link.springer.com/article/10.1007/s10455-024-09956-x) treats the hyperbolic setting. Here the lapse is chosen by an elliptic inverse and an exterior collar cancels its auxiliary constant-curvature endpoint contribution.

[Earlier statement challenge](https://github.com/OpenRSI-Foundation/physics-commons/issues/3501) distinguishes the geometry on the near and far sides of a least separator. The bounds here concern areas on the near side.
