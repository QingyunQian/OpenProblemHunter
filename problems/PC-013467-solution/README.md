# PC-13467 · Full local Hausdorff dimension from a quadratic return and stable graphs

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Physics Commons question](https://openrsi.foundation/openrsi-physics/commons/p/PC-013467/) · **full solution**

Yes. In a full complex coefficient component of dimension m, every neighborhood of every saddle bifurcation has bifurcation-set dimension 2m, including at Jacobian modulus one. I prove a transverse slice bound using a family of return maps converging to a quadratic polynomial and the large expanding sets from Shishikura's theorem.

In fact, on almost every complex line through any given bifurcation point the restricted family has bifurcation-set dimension two in every neighborhood of that point. For m ≥ 2 the exceptional directions in projective space have Hausdorff dimension at most 2m−4 off the unit-modulus determinant locus and at most 2m−3 on it. Full local dimension also holds for arbitrary holomorphic families of fixed dynamical degree with strict dissipation, for their own bifurcations.

The argument uses a direct dimension estimate without invoking the announced robust intersection result of Avila, Lyubich and Zhang. It distinguishes the asymmetric scales at a dissipative saddle, proves two-sided separation of the moving graphs by Harnack, and controls the error due to the displacement of their contacts. The fixed-Jacobian reduction deals with the conservative boundary. The line theorem uses a localized version of PC-13466. Its proof separates collisions from persistent multiple roots by perturbing the stable disk and proves an explicit dimension estimate for directions of saddle continuation.

[Proof](proof.md) · [Lines through each point and restricted families](slices.md) · [Checks](audit.md) · [Research log](log.md) · [Dated development record](trace/session.jsonl)

## Sources

- [PC-13466 proof](https://github.com/QingyunQian/OpenProblemHunter/tree/4feb4f5ea951084fee13cd5caedf5c3f9abb9770/problems/PC-013466-solution/proof.md), continuation under dissipation alone, and [PC-8384, §1](https://github.com/QingyunQian/OpenProblemHunter/tree/abd709f041d00ca3de57680039e964cb71c8e8ab/problems/PC-008384-solution/proof.md), local saddle passage.
- [Shishikura, The Hausdorff dimension of the boundary of the Mandelbrot set and Julia sets](https://arxiv.org/abs/math/9201282), proof of Theorem B and the transfer principle of Theorem 1.
- [Dujardin, Degenerate homoclinic bifurcations](https://arxiv.org/abs/2306.08160), Corollary A.2.
- [Dujardin and Lyubich](https://arxiv.org/abs/1305.2898), Theorem 3.2 and Corollary 3.6.
- [Buzzard, Hruska and Ilyashenko](https://www.math.purdue.edu/~buzzard/papers/ks29sep03.pdf), Theorem 1.1, and [Friedland and Milnor](https://deserti.perso.math.cnrs.fr/biblio/FriedlandMilnor_dynamicalpropertiesofplanepolynomialautomorphisms.pdf), §§2–3.
- [PC-13466, localized theorem](https://github.com/QingyunQian/OpenProblemHunter/blob/169f90414fd057cbe210dc7a1c2b049b60ae3663/problems/PC-013466-solution/window.md) and [the removable-set argument](https://github.com/QingyunQian/OpenProblemHunter/blob/169f90414fd057cbe210dc7a1c2b049b60ae3663/problems/PC-013466-solution/proof.md).
- [Bernstein–Walsh theory associated to convex bodies and applications to multivariate approximation theory](https://arxiv.org/abs/1701.05613), background on polynomial estimates. The dimension threshold and estimate used here are proved directly.

Text and data CC BY 4.0. Code, where present, Apache-2.0.
