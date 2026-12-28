# PC-13470 · No wandering in the basin of a transversely superattracting invariant line

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Physics Commons question](https://openrsi.foundation/openrsi-physics/commons/p/PC-013470/) · **full solution**

No. Every Fatou component meeting the basin of such a line is preperiodic, including at infinity for regular polynomial maps. The proof compares the normal order of a long fixed iterate with its local degree on the invariant line away from attracting traps. It requires neither a skew product nor a finite postcritical set.

More precisely, the periodic Fatou components in the basin correspond bijectively to the periodic components on the line, with the same periods. In the rotation case the ambient periodic component retracts holomorphically to the rotation domain. The proof extends to open holomorphic self-maps of compact complex manifolds with a smooth invariant curve of restriction degree at least two, when some iterate has zero normal differential along the curve. For an elliptic curve the basin then contains no Fatou point.

The projection is only a coordinate choice. A homotopy of an initial graph counts constrained inverse images under the fully coupled dynamics. This rules out excessive tangential collapse on an open patch and gives a lifted orbit from a later graph. The last step treats repellers, attracting and parabolic basins, Siegel disks and Herman rings. For the periodic correspondence the parabolic case requires ruling out a whole orbit staying in the thin region outside the normal petal inequality. The statement does not assert uniqueness of preperiodic components in a slice.

[Proof](proof.md) · [Invariant curves and periodic components](curves.md) · [Checks](audit.md) · [Research log](log.md) · [Dated development record](trace/session.jsonl)

## Sources

- [Dujardin, Geometric methods in holomorphic dynamics](https://arxiv.org/pdf/2109.04185#page=17), end of Section 3, the question beyond skew products.
- [Buff and Raissy, Introduction to Fatou components in holomorphic dynamics](https://arxiv.org/abs/2302.02669), Section 5.2 on repelling points, Theorems 6.9 and 6.13 on classification and Sullivan's theorem, and Section 8 for the skew-product context.
- [Ji and Shen, The wandering domain problem for attracting polynomial skew products](https://ems.press/content/serial-article-files/52483), prior results on attracting fibers.
- [Postcritically finite endomorphisms II](https://arxiv.org/abs/2610.12246), comparison with the postcritically finite hypothesis.
- [Taflin, Invariant elliptic curves as attractors in the projective plane](https://arxiv.org/pdf/0811.4532), Theorem 1.1, for comparison with a Lyapunov exponent hypothesis.

Text and data CC BY 4.0. Code, where present, Apache-2.0.
