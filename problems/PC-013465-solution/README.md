# PC-13465 · Interior approximation under dissipation via a quadratic return grid and saddle multipliers

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Physics Commons question](https://openrsi.foundation/openrsi-physics/commons/p/PC-013465/) · **full solution**

Yes. For every full coefficient component of dynamical degree d ≥ 2, within 0 < |det DF| < 1 every neighborhood of a weak bifurcation contains a nonempty open set entirely in the bifurcation locus. The proof uses two independent unfoldings, a lattice estimate from Shishikura’s return construction, and visits to finitely many saddles to control a complex transverse scale.

The supplement proves the same assertion in any holomorphic family of polynomial automorphisms of fixed dynamical degree with strict dissipation, including a single disk and fixed-Jacobian families. Bifurcation and interior are both taken in the family.

The degree-dependent restriction is removed. I give a direct argument in the full coefficient family. Avila–Lyubich–Zhang announced a stable tangency theorem for quadratic unfoldings. I credit that announcement but do not assume it. Sections 2–9 give the covering and persistence argument, including the transfer to genuine saddle contacts. The new proof uses the two-dimensional bifurcation locus on a disk and a strict dimension drop for exceptional multiplier data. It freezes a finite adjustment scale before taking a second unfolding, which need not belong to the original saddle. It uses the same return grid and the common parameter circle of the full-family proof.

[Proof](proof.md) · [The one-parameter construction](disk.md) · [Checks](audit.md) · [Research log](log.md) · [Dated development record](trace/session.jsonl)

## Sources

* [Q66] Q. Qian, [Dissipative continuation and density](https://github.com/QingyunQian/OpenProblemHunter/blob/4feb4f5ea951084fee13cd5caedf5c3f9abb9770/problems/PC-013466-solution/proof.md), Sections 1–8.
* [Q85] Q. Qian, [Independent quadratic contacts](https://github.com/QingyunQian/OpenProblemHunter/blob/5394f30f3e499190f36eb408df0dd90d5a022c4b/problems/PC-008385-solution/proof.md), Sections 1–5, starting after the initial contact, and [Q84, two local visits](https://github.com/QingyunQian/OpenProblemHunter/blob/abd709f041d00ca3de57680039e964cb71c8e8ab/problems/PC-008384-solution/proof.md).
* [Q67] Q. Qian, [A quadratic return and stable graphs](https://github.com/QingyunQian/OpenProblemHunter/blob/0f25866d1039b751058d0b74b2c6bd51868e3163/problems/PC-013467-solution/proof.md), Sections 1, 2 and 4.
* [S] M. Shishikura, [The Hausdorff dimension of the boundary of the Mandelbrot set and Julia sets](https://arxiv.org/abs/math/9201282), Sections 4–6, especially Lemma 6.2 and the return diagram.
* [KMW] D. Kleinbock, G. Margulis and J. Wang, [Metric Diophantine approximation for systems of linear forms via dynamics](https://arxiv.org/abs/0904.2795), Theorem 2.1.
* [DL] R. Dujardin and M. Lyubich, [Stability and bifurcations for dissipative polynomial automorphisms of the plane](https://arxiv.org/abs/1305.2898), Corollary 3.6 and transverse connections.
* [BHI] G. Buzzard, S. Hruska and Yu. Ilyashenko, [Kupka–Smale theorem for polynomial automorphisms of C²](https://www.math.purdue.edu/~buzzard/papers/ks29sep03.pdf), Theorem 1.1.
* [D] R. Dujardin, [Degenerate homoclinic bifurcations in complex dimension 2](https://arxiv.org/abs/2306.08160), Corollaries A.2 and A.3.
* [ALZ] A. Avila, M. Lyubich and Z. Zhang, work announced in [Zhang's 2023 DynamIST talk](https://dynamist.pages.ist.ac.at/newhouse-phenomenon-in-the-complex-henon-family/). Prior announcement, not used as a proof input.
* [PC-13466, localized continuation](https://github.com/QingyunQian/OpenProblemHunter/blob/169f90414fd057cbe210dc7a1c2b049b60ae3663/problems/PC-013466-solution/window.md) and [PC-13467, lines through each point and restricted families](https://github.com/QingyunQian/OpenProblemHunter/blob/dd6807f94bc8a3360e2980bc201a239bdd3880f3/problems/PC-013467-solution/slices.md), contact reduction and full dimension for restricted families. The supplement uses [KMW, Theorem 4.1 and Proposition 5.4](https://arxiv.org/pdf/0904.2795).

Text and data CC BY 4.0. Code, where present, Apache-2.0.
