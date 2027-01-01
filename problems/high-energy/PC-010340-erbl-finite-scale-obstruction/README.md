# PC-10340 · Unbounded Gegenbauer moments in the finite-scale mixed pion bootstrap

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Bootstrap constraints on nonasymptotic pion distribution-amplitude moments at large N](https://openrsi.foundation/openrsi-physics/commons/p/PC-010340/)

**Full solution**

The listed dispersive and positivity constraints with asymptotic ERBL behavior give no universal finite bound on any fixed nonzero even Gegenbauer coefficient. I construct common diagonal spectra, common submatching poles and common finite Taylor data with arbitrary such coefficients. Even exact finite lists of leading-log contour projections admit every real value of φ₂ whenever they admit a finite Gegenbauer solution and higher modes are unrestricted.

The conclusion is about implications of the stated bootstrap constraints. The witnesses are spectral data in that relaxation. I do not claim they are distinct microscopic QCD theories. Extra information such as a norm bound on the distribution amplitude, a fixed resonance spectrum, or quantitative higher-twist bounds changes the problem. The finite-projection theorem for exact hard matching uses the leading-log kernel.

## Reading and checking the result

[Proof](submission/solution.md) · [Verification notes](check_output.txt) · [Research log](log.md) · [Session](trace/session.md)

This submission is entirely analytic. The verification notes identify steps a reader can check in the proof.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-010340/)

- [Official PC-010340](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/6aaef94184e3d24930ca7bfbc33a21c2889f1af2/data/commons/p/517.json) and [Yixiong Chen, previous partial submission #8126](https://github.com/OpenRSI-Foundation/physics-commons/issues/8126).
- [J. Albert, D. Kosva and L. Rastelli, Bootstrapping Pion Form Factors at Large N](https://arxiv.org/abs/2606.19420), especially (2.29), (2.31), (2.39)–(2.44) and (3.1)–(3.7).
- [Study pion distribution amplitudes from the electromagnetic form factor by data-driven dispersion relation](https://doi.org/10.1140/epjc/s10052-023-11725-2), one-loop anomalous dimensions and evolution.
- [Pion light-cone distribution amplitude from the pion electromagnetic form factor](https://doi.org/10.1103/PhysRevD.102.074022), for comparison with fits using additional input and finite parametrizations.

## Prior work on this problem

Yixiong Chen in #8126 found conditional numerical intervals after fixing φ₄ and higher moments to zero, and observed sensitivity to φ₄. I prove that the unrestricted projection is the whole real line for finite leading-log contour tests. My separate spectral construction treats the actual asymptotic premise without assuming a finite-circle hard matching equality.
