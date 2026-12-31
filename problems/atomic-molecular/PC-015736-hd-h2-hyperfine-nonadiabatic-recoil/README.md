# PC-15736 · Hydrogen recoil benchmarks and a finite-basis test for HD+ and H2+ hyperfine shifts

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-015736/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/15444#issuecomment-8231645916) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/ea2b95a6510a9c775cef57976f0a7cd7c41039c1/problems/atomic-molecular/PC-015736-hd-h2-hyperfine-nonadiabatic-recoil)

**Partial result.** I withdraw the sub-10 Hz prediction. The contact-normalized hydrogen 2S minus 1S difference gives 5/6 + (−17/3 + 8 ln 2/3)/M for kin through first recoil order and 73/24 − 14 ln 2/3 for the reduced so-fo term. Both agree with Hevler, Maroń and Pachucki. The two largest direct HD+ bases give empirical half-ranges of 105.02 Hz (proton) and 8.26 Hz (deuteron). These are spreads, not bounds on the limit.

Two atomic benchmarks and a quantitative failure of the proposed molecular precision test. The new expressions (3) and (4) specify the implementation. Convergence of the molecular kinetic sector, a uniform uncertainty and level-resolved predictions remain open.

The review identified the underestimated spread and extrapolated level tables. The original H2+ values alone require a 9.25 Hz half-range. I removed the extrapolation routine and withdrew the tables and assignments of error. The archive adds direct HD+, physical and fourfold-mass H2+ calculations, both cusp prescriptions, an operator list and independent analytic and numerical atomic checks.

[Derivation](proof.md) · [Record](log.md)

## Reproduction

Run python3 -B verify_all.py in this directory for the symbolic checks (SymPy), independent high-precision radial tests (mpmath), and audit of the 12 saved transcripts. The atomic test is independent of the saved molecular output. To regenerate a selected direct run, use python3 -B rerun.py hd-440-5.txt or python3 -B rerun.py k4-220-5.txt. Omitting arguments requests the full set. This slower step requires GCC C++17, OpenMP and libquadmath. It compares Hz values at a 0.01 Hz replication tolerance, unrelated to basis error. For k=4 the driver skips the two smaller artificial masses in the original loop. The source directory retains other historical solvers only for reference.

## Sources

- T. Kilich, M. Pańtak, and K. Pachucki, "QED theory of scalar hyperfine interactions in HD+", https://arxiv.org/abs/2611.30481 (2026).
- J.-Ph. Karr, M. Haidar, L. Hilico, Z.-X. Zhong, and V. I. Korobov, "Higher-order corrections to spin-spin scalar interactions in HD+ and H2+", Phys. Rev. A 102, 052827 (2020), https://arxiv.org/abs/2011.02779.
- J. Hevler, A. Maroń, and K. Pachucki, "Relativistic nuclear recoil effects in hyperfine splitting of hydrogenic systems", https://arxiv.org/abs/2602.15616 (2026).
- V. I. Korobov and J.-Ph. Karr, "Second-order corrections of orders m alpha^6 and m alpha^6(m/M) to the spin-averaged energy in the HD+ and H2+ ions", https://arxiv.org/abs/2506.22164 (2025).
- V. I. Korobov, "Relativistic corrections of order m alpha^6: singular operators and regularization", https://arxiv.org/abs/2505.16645 (2025).
- V. I. Korobov, "Relativistic recoil corrections of order m(Z alpha)^6(m/M): Hydrogen-like atom and hydrogen molecular ion", https://arxiv.org/abs/2506.03644 (2025).
- V. I. Korobov, J.-Ph. Karr, M. Haidar, and Z.-X. Zhong, "Hyperfine structure in the H2+ and HD+ molecular ions at order m alpha^6", Phys. Rev. A 102, 022804 (2020), https://arxiv.org/abs/2006.02691.
- Z.-X. Zhong, P. Yang, V. I. Korobov, C. Li, and Z.-C. Yan, "QED corrections of orders m alpha^6 and m alpha^6(m/M) for HD+ spin-independent rovibrational transitions beyond Born-Oppenheimer approximation", https://arxiv.org/abs/2603.07858 (2026).
- D. T. Aznabayev, A. K. Bekbaev, and V. I. Korobov, "Leading order relativistic corrections to the ro-vibrational spectrum of H2+ and HD+ molecular ions", Phys. Rev. A 99, 012501 (2019), https://arxiv.org/abs/1810.07929.
