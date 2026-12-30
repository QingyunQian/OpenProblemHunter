# PC-15836 · A sharp one-step crossing bound and an audit of four rotation cuts

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-015836/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/13814#issuecomment-8206815674) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/b68647dc57922ca9ee2b61b0d6298e2309071f7a/problems/nonlinear-dynamics/PC-015836-complex-unstable-partial-barrier)

**Partial result.** The raw outward count exceeds or equals the completed transition count, with an explicit nonnegative decomposition of the excess. The last-visited basin attains equality. Across the four implemented cuts the minimum observed raw ratios are 2.8, 4.8, 5.6 and 52.2.

The estimates describe the specified numerical cuts. I withdraw the strict all-surface assertion, the Koopman and resistance bounds, the Fokker–Planck ratios and the inference of a unique barrier mechanism.

The reviewer supplied the last-visited equality example. This revision gives a crossing-count identity with equality conditions and reads back the implemented cut results only.

[Derivation](proof.md) · [Record](log.md)

## Reproduction

Python 3. Run python3 -B audit.py against [verification_output.txt](verification_output.txt). It extracts the printed Check 5 ratios and independently enumerates circular histories of length seven. Compare [audit.txt](audit.txt). The historical solver outputs and pass messages belong to the earlier version. Where they differ, this revision supersedes their interpretations.

## Sources

- J. Stoeber and A. Baecker, Geometry of complex instability and escape in four-dimensional symplectic maps, Phys. Rev. E 103, 042208 (2021): https://arxiv.org/abs/2009.00970
- M. Firmbach, A. Baecker, and R. Ketzmerick, Partial barriers to chaotic transport in 4D symplectic maps, Chaos 33, 013125 (2023): https://arxiv.org/abs/2210.09863
- J. Stoeber, A. Baecker, and R. Ketzmerick, Quantum transport through partial barriers in higher-dimensional systems, Phys. Rev. Lett. 132, 047201 (2024): https://arxiv.org/abs/2308.01162
- J. D. Meiss, Thirty years of turnstiles and transport, Chaos 25, 097602 (2015): https://arxiv.org/abs/1501.04364
