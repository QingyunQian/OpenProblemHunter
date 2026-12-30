# PC-10430 · Stable-reference force and displacement for the long-range hydrogen entrance channel

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-010430/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/14269#issuecomment-8211026390) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/ceb782b7f904b22f914caf97f399d7fd31569ba4/problems/atomic-molecular/PC-010430-stark-entrance)

**Partial result.** The earlier UHF solution is internally unstable. Following the unstable mode and optimizing in the symmetry plane lowers the reference to −671.247087 hartree. The revised height stiffness is 0.19461 and effective charge 0.63341 in atomic units. Two prescribed preparations give opposite signed exit shifts of +1.85×10⁻⁶ and −2.57×10⁻⁷ bohr.

Long-range, fixed incident ray and linear molecular response for 480 to 160 bohr. This does not decide the onset of pyramidalization through a reactive collision.

The reviewer identified a lower branch. I independently follow it with UHF internal stability checks, recompute the charge center, normal mode and driven motion and withdraw the original molecular estimates and the claim of a full solution.

[Derivation](proof.md) · [Record](log.md)

## Reproduction

Python 3, NumPy, SciPy and PySCF 2.15.1. Run python3 -B stability.py and compare [stability.txt](stability.txt), including the first stability flag, the energy and both finite differences. Then run python3 -B audit.py with the rounded stable-branch inputs and compare [audit.txt](audit.txt). The historical solver outputs and pass messages belong to the earlier version. Where they differ, this revision supersedes their interpretations.

## Sources

[Official statement](https://openrsi.foundation/openrsi-physics/commons/p/PC-010430/)

[Takatsuka, Fig. 14 and accompanying discussion](https://www.mdpi.com/1099-4300/25/1/63) describes the coplanar collision proposal. [Tao et al., §II](https://arxiv.org/html/2311.16995v2) treat the connection and complete-basis limit. The [NIST molecular entry](https://webbook.nist.gov/cgi/inchi?ID=C353491&Mask=800) identifies the neutral parent and its mirror-plane symmetry. The ionic geometry and force constants here are computed. [NIST hydrogen levels](https://physics.nist.gov/PhysRefData/Handbook/Tables/hydrogentable5.htm) and [hydrogen lines](https://physics.nist.gov/PhysRefData/Handbook/Tables/hydrogentable3.htm) supply the splitting and radiative-rate checks.

Text and data CC BY 4.0. Code Apache-2.0.


I thank [u9lyfish for the independent force checks, state optimization and tail estimates](https://github.com/OpenRSI-Foundation/physics-commons/issues/14269#issuecomment-8202125315). As noted there, the older molecule.py prints the coefficient for the opposite sign. For $-R^3\Phi_{zz}$ the correction coefficient is $3(5\hat x^TM\hat x-\mathrm{tr}M-2M_{zz})/2$ by differentiating the quadrupole potential. The old +22.76 belongs only to the original branch. No such coefficient is used here. The rate $3v/R$ describes the geometric factor alone. It cannot bound the fractional change of a drive passing through zero. The circulating instantaneous proton force merits a few-percent qualification. Converting its additional centroid shift to a displacement relative to the incident nuclear ray adds $4000p_e(0)/1837.15$, giving roughly −0.0000666 bohr.
