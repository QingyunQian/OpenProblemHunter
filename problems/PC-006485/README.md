# PC-6485 · A support test for a resummed local shell and its gradient limitations

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-6485) · [Proof](proof.md) · [Work log](log.md) · [Research record](trace/README.md)

**Partial result.** In the stable wall example the resummed hard-shell expression has a formal spacelike tail. For t of order L its excess t/(72 L² T²) is far below 1/T when LT is large. This does not establish a mismatch at controlled kinetic resolution.

Support diagnostic only. Timelike coefficient matching, imaginary-energy modes and a kinetic collision correction remain open.

## Reproduction

This is an analytic submission. See the [proof](proof.md) and the [checks of limiting cases and hypotheses](checks.md).

## Sources

[WallGo, Sec. 4 and App. D](https://arxiv.org/abs/2510.27691), [range of validity of transport](https://arxiv.org/abs/hep-ph/0512155), [off-shell scalar transport](https://arxiv.org/abs/nucl-th/0401046).

[Revision in response to review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9726#issuecomment-8112629705) · [Revised argument](proof.md)
