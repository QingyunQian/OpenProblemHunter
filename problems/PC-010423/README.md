# PC-10423 · Long-lifetime reduction for static configurations in the pointer rest frame

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-10423) · [Derivation](proof.md) · [Work log](log.md) · [Selected research record](trace/README.md)

**Partial result.** The ħ/E_DP approximation requires ideal bodies at rest in the preferred frame and lifetimes of about 10⁸ s or longer at the largest permitted bandwidth. Nominal 1 μs and 1 s lifetimes instead give coherence times near 1.4 s and 1400 s. The static copper bound is below 0.132 pW/kg.

Moving laboratories and recovery of short Penrose lifetimes remain open.

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/10410#issuecomment-8120666033) discusses the limitation and motivates this revision.

## Reproduction

Run `python3 verify.py` from this directory. See [output](trace/check.txt) and [verification notes](checks.md).

Python 3 standard library arithmetic and analytic derivation.

## References

[Gravity-related heating and improved force bound](https://arxiv.org/abs/2109.14980), [exponential memory in the frozen limit](https://arxiv.org/abs/2406.18494), [radiation](https://doi.org/10.1103/PhysRevLett.132.250203), [XENONnT](https://doi.org/10.1103/2jm3-4976), [Pathfinder](https://arxiv.org/abs/1606.03637), [momentum obstruction](https://arxiv.org/abs/2209.09697).

[Revision in response to review](https://github.com/OpenRSI-Foundation/physics-commons/issues/10410#issuecomment-8120666033) · [Revised argument](proof.md)
