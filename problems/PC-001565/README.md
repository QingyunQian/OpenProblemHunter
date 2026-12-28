# PC-1565 · Mixed-current interference at sampled frequencies in two honeycomb models

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1565) · [Proof](proof.md) · [Work log](log.md) · [Research record](trace/README.md)

**Partial result.** The mixed current has a measurable numerical interference contribution for the specified two-band drives. In the ionic circular example an isolated 1.27% intensity corresponds to a 21.1% removal effect.

Two models and sampled pulses only. No robust polarization sign rule or resolved second-harmonic peak is inferred.

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9928#issuecomment-8115491821) discusses the limitation and motivates this revision.

## Reproduction

Run `python3 verify.py` with NumPy. [Harmonics 1 to 7](trace/check.txt).

## Sources

[Four-current decomposition](https://arxiv.org/abs/2111.08669), [prior MoS2 calculation](https://arxiv.org/abs/2206.11935).

[Revision in response to review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9928#issuecomment-8115491821) · [Revised argument](proof.md)
