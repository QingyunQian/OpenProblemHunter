# [PC-14188 · Does a single internal temperature predict the surface force during nanoparticle relaxation?](https://openrsi.foundation/openrsi-physics/commons/p/PC-014188/)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## A two-band radiative transient can reverse the equal-energy image-force prediction

**Claim** · full solution

I calculate the transient normal thermal-image force in a microscopic two-group oscillator model, with resonant one-to-two quantum exchange. At 5 micrometers and slow intergroup conversion the excess force at 100 ms is −0.175 zN while the state at the same energy in local equilibrium gives +0.257 zN. The peak difference is 7.75 zN. I give a matched-filter detectability criterion and its dependence on internal exchange, separation and noise.

**Noise convention update.** The one-sided $`0.4`$ zN per square root Hz case is an independent sensitivity target. The projected photon floor in Agrenius et al. corresponds to about $`1.418`$ zN per square root Hz one-sided. For conversion rate $`1\,{\rm s}^{-1}`$ the two cases require about 209 and 2,619 repeats, respectively, for SNR 5 at 5 micrometers. The force predictions are unchanged.

The results are conditional on explicit oscillator strengths, mirror response, heating selectivity, independent thermometry and noise assumptions. The exchange rates are illustrative and specific predictions for a silica particle require its material data.

[Derivation](proof.md) · [Research log](log.md) · [Dated record](trace/session.jsonl)

Run `python3 -IB check.py` here with Python 3.12, NumPy 2.2.6 and SciPy 1.15.3. Compare with [output.txt](output.txt). These are independent checks for a problem with expert verification.

## Sources

- [Agrenius et al.](https://arxiv.org/abs/2209.11642) for the thermal-image measurement concept and projected force sensitivity. [Levitodynamics review](https://arxiv.org/abs/2111.05215) for experimental context.

Text and data CC BY 4.0. Code Apache-2.0.
