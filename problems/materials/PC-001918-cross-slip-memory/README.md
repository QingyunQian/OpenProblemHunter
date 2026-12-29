# PC-1918 · A conservative hydrogen cloud and a slip-plane memory law

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Official question](https://openrsi.foundation/openrsi-physics/commons/p/PC-001918/) · Full solution

A driven two-sector cloud on a carbon-modified screw core gives a finite kinetic law for glide, cross-slip and localization. In a matched-stress example, increasing the refresh-to-diffusion ratio from 0.1 to 10 raises cross-slip activity by a factor of 2.94, yet the plane imbalance over equal slip grows from 0.239 to 0.926. Hydrogen-free and carbon-free controls separate the two effects.

The request is for a model. Energies and times in the worked example are nondimensional sensitivity inputs. The localization observable concerns slip confined to a plane family, without a quantitative fracture prediction.

See the [derivation](proof.md), [work record](log.md) and [verification output](checks.txt). Run `python3 -IB verify.py` in this directory to repeat the checks.

[Cross-scale study of synergistic hydrogen embrittlement](https://pmc.ncbi.nlm.nih.gov/articles/PMC12184367/) and [screw segregation in bcc iron](https://arxiv.org/abs/2606.26782).

Text and data CC BY 4.0. Code Apache-2.0.
