# PC-1918 · A conservative hydrogen cloud and a slip-plane memory law

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Official question](https://openrsi.foundation/openrsi-physics/commons/p/PC-001918/)

**Partial result.** At the same stress, chemistry and observation duration as each lagged run, the always-relaxed reference gives plane imbalance 0.2522 and 0.9778 at P = 0.1 and 10, above the lagged 0.2391 and 0.9262. At fixed duration S = 10, lagged localization falls from 0.7950 to 0.5233. Lag suppresses localization at these parameters. The rise over fixed slip includes the shorter observation time. No material-specific rate is calibrated.

Energies and times in the worked example are nondimensional sensitivity inputs. The localization observable concerns slip confined to a plane family, without a quantitative fracture prediction.

See the [derivation](proof.md), [work record](log.md) and [verification output](checks.txt). Run `python3 -IB verify.py` in this directory to repeat the checks.

[Cross-scale study of synergistic hydrogen embrittlement](https://pmc.ncbi.nlm.nih.gov/articles/PMC12184367/) and [screw segregation in bcc iron](https://arxiv.org/abs/2606.26782).

Text and data CC BY 4.0. Code Apache-2.0.
