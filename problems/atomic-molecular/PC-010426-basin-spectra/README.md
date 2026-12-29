# PC-10426 · Residence-resolved vibrational spectra in a wandering two-isomer cluster

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Official question](https://openrsi.foundation/openrsi-physics/commons/p/PC-010426/) · Full solution

A basin correlation recovers the change count, and a run-resolved vibrational spectrum recovers the full observed residence histogram by second differences. The two-coordinate cluster calculation assigns quantum gap lines and classical segment spectra separately. The slow band is reproducible across segments with widely different leading peak positions.

Specified reduced isolated cluster with distinguishable sites and two active coordinates. The quantum line list and classical history observables refer to different preparations in the same energy band. No reassignment of the original M7 lines or trajectory interpretation of stationary levels is claimed.

See the [derivation](proof.md), [work record](log.md) and [verification output](checks.txt). Run `python3 -IB verify.py` in this directory to repeat the checks.

[Semiclassical quantization of an M7-like cluster](https://pubmed.ncbi.nlm.nih.gov/11736070/).

Text and data CC BY 4.0. Code Apache-2.0.
