# PC-11903 · What a three-frame flare-ribbon slope can recover

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Official problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-011903/) · [Solution](proof.md) · [Verification](verify.py) · [Output](check.txt) · [Partial research record](log.md)

For the reported fast IRIS episode, the measured ratio averages the directional mapping gradient over a nominal 17.48 km transverse sweep. Force-free magnetic maps with arbitrarily different peak norms can give identical sampled images. Explicit response kernels and calibrated numerical counterfactuals separate smoothing, offsets, visibility and blending, and give conditions excluding a broad centered core.

Run `python3 -B verify.py` using Python 3.12 with SciPy. The calculation checks selected identities and examples. The general argument is in the proof.

## Sources and scope

* [Lörinčík et al., Nature Astronomy](https://doi.org/10.1038/s41550-024-02396-4), Results and Methods, provide the measured inputs and the degradation test.
* [QSL review](https://link.springer.com/article/10.1007/s11207-025-02549-2) discusses possible deposition, plasma-response and offset effects. [The later survey](https://arxiv.org/abs/2606.27641) provides additional context for rapid slippage. No independent coronal map is inferred from these sources.

Text and data CC BY 4.0. Code Apache-2.0.
