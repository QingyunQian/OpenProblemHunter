# PC-12090 · Depth recovery by projected interference in one multislice scan

**Partial result.** The inverse applies to small, known supports meeting the rank conditions. With a full quadratic span, $R$ supported voxels require at least $R^2+2R$ translated positions. The general extended-object problem remains open.

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Official problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-012090/) · [Solution](proof.md) · [Verification](verify.py) · [Output](check.txt) · [Partial research record](log.md)

For a known vacuum margin, arbitrary strong discrete phase screens and a calibrated translated probe, two specimen-independent rank tests guarantee global identifiability. The algorithm projects away the quadratic intensity term and separates first and last scattering depths. It includes an analytic existence proof and a five-layer numerical benchmark.

Run `python3 -B verify.py` using Python 3.12 with NumPy. The calculation checks selected identities and examples. The general argument is in the proof.

## Sources and scope

* [Park et al.](https://arxiv.org/abs/2610.09465) describe depth quantification with multislice ptychography. [Ophus et al.](https://arxiv.org/abs/2611.21903) describe differentiable electron microscopy models.
* [Three-slice phase-ramp challenge](https://github.com/OpenRSI-Foundation/physics-commons/issues/4721) is identified in the public issue index. The official question states the ambiguity. The solution uses the specified vacuum-margin alternative.

Text and data CC BY 4.0. Code Apache-2.0.
