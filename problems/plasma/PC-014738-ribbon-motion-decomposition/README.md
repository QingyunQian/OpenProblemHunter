# PC-14738 · Separating motion of a ribbon distortion from magnetic slippage

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Official problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-014738/) · [Solution](proof.md) · [Verification](verify.py) · [Output](check.txt) · [Partial research record](log.md)

A local flux rope can add to, mask or reverse the apparent drift. Its motion is already included in a full time-dependent field-line mapping. A fixed-label slip, a moving feature center and a brightness maximum need not have even similar speeds. The solution gives a voltage-gradient test and two exact three-dimensional examples.

Run `python3 -B verify.py` using Python 3 with NumPy and SciPy. The calculation checks selected identities and examples. The general argument is in the proof.

## Sources and scope

[Wyper and Pontin, localized twist](https://arxiv.org/abs/2108.10966), [Chouliaras et al., tracking magnetic spirals](https://arxiv.org/abs/2606.13291), [Li et al., 31-flare IRIS sample](https://arxiv.org/abs/2606.27641), [Chen et al., light-bridge ribbon](https://arxiv.org/abs/2603.22940).

Text and data CC BY 4.0. Code Apache-2.0.
