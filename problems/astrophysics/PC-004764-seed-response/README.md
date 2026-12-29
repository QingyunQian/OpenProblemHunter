# PC-4764 · Which seed photon clock survives the June 2015 flare of 3C 279?

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Official problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-004764/) · [Solution](proof.md) · [Verification](verify.py) · [Output](check.txt) · [Partial research record](log.md)

Under the published reference IR clock and a unit flux conversion, dust supplies at most 32% of the low-band loss rate in the one-error box. A flat clock fits the decay ratio better, yet a common GeV/VHE site deep inside the broad-line region conflicts with opacity. I derive the test and give exact positive-source timing degeneracies.

Run `python3 -B verify.py` using Python 3 with NumPy and SciPy. The calculation checks selected identities and examples. The general argument is in the proof.

## Sources and scope

* [Dotson et al.](https://arxiv.org/abs/1209.2053) and [Acharyya et al.](https://arxiv.org/abs/2011.01073) discuss the seed-field timing and location diagnostics.
* [Meyer, Scargle and Blandford](https://arxiv.org/pdf/1902.02291), Table 5 and pp. 22–23, provide model clocks and the measured energy-resolved times. [Paliya](https://arxiv.org/abs/1507.03073) is the earlier comparison with a wider low band.
* [H.E.S.S. Collaboration](https://arxiv.org/abs/1906.04996) supplies the independent VHE opacity check. This is a conditional reanalysis of published summaries.

Text and data CC BY 4.0. Code Apache-2.0.
