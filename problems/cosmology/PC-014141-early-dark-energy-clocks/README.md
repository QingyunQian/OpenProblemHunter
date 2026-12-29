# PC-14141 · Stellar clock tests of the high-Hubble tail of axion early dark energy

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Official problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-014141/) · [Solution](proof.md) · [Verification](verify.py) · [Output](check.txt) · [Partial research record](log.md)

In a moment reconstruction of the published n = 3 fit, the 72–74 km/s/Mpc slice leaves about 13.02 Gyr. Two independent types of stellar clock each show about 2.3 standard deviations of tension with that slice. The complete fit is much less discrepant. The clocks' systematic covariance matters to the joint significance.

Run `python3 -B verify.py` using Python 3 with NumPy and SciPy. The calculation checks selected identities and examples. The general argument is in the proof.

## Sources and scope

* [Boylan-Kolchin & Weisz, Table 1](https://arxiv.org/pdf/2103.15825) supplies fit moments and the model.
* [EDE review](https://arxiv.org/pdf/2302.09032) gives the local ladder scale and age context.
* [Valcin et al.](https://arxiv.org/pdf/2603.04872) and [Banik et al., revised abstract](https://arxiv.org/abs/2607.00764) supply the two stellar summaries. The calculation propagates published summaries. No raw chains or stellar catalogues are required.

Text and data CC BY 4.0. Code Apache-2.0.
