# PC-9305 · A PA5 differential rotation survives covariance bounds but the cut shift is small

**Partial result.** The PA5 data quantify a differential band angle and constrain its response to changing the multipole range. They do not distinguish a particular hardware cause. Identifying that cause remains open.

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Official problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-009305/) · [Solution](proof.md) · [Verification](verify.py) · [Output](check.txt) · [Partial research record](log.md)

The DR6 estimates support a positive effective f150 minus f090 angle near 0.2 degrees. The change on extending the multipole range is small after allowing for the covariance of nested fits. A common optical rotation cannot generate the contrast. Its physical origin is not uniquely identifiable from these angles.

Run `python3 -B verify.py` using Python 3 with NumPy and SciPy. The calculation checks selected identities and examples. The general argument is in the proof.

## Sources and scope

* [ACT DR6, Sec. 4.4 and Fig. 9](https://arxiv.org/pdf/2503.14452) and [follow-up angle analysis](https://arxiv.org/pdf/2509.13654).
* [NASA release notes](https://lambda.gsfc.nasa.gov/product/act/act_dr6.02/act_dr6.02_pspipe_spectra_cov_info.html), [release code](https://raw.githubusercontent.com/simonsobs/PSpipe/master/project/ACT_DR6/python/postlikelihood/spectra_release.py) and [the 50-bin-width archive](https://lambda.gsfc.nasa.gov/data/act/pspipe/spectra_and_cov/act_dr6.02_spectra_and_cov_binning_50.tar.gz). The verifier checks SHA-256 and reads files in memory. To use a read-only cache set ACT_DATA_DIR to a directory containing the archive named binning_50.tar.gz.

Text and data CC BY 4.0. Code Apache-2.0.
