# PC-15121 · Two positive-pressure distance fits pass the SDSS growth test

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Official problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-015121/) · [Solution](proof.md) · [Verification](verify.py) · [Output](check.txt) · [Partial research record](log.md)

For zero rest-frame dark sound speed, two published joint best fits with positive dark pressure pass a four-coordinate SDSS RSD test without refitting their primordial amplitude. The calculation propagates the velocity observable through the radiation and matter eras.

Run `python3 -B verify.py` using Python 3.12 with NumPy and SciPy, GNU make and C/C++ compilers on Linux. Set OMP_NUM_THREADS, OPENBLAS_NUM_THREADS and MKL_NUM_THREADS to 1. The calculation checks selected identities and examples. The general argument is in the proof.

## Sources and scope

[Joint fits and fluid closure](https://arxiv.org/html/2608.04763v1), [growth study with fixed DE](https://arxiv.org/html/2607.18234v1), [CLASS 3.3.4.0](https://pypi.org/project/classy/3.3.4.0/), [BOSS](https://arxiv.org/abs/1607.03155), [SDSS DR16](https://arxiv.org/abs/2007.08991), [LRG data](https://raw.githubusercontent.com/CobayaSampler/bao_data/master/sdss_DR16_BAOplus_LRG_FSBAO_DMDHfs8.dat), [LRG covariance](https://raw.githubusercontent.com/CobayaSampler/bao_data/master/sdss_DR16_BAOplus_LRG_FSBAO_DMDHfs8_covtot.txt), [QSO data](https://raw.githubusercontent.com/CobayaSampler/bao_data/master/sdss_DR16_BAOplus_QSO_FSBAO_DMDHfs8.dat), [QSO covariance](https://raw.githubusercontent.com/CobayaSampler/bao_data/master/sdss_DR16_BAOplus_QSO_FSBAO_DMDHfs8_covtot.txt).

The verifier downloads the pinned CLASS source archive from PyPI, checks SHA-256 and builds in a new temporary directory. Set `CLASS_DATA_DIR` to a read-only directory containing `classy-3.3.4.0.tar.gz` for offline use. The growth vector and covariance are transcribed in the code. The distance minima are published inputs.

Text and data CC BY 4.0. Code Apache-2.0.
