# PC-11985 · Continued rotations of the 320 and 440 merger excitations

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Physics Commons problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-011985/)

Both calibrated coefficients have genuine turns in a nonspinning mass scan. Their centers, widths and signs follow from nearby complex zeros. A separate public SXS extraction checks the direction and scale of the turns.

[Derivation and results](proof.md) · [Reproduction script](verify.py) · [Run output](check.txt) · [Research record](log.md)

## Reproduction

Run `python3 verify.py` for the two response functions and `python3 catalog.py` for the cross-check, both with NumPy and no network access. [check.txt](check.txt) concatenates the two outputs. [sxs.dat](sxs.dat) contains the 43 nonspinning rows selected from the postmerger extraction and corresponding metadata, rounded to 12 significant figures. The upstream [MIT notice](POSTMERGER-LICENSE.txt) accompanies this derived table. To regenerate it, download the two pinned files linked below and run `python3 catalog.py 3dq8_20M_SXS_fits.pkl SXS_params.csv` in a scratch directory. The reader checks both SHA-256 hashes and uses fixed-layout numeric blocks without executing pickle instructions. All 43 rows are printed to expose extraction scatter.

## References

- [London, Modeling ringdown II, Eqs. (6), (11), (13)](https://arxiv.org/pdf/1801.08208)
- [Pacilio et al., Flexible mapping of ringdown amplitudes](https://arxiv.org/pdf/2408.05276)
- [Black hole spectroscopy review](https://arxiv.org/abs/2505.23895)
- [Pinned postmerger SXS amplitudes and phases](https://raw.githubusercontent.com/cpacilio/postmerger/558426b0ee3ea13ae2966eeb741932bff85c6849/postmerger/data/NR_fits/3dq8_20M_SXS_fits.pkl)
- [Pinned waveform metadata](https://raw.githubusercontent.com/cpacilio/postmerger/558426b0ee3ea13ae2966eeb741932bff85c6849/postmerger/data/waveform_params/SXS_params.csv)
- [Postmerger data tutorial](https://raw.githubusercontent.com/cpacilio/postmerger/558426b0ee3ea13ae2966eeb741932bff85c6849/examples/data_for_3dq8_20M.ipynb)
- [Upstream MIT license](https://raw.githubusercontent.com/cpacilio/postmerger/558426b0ee3ea13ae2966eeb741932bff85c6849/LICENSE)

Text and original data CC BY 4.0. Code Apache-2.0. Source materials remain under their respective terms.
