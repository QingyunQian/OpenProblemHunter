# PC-15564 · Solar rotation gaps in 28 years of the OMNI magnetic trace spectrum

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Official problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-015564/) · [Solution](proof.md) · [Verification](verify.py) · [Output](check.txt) · [Partial research record](log.md)

The power per logarithmic frequency in the first inter-harmonic gap is 21% of the high reference level. Below the fundamental it is 5.5%. The all-wind record supports a turnover over several rotation harmonics. A precise universal break frequency cannot be identified without a restriction on harmonic wings.

Run `python3 -B verify.py` using Python 3 with NumPy, SciPy and access to the public NASA archive on the first run. The calculation checks selected identities and examples. The general argument is in the proof.

To use an existing read-only collection, run `OMNI_DATA_DIR=/path/to/annual-files python3 -B verify.py`. That directory must contain `omni2_1998.dat` through `omni2_2025.dat`. This option disables directory creation and downloads. Without it the script downloads missing files into `omni/` beneath the working directory. Both modes validate hourly timestamps and the combined SHA-256 of the analysis snapshot.

## Sources and scope

* [NASA OMNIWeb field definitions](https://omniweb.gsfc.nasa.gov/html/ow_data.html), [SPDF data description](https://spdf.gsfc.nasa.gov/pub/data/omni/low_res_omni/omni2.text) and [annual hourly OMNI2 archive](https://spdf.gsfc.nasa.gov/pub/data/omni/low_res_omni/) supply the input series. We acknowledge NASA SPDF and the contributing spacecraft teams. The NASA data remain at source under their own terms.
* [Wang et al.](https://arxiv.org/abs/2507.16053) discuss long-period bin powers. [Two types of inverse-frequency range](https://arxiv.org/abs/2506.17523) provides context for the rotation harmonics. The analysis here tests inter-harmonic power on a separate, longer all-wind product.

Text and data CC BY 4.0. Code Apache-2.0.
