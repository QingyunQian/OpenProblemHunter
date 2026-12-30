# PC-15564 · Solar rotation gaps in 28 years of the OMNI magnetic trace spectrum

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Official problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-015564/) · [Solution](proof.md) · [Verification](verify.py) · [Output](check.txt) · [Partial research record](log.md)

In hourly OMNI2 for 1998–2025, the first gap has 21.3%, 23.6% or 26.0% of mean fP in reference bands 10–20, 20–40 or 30–60 times the rotation frequency. Each of 14 two-year blocks shows a deficit for each reference. The lowest consecutive low-gap center above 80% of the corresponding reference is 3.61, 2.76 or 2.33 μHz. These are total gap-window powers. Unresolved harmonic wings permit only an upper bound on the underlying continuum.

Run `python3 -B verify.py` using Python 3 with NumPy, SciPy and access to the public NASA archive on the first run. The calculation checks selected identities and examples. The general argument is in the proof.

To use an existing read-only collection, run `OMNI_DATA_DIR=/path/to/annual-files python3 -B verify.py`. That directory must contain `omni2_1998.dat` through `omni2_2025.dat`. This option disables directory creation and downloads. Without it the script downloads missing files into `omni/` beneath the working directory. Both modes validate hourly timestamps and the combined SHA-256 of the analysis snapshot.

## Sources and scope

* [NASA OMNIWeb field definitions](https://omniweb.gsfc.nasa.gov/html/ow_data.html), [SPDF data description](https://spdf.gsfc.nasa.gov/pub/data/omni/low_res_omni/omni2.text) and [annual hourly OMNI2 archive](https://spdf.gsfc.nasa.gov/pub/data/omni/low_res_omni/) supply the input series. We acknowledge NASA SPDF and the contributing spacecraft teams. The NASA data remain at source under their own terms.
* [Wang et al.](https://arxiv.org/abs/2507.16053) discuss long-period bin powers. [Two types of inverse-frequency range](https://arxiv.org/abs/2506.17523) provides context for the rotation harmonics. The analysis here tests inter-harmonic power on a separate, longer all-wind product.

Text and data CC BY 4.0. Code Apache-2.0.
