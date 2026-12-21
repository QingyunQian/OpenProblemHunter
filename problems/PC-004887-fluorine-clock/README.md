# PC-4887 · Fluorine spin memory and a resolved thorium clock line

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

[Question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-4887) · [Proof](proof.md) · [Work record](log.md) · [Trace](trace/development.jsonl) · [Check output](check_output.txt)

[Model and predictions](proof.md) for a nominal 90-degree defect, 77 K, 0.20 T and a specified quadrupole branch. The Ramsey calculation distinguishes static from dynamic broadening by measuring both the second and fourth spectral moments and comparing resolved lines. The infinite exterior is controlled for the rms width. The large-box product treats the exterior as decoupled static spectators. The new [finite-shell test](exterior_test.py) includes longitudinal backaction in both branches. Run python3 -B exterior_test.py to reproduce [these results](exterior.txt).

![Finite spin cluster comparison](clock.png)

### Reproduction

In this directory on a CPU with Python 3.12.3, NumPy 2.4.3, SciPy 1.17.1 and Matplotlib 3.10.8, run with assertions enabled

~~~sh
bash run.sh
~~~

The script runs two full diagonalizations in parallel with the conditional sector calculation. It uses up to six BLAS threads total, writes logs in place, and creates intermediate NPZ arrays locally on the compute host. Those arrays are regenerated from the source, with no external data download. Allow several GB of memory. The two field choices 0 and 1 denote [001] and [111]. The alternative 14-spin cluster B is printed as −14.

* [Spectroscopic and exchange inputs](params.txt)
* [Finite spectra](bath_output.txt) at Gaussian standard deviations 200, 500 and 1000 Hz. Each width in Hz is followed by the number of half-height intervals. Times are 0.05, 0.1, 0.2, 0.4, 0.8 and 1.6 ms.
* [Large-box calculations](bulk_output.txt) and [resolution checks](check_output.txt)
* Full nonsecular tests in [axial](full001.txt) and [tilted](full111.txt) fields

Text, data and original plot CC BY 4.0. Original code Apache-2.0.
