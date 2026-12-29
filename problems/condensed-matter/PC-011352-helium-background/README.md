# PC-11352 · How the helium amplitude estimate depends on the normal-side background

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Official problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-011352/) · [Solution](proof.md) · [Verification](verify.py) · [Output](check.txt) · [Partial research record](log.md)

A joint reanalysis of 66 cold and 20 warm orbital bins yields P = 4.188 with an HC3 statistical scale of 0.067 under a shared regular constant. Allowing a separate effective offset gives 6.29 with scale 3.76. The informative comparison is the measured sensitivity to the offset. The data leave the alternative theoretical estimates unresolved when that offset is unrestricted.

## Reproduction

Run `python3 -B verify.py` with NumPy and SciPy. The supplied [warm bins](normal.csv) and [cold residuals](lower.csv) suffice. To reproduce their extraction from the published [preprint PDF](https://arxiv.org/pdf/cond-mat/0310163), save it as `flight.pdf` and run the following commands. Poppler 24.02.0, Python 3.12, NumPy 2.2.6 and SciPy 1.15.3 were used.

```sh
python3 -B digitize.py flight.pdf cold-check.csv > warm-check.csv
cmp cold-check.csv lower.csv
cmp warm-check.csv normal.csv
```

The [extraction script](digitize.py) checks the source SHA-256 digest `511b648197310787a97b67c7f21d7d4be5898d414649ab8d336f55cc7a91b2f9`. Other versions of the vector converter may encode the same paths differently. Zero in a half-bar column means no nonzero bar was recovered. The CSVs are numerical readings of published plots with attribution below. Pulse-level observations and their covariance were unavailable.

## Sources and scope

- [J. A. Lipa et al., Specific Heat of Liquid Helium in Zero Gravity very near the Lambda Point](https://arxiv.org/pdf/cond-mat/0310163). Figures 15 and 18a, Table II, Eqs. (9) and (10), and the discussion of common backgrounds.
- [M. Hasenbusch, Monte Carlo estimate of the universal amplitude ratio in the three-dimensional XY class](https://arxiv.org/pdf/cond-mat/0607189). Independent lattice comparison, especially the improved-model fits and their correction terms.

Text and data CC BY 4.0. Code Apache-2.0.
