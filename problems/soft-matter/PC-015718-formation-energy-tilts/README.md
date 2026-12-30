# PC-15718 · The parent-energy contrast behind a glass formation slope

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Official problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-015718/) · [Solution](proof.md) · [Verification](verify.py) · [Output](check.txt) · [Partial research record](log.md)

**Partial result.** A finite two-population landscape gives the count slope Δ(1−p) plus a finite-size correction of order 1/M while a separate structural population changes the pinching scale. An exact variance mismatch measures deviations. The published cold-window decomposition is 4.71 − 1.43 = 3.28. The model takes Δ as input and does not predict the soft-sphere value near 3.3 from its microscopic interactions.

Run `OPENBLAS_NUM_THREADS=1 python3 -B verify.py` with Python and NumPy. The script contains the approximate marker coordinates, calibration ticks, fits, omission tests and a separate numerical check of the energy identity. The finite-population example uses a separate dimensionless energy model. The comparison with existing glass simulations is a reanalysis of published measurements. It does not generate new glass configurations.

## Audit the readings

Render the linked PDFs with Poppler. The coordinates in the script are image pixels from the top left of the following crops. Use the first, second and third references respectively as A.pdf, B.pdf and C.pdf.

```sh
pdftoppm -f 4 -l 4 -singlefile -png -r 192 -x 800 -y 80 -W 735 -H 700 A.pdf freq
pdftoppm -f 5 -l 5 -singlefile -png -r 192 -x 130 -y 900 -W 745 -H 508 A.pdf count
pdftoppm -f 9 -l 9 -singlefile -png -r 384 -x 230 -y 190 -W 1420 -H 1770 B.pdf twod
pdftoppm -f 7 -l 7 -singlefile -png -r 152 -x 645 -y 95 -W 590 -H 575 C.pdf stickyA
pdftoppm -f 8 -l 8 -singlefile -png -r 152 -x 645 -y 815 -W 590 -H 735 C.pdf stickyW
```

| PDF | SHA-256 |
|---|---|
| A | `8e5da4eb7b6d50303c226938c23f19b68e67451eb6d1f87078734d78fceea3fd` |
| B | `0071c06392a6e63ea455f5a55fd6849c8983b14045c7da8dcaea8af807eca68a` |
| C | `f734dc11b28123d1c583e088ec752b068128a01eb70837851d19550cf0b86146` |

Read symbol centers, allowing for superposed lines and different marker shapes. Frequencies from triangular symbols use their location on the connecting line. The plotted precision is limited. Vertical reading tolerances are sensitivity assumptions, with abscissas fixed, and do not describe sampling uncertainty. The original articles retain their respective licenses.

## Sources and scope

- [Rainone, Bouchbinder and Lerner, Pinching a glass reveals key properties of its soft spots](https://arxiv.org/pdf/1911.07744), Figs. 4 and 5, the original count and dipole response.
- [Richard, Kapteijns and Lerner, Detecting low-energy quasilocalized excitations in computer glasses](https://arxiv.org/pdf/2303.12887), Fig. 9 and Appendix A. The plotted dipole frequencies are their comparison series. The [article record](https://arxiv.org/abs/2303.12887) identifies this study.
- [González-López et al., Mechanical disorder of sticky-sphere glasses II](https://pure.uva.nl/ws/files/75877734/PhysRevE.103.022606.pdf), Figs. 8, 10 and 12 and the discussion of nearly invariant mode counts.
- [Ji et al., Thermal origin of quasi-localised excitations in glasses](https://arxiv.org/pdf/1912.10537), excitation energies, kinetic barriers and finite annealing times.

Text and data CC BY 4.0. Code Apache-2.0.
