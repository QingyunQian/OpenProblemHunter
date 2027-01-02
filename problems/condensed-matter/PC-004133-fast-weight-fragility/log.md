# Reproduction notes

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

In a working copy run `python3 analysis_fig.py`. The [script](analysis_fig.py) computes the through-origin fit, delete-one predictions, a mean-only baseline, a sensitivity envelope for bounded coordinate errors, structural rate derivatives and normalization integrals. The six input rows are ordered by increasing area ratio. Ratios are rounded to 0.01 and fragilities to the nearest unit. The monotone ordering is descriptive. The sample was published to illustrate a correlation, so a permutation count should not be used for statistical inference here.

To repeat the digitization use the [open-access review](https://mdpi-res.com/d_attachment/entropy/entropy-24-01101/article_deploy/entropy-24-01101.pdf). With Poppler and Pillow, in a scratch directory containing a copy of the script and the paper as glass.pdf, run

```sh
pdfimages -f 27 -l 27 -png glass.pdf figG27
python3 analysis_fig.py figG27-001.png
```

Confirm that the selected panel is Fig. 20(b), 912 by 696 pixels. The left axis is at horizontal pixel 164 and the 0.20 tick at 716. Vertical positions 545 and 47 represent 0 and 100. Centroids use connected blue pixels, with a minimum component size to reject artifacts. Six markers are required. Pixel-level variation in small digits is immaterial after rounding. Spectral weights come from the published decomposition. The curve drawn through the scatter plot is excluded from the fit.

Expected checks include a common slope near 490, delete-one mean absolute error about 7, and unit areas to within the displayed integration tolerance. The full equations and qualifications are in the [paper](submission/solution.md).
