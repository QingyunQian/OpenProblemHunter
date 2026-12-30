# PC-3166 · Matched plasmoid size windows distinguish exponential tails from pooling bias (Partial Result)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | https://github.com/QingyunQian | QingyunQian | solver

[Official problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-003166/) · [Partial result proof](proof.md) · [Verification](verify.py) · [Output](check.txt) · [Research log](log.md)

**Claim:** `partial result`. A direct comparison of two matched solar windows constrained by both the published summaries and the width histograms of Patel et al. (2020, Figs. 6 and 7) gives tight interval likelihood bounds and explicit histogram-compatible witnesses of both signs, showing the ambiguity hidden by a strong pooled power-law preference (> +48.23). Two fivefold cuts of a magnetospheric Cluster size histogram instead give an adversarial-count-robust exponential preference. An idealized size-space balance with assumed parameters and an exact thinning transform show non-identifiability between growth/removal and selection, without testing ion/system scale ratios, reconnection regime, or instrument selection empirically on data.

Run `python3 -B verify.py` using Python 3, NumPy and SciPy. The calculation verifies all summary- and histogram-constrained bounds, explicit witnesses under both `[a,b)` and `(a,b]` binning, Cluster grouped fits under adversarial count errors, and mechanism/thinning checks.

## Sources and scope

- Patel et al. (2020), A&A 644, A158 (`https://www.aanda.org/articles/aa/pdf/2020/12/aa39000-20.pdf`, arXiv e-print `https://arxiv.org/pdf/2010.03326`) supply the solar sample counts, width definition, bounds, means, medians, and Figs. 6–7 width histograms (AIA upward `[0,10,6,0]`, AIA downward `[1,14,3,2]`, K-Cor `[16,4,3,2]` summing to 25 vs text 24, LASCO/C2 `[1,1,3,3,1,0,3,1,0,0,0,1,2,1]` on 330–750 Mm).
- Ji et al. (2023), Fig. 15c (`https://arxiv.org/pdf/2307.07109`) reproduces the Fermo et al. (2011) Cluster histogram used for the independent grouped fit.
- Ji et al. (2022) (`https://arxiv.org/abs/2202.09004`) describe the cross-regime discrepancy.
- Huang and Bhattacharjee (`https://arxiv.org/abs/1211.6708`) study a magnetic-flux distribution.
- The MMS structure survey (`https://arxiv.org/abs/2605.29244`) discusses scale selection in mixed structures. Fluxes and mixed-structure sizes are not substituted for width samples.

### Checking the measurements

The verifier lists the published solar summary inputs, the Fig. 6–7 histogram bin constraints, and the derived Cluster histogram counts. For an independent re-extraction of Cluster Fig. 15c, obtain `https://arxiv.org/pdf/2307.07109` on the verification machine and run `python3 -B verify.py /path/to/2307.07109.pdf`. The optional [reader](jcount.py) checks the file digest and uses Poppler `pdfimages` on page 24. No source figure is distributed.

Text and data CC BY 4.0. Code Apache-2.0.
