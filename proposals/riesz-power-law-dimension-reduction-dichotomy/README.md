# Power-Law Riesz Energy Dimension-Reduction Dichotomy

This directory contains a Physics Commons `[New problem]` proposal and deterministic calibration/verification suite for the power-law Riesz equilibrium dimension-reduction problem posed by R. Womersley and E. B. Saff (*Open problems UP24*, `arXiv:2504.04845v1`, Section 1, Question 1.2) and D. Chafaï, R. W. Matzke, E. B. Saff, M. Q. H. Vu, and R. S. Womersley (*Potential Analysis* **63**, 705–738, 2025; `arXiv:2405.00120v1`, Section 1.3).

## Problem Summary

For $d \ge 2$, $-2 < s < d$, $\gamma > 0$, and $\alpha > \max\{0, -s\}$, let $\mu_{\mathrm{eq}} \in \mathcal{P}(\mathbb{R}^d)$ be the unique equilibrium measure minimizing the Riesz $s$-energy with power-law radial external field $V(x) = \frac{\gamma}{\alpha}\|x\|^\alpha$. By Theorem 1.2 of `arXiv:2405.00120v1`, $\operatorname{supp}(\mu_{\mathrm{eq}})$ is a single $(d-1)$-dimensional sphere $\mathbb{S}_{R_*}^{d-1}$ if and only if $-2 < s < d - 3$ and $\alpha \ge \alpha_{s,d}$.

- **Open question:** Outside the single-sphere regime $\{-2 < s < d - 3,\ \alpha \ge \alpha_{s,d}\}$, must $\operatorname{supp}(\mu_{\mathrm{eq}})$ always have full Hausdorff dimension $d$, or does dimension reduction ($\dim_H(\operatorname{supp}(\mu_{\mathrm{eq}})) < d$) occur for some power-law pair $(s, \alpha)$ in the complementary region?

## Files

- `verify.py`: Pure Python 3 standard library verification and calibration suite (`1.61 s` runtime).
- `verification_output.txt`: Verbatim stdout from `python3 -W error -B verify.py`.
- `title.txt` / `issue.md`: Draft Physics Commons issue title and exact 12-heading body matching `.github/ISSUE_TEMPLATE/submit-problem.yml`.

## Usage

```bash
python3 -W error -B verify.py
```
