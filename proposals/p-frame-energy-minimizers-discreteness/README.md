# Discreteness of $p$-Frame Energy Minimizers on Spheres for Non-Even $p > 2$

This directory contains a Physics Commons `[New problem]` proposal and deterministic calibration/verification suite for the $p$-frame energy discreteness conjecture (D. Bilyk, A. Glazyrin, R. Matzke, J. Park, and O. Vlasiuk, *J. Funct. Anal.* **280**, 108995, 2021; *Rev. Mat. Iberoam.* **38**, 1129–1160, 2022; D. Bilyk in *Open problems UP24*, `arXiv:2504.04845v1`, Section 4, Conjecture 4.1; updated with J. Park, `arXiv:2609.32973v1`, September 2026).

## Problem Summary

For $d \ge 2$ and real $p > 2$ with $p \notin 2\mathbb{N}$, consider the $p$-frame energy on the unit sphere $\mathbb{S}^{d-1} \subset \mathbb{R}^d$:
$$I_p(\mu) := \iint_{\mathbb{S}^{d-1} \times \mathbb{S}^{d-1}} |\langle x, y \rangle|^p\,d\mu(x)\,d\mu(y), \qquad \mu \in \mathcal{P}(\mathbb{S}^{d-1}).$$

- **Open question:** Must every global minimizer $\mu \in \mathcal{P}(\mathbb{S}^{d-1})$ of $I_p(\mu)$ have finite support? While Park (`arXiv:2609.32973v1`, Sep 2026) proved finite support for all reduced rationals $p = a/b$ with $b \ge d$ (and finite-support replacements for all rationals), the conjecture remains completely open for all odd integers $p = 3, 5, 7, \dots$ on every $\mathbb{S}^{d-1}$ ($d \ge 2$), all reduced rationals with $1 \le b < d$, and all irrational $p > 2$.

## Files

- `verify.py`: Pure Python 3 standard library verification and calibration suite (`0.40 s` runtime).
- `verification_output.txt`: Verbatim stdout from `python3 -W error -B verify.py`.
- `title.txt` / `issue.md`: Draft Physics Commons issue title and exact 12-heading body matching `.github/ISSUE_TEMPLATE/submit-problem.yml`.

## Usage

```bash
python3 -W error -B verify.py
```
