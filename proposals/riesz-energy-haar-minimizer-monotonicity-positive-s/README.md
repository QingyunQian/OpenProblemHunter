# Positive-Exponent Monotonicity of Haar-Measure Riesz Energy Minimization

This directory contains a Physics Commons `[New problem]` proposal and deterministic calibration/verification suite for P. J. Grabner's positive-exponent monotonicity question (*Open problems UP24*, `arXiv:2504.04845v1`, Section 5, Question 5.1; D. Bilyk and P. J. Grabner, `arXiv:2410.22104v1`, Section 6, Remark 7).

## Problem Summary

Let $\Omega \in \{\mathbb{S}^{d-1}, \mathbb{FP}^{d-1}\}$ be a compact connected two-point homogeneous manifold of real dimension $D = \dim_{\mathbb{R}} \Omega$, with isometry group $G$, geodesic distance $\vartheta$, and normalized Haar measure $\sigma$, equipped with a $G$-invariant metric $\rho$ bi-Lipschitz equivalent to $\vartheta$. For $s < D$, let $I_s(\mu) = \iint_\Omega K_s(\rho(x,y))\,d\mu(x)\,d\mu(y)$ be the Riesz $s$-energy, and let $S(\Omega, \rho)$ be the set of exponents $s < D$ for which $\sigma$ minimizes $I_s$.

- **Open question:** While $s^* \le 0$ and $s^* \in S(\Omega, \rho)$ implies $(s^*, D) \subset S(\Omega, \rho)$ (Bilyk–Grabner `arXiv:2410.22104v1`, Theorem 8 and Remark 6), does the same upward propagation hold when $s^* \in (0, D)$ is strictly positive?

## Files

- `verify.py`: Pure Python 3 standard library verification and calibration suite (`0.14 s` runtime), reproducing all seven entries of Bilyk–Grabner Table 1 and tracking the strictly positive geodesic phase transition on $\mathbb{RP}^4$.
- `verification_output.txt`: Verbatim stdout from `python3 -W error -B verify.py`.
- `title.txt` / `issue.md`: Draft Physics Commons issue title and exact 12-heading body matching `.github/ISSUE_TEMPLATE/submit-problem.yml`.

## Usage

```bash
python3 -W error -B verify.py
```
