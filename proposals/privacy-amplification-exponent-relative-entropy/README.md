# Exact Privacy-Amplification Exponent Under Relative-Entropy Security (`op_58610efec5dbe564`)

This directory contains a Physics Commons `[New problem]` proposal and deterministic calibration/verification suite for **QIQCOP `op_58610efec5dbe564`**: determining the exact optimal exponential decay rate $e_I(\rho_{AE}, R)$ of relative-entropy insecurity achievable by two-universal hashing against quantum side information across all positive extraction rates $0 < R < H(A|E)_\rho$, specifically resolving the open low-rate regime $0 < R < R_{\mathrm{crit}}$.

## Problem Summary

Given a fixed finite-dimensional classical–quantum (c-q) source $\rho_{AE} = \sum_{a \in \mathcal{A}} p_a |a\rangle\langle a|_A \otimes \rho_E^a$ with marginal $\rho_E = \sum_a p_a \rho_E^a$ and $H(A|E)_\rho > 0$, apply a two-universal random hash $F_n : \mathcal{A}^n \to \{1, \ldots, M_n\}$ ($\Pr[F_n(a^n) = F_n(b^n)] \le M_n^{-1}$ for $a^n \neq b^n$) independently of $n$ i.i.d. copies $\rho_{AE}^{\otimes n}$. Writing $\tau_{M_n} = I_{Z_n}/M_n$ and optimizing over all two-universal sequences with $n^{-1}\log_2 M_n \to R$:
$$e_I(\rho_{AE}, R) := \sup_{\{(M_n, F_n)\}} \liminf_{n \to \infty} -\frac{1}{n} \log_2 \mathbb{E}_{F_n}\, D\!\left(\rho_{Z_n E^n}^{F_n} \,\middle\|\, \tau_{M_n} \otimes \rho_E^{\otimes n}\right).$$

- **High-rate regime ($R_{\mathrm{crit}} \le R < H(A|E)_\rho$, settled):** Li, Yao, and Hayashi (*IEEE Trans. Inf. Theory* **69**(3), 1680–1694, 2023; `arXiv:2111.01075v3`, Theorems 2–3), combining with Hayashi (*Commun. Math. Phys.* **333**(1), 335–350, 2015), proved that the universal bounds
  $$e_H(R) := \max_{0 \le s \le 1} s\bigl(\widetilde{H}_{1+s}(A|E)_\rho - R\bigr) \le e_I(\rho_{AE}, R) \le \sup_{s \ge 0} s\bigl(\widetilde{H}_{1+s}(A|E)_\rho - R\bigr) =: e_U(R)$$
  coincide for $R \ge R_{\mathrm{crit}} := \left.\frac{d}{ds}[s\widetilde{H}_{1+s}(A|E)_\rho]\right|_{s=1}$, determining $e_I(\rho_{AE}, R) = e_H(R)$ exactly.
- **Low-rate regime ($0 < R < R_{\mathrm{crit}}$, open):** Li–Yao–Hayashi Section IV-B proves that neither $e_H(R)$ nor $e_U(R)$ is tight in general: Bernoulli$(1/3, 2/3)$ caps $e_I \le \log_2 9 < +\infty = e_U(R)$ for $R < \log_2(3/2)$, while a uniform $4$-symbol source with global balanced two-universal partitions achieves $e_I = +\infty > e_H(R) = 2 - R$ for all $0 < R < 2$. Recent 2026 breakthroughs determine exact reliability functions for sandwiched Rényi orders $\alpha \ge 2$ under random binning (`arXiv:2607.27015v2`) and for trace-distance security under strongly $4$-universal / random-binning ensembles (`arXiv:2611.33270v1`, `arXiv:2611.34468v1`), leaving the general low-rate relative-entropy exponent $e_I(\rho_{AE}, R)$ open.

## Files

- `verify.py`: Pure Python 3 standard library calibration and verification suite (`0.2644 s` runtime) plus `--check-json` candidate checker.
- `verification_output.txt`: Verbatim output of `python3 -B verify.py`.
- `title.txt` / `issue.md`: Draft Physics Commons issue title and exact 12-heading body matching `.github/ISSUE_TEMPLATE/submit-problem.yml`.

## Usage

Run the deterministic verification and calibration suite:
```bash
python3 -B verify.py
```

Check a candidate c-q source, rate, proposed exponent, and optional finite-$n$ hash family:
```bash
python3 -B verify.py --check-json candidate.json
```
