# Exact Error Exponent for Quantum State Exclusion (`op_62429171778f2136`)

This directory contains a Physics Commons `[New problem]` proposal and lightweight verification/candidate-checking suite for **QIQCOP `op_62429171778f2136`**: determining an exact single-letter formula for the asymptotic error exponent $E_{\mathrm{excl}}(\rho_1,\ldots,\rho_m)$ of quantum state exclusion (also called quantum antidistinguishability or state elimination) across $n \to \infty$ i.i.d. copies of $m \ge 3$ distinct full-rank quantum states.

## Problem Summary

Let $\rho_1, \ldots, \rho_m \in \mathcal{D}_+(\mathbb{C}^d)$ ($m \ge 3$, $d \ge 2$) be pairwise distinct full-rank density operators. When a source prepares $\rho_j^{\otimes n}$ uniformly over $j \in \{1, \ldots, m\}$ and a joint $n$-copy POVM $\{M_1^{(n)}, \ldots, M_m^{(n)}\}$ outputs a label $i$ to exclude, the minimum average exclusion error probability is
$$\varepsilon_n(\rho_1, \ldots, \rho_m) := \min_{\{M_i\}_{i=1}^m \in \mathcal{M}_{d^n, m}} \frac{1}{m}\sum_{j=1}^m \operatorname{Tr}\!\left(M_j \rho_j^{\otimes n}\right),$$
and the lower asymptotic exclusion error exponent is
$$E_{\mathrm{excl}}(\rho_1, \ldots, \rho_m) := \liminf_{n\to\infty} \frac{-\ln \varepsilon_n(\rho_1, \ldots, \rho_m)}{n}.$$
The task is to find and prove an exact expression for $E_{\mathrm{excl}}(\rho_1,\ldots,\rho_m)$ in terms of $\rho_1,\ldots,\rho_m$, where any optimization variables have fixed number and fixed dimensions independent of $n$.

### Current State of Knowledge

- **Binary special case ($m=2$, Audenaert et al. 2007; Nussbaum–Szkoła 2009):** Coincides with binary quantum state discrimination, yielding the quantum Chernoff divergence $\xi(\rho_1, \rho_2) = \sup_{s\in[0,1]} -\ln\operatorname{Tr}(\rho_1^s \rho_2^{1-s})$.
- **Commuting / classical states (Mishra, Nussbaum, and Wilde, 2024, `arXiv:2309.03723v2`, Theorems 6–7):** Given by the multivariate classical Chernoff divergence $\xi_{\mathrm{cl}}(\rho_1,\ldots,\rho_m) = \sup_{\mathbf{s}\in\Delta_m} -\ln\sum_{k=1}^d \prod_{j=1}^m \lambda_{j,k}^{s_j}$, which can strictly exceed $\max_{i<j}\xi(\rho_i,\rho_j)$.
- **Best general computable lower bounds (Mishra–Nussbaum–Wilde, 2024, Theorems 12 and 18):**
  $$E_{\mathrm{excl}}(\rho_1,\ldots,\rho_m) \ge \max\!\left\{ \max_{1\le i<j\le m} \xi(\rho_i,\rho_j),\; \sup_{\ell\in\mathbb{N}} \frac{1}{\ell}\xi_{\min}(\rho_1^{\otimes \ell},\ldots,\rho_m^{\otimes \ell}) \right\},$$
  where $\xi_{\min}$ maximizes $\xi_{\mathrm{cl}}$ over quantum-to-classical measurement channels. Already on $m=3$ noisy trine qubits ($\epsilon = 0.05$), a single-copy three-outcome measurement achieves $0.739472 > 0.725283 = \max_{i<j}\xi(\rho_i,\rho_j)$.
- **Strongest published single-letter converse (Ji, Mishra, Mosonyi, and Wilde, 2026, `arXiv:2407.13728v4`, Theorem 15 & Corollary 18; `arXiv:2501.09712v2`):**
  $$\limsup_{n\to\infty} \frac{-\ln\varepsilon_n}{n} \le C^\flat(\rho_1,\ldots,\rho_m) := \inf_{\tau\in\mathcal{D}(\mathbb{C}^d)} \max_{j\in[m]} D(\tau\|\rho_j) = \sup_{\mathbf{s}\in\Delta_m} -\ln\operatorname{Tr}\exp\!\left(\sum_{j=1}^m s_j \ln\rho_j\right) \le -\ln\kappa(\rho_1,\ldots,\rho_m).$$
  This strictly tightens Mishra–Nussbaum–Wilde's SDP converse $-\ln\kappa$, yet $C^\flat$ is already non-tight for $m=2$ noncommuting states ($\xi < C^\flat$).

## Files

- `verify.py`: Self-contained Python 3 (`numpy`, `scipy`) verification, calibration, and candidate-checking suite (`< 1.5 s`).
- `verification_output.txt`: Verbatim stdout of `python3 -B verify.py`.
- `trace/session_trajectory_redacted.jsonl`: Redacted preparation and primary-source verification trajectory.
- `SHA256SUMS`: SHA-256 manifest covering `README.md`, `verify.py`, `verification_output.txt`, and `trace/session_trajectory_redacted.jsonl`.
- `title.txt` / `issue.md`: Draft Physics Commons `[New problem]` title and 12-heading issue body matching `.github/ISSUE_TEMPLATE/submit-problem.yml`.

## Usage

Run the built-in self-tests and boundary calibrations:
```bash
python3 -B verify.py
```

Verify a finite-$n$ primal/dual exclusion certificate (`finite_exclusion`) or a multi-copy measurement lower bound (`measurement_lower_bound`):
```bash
python3 -B verify.py --check-json candidate.json
```
