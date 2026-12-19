# Uniform Modified Log-Sobolev Constant for One-Dimensional CKG Gibbs Samplers (`op_92fc12b81d55a704`)

This directory contains a Physics Commons `[New problem]` proposal and deterministic calibration/verification suite for **QIQCOP `op_92fc12b81d55a704`**: determining whether normalized one-dimensional Chen–Kastoryano–Gilyén (CKG) quantum Gibbs samplers admit a strictly positive modified logarithmic Sobolev inequality (MLSI) constant uniformly in system size at every fixed finite inverse temperature $\beta > 0$.

## Problem Summary

Fix an inverse temperature $\beta > 0$, a finite local dimension $d \ge 2$, an interaction range $r \ge 1$, and a local strength bound $J > 0$. Consider all one-dimensional finite-range Hamiltonians $H = \sum_b H_b$ on an open chain of $n$ qudits $(\mathbb{C}^d)^{\otimes n}$ with $\|H_b\|_{\mathrm{op}} \le J$, and let $\rho_\beta(H) := e^{-\beta H}/\operatorname{Tr}(e^{-\beta H})$ be the corresponding Gibbs state. Let $\mathcal{L}_{H,\beta} = \sum_{a \in \mathcal{S}^1_{[n]}} \mathcal{L}_a$ be the unrescaled sum of single-site Pauli-jump Chen–Kastoryano–Gilyén Lindblad generators with Gaussian filter width $\sigma = \beta^{-1}$, exact Kubo–Martin–Schwinger (KMS) detailed balance, and exact coherent correction $B$.

- **Open question:** Does there exist a constant $\alpha_\beta > 0$, independent of the chain length $n$ and of $H$ in this class, such that for every $n$-qudit state $\sigma$ and all $t \ge 0$,
  $$D\!\left(e^{t\mathcal{L}_{H,\beta,*}}(\sigma)\,\middle\|\,\rho_\beta(H)\right) \le e^{-2\alpha_\beta t}\,D\!\left(\sigma\,\middle\|\,\rho_\beta(H)\right),$$
  where $D(\cdot\|\cdot)$ uses natural logarithms?
- **Best known results & structural obstructions:**
  - *All-temperature uniform spectral gap (Bergamaschi–Chen 2025/2026, `arXiv:2510.08533v2`):* Proves an $n$-independent spectral gap for $\mathcal{L}_{H,\beta}$ on any 1D finite-range noncommuting spin chain at every fixed $\beta > 0$ (`Theorem I.1`), giving $O(n + \log(1/\epsilon))$ dissipative mixing and $\mathrm{polylog}(n/\epsilon)$-depth purified Gibbs preparation via quasi-adiabatic evolution (`Corollary I.1`), while explicitly leaving the uniform MLSI implication open (`Section I.4`).
  - *High-temperature rapid mixing (Rouzé–Stilck França–Alhambra, `Phys. Rev. Lett. 136, 060601`, 2026):* Establishes $O(\log(n/\epsilon))$ rapid mixing only for sufficiently high temperatures ($\beta < \beta^*$), not arbitrary fixed $\beta > 0$.
  - *Finite-dimensional CMLSI positivity (Gao–Guo 2026, `arXiv:2609.15902v1`):* Proves $\alpha(\mathcal{L}) \ge \alpha^{\mathrm{c}}(\mathcal{L}) \ge \lambda_{\mathrm{GNS}}(\mathcal{L}) / (2 C_{\mathrm{cb}}(E)) > 0$ for every finite-dimensional CKG sampler (`Theorems 1.1–1.2`, `Proposition 7.3`). Because the Pimsner–Popa order constant satisfies $C_{\mathrm{cb}}(E) \ge C(E) = \lambda_{\min}(\rho_\beta(H))^{-1} \ge d^n$, this bound decays exponentially with $n$ and does not resolve the uniform-in-$n$ question.

## Files

- `verify.py`: Pure Python 3 standard library calibration and verification suite (`0.4262 s` runtime) plus `--check-json` candidate checker.
- `verification_output.txt`: Verbatim output of `python3 -W error -B verify.py`.
- `title.txt` / `issue.md`: Draft Physics Commons issue title and exact 12-heading body matching `.github/ISSUE_TEMPLATE/submit-problem.yml`.

## Usage

Run the deterministic verification and calibration suite:
```bash
python3 -W error -B verify.py
```

Check a candidate 1D tilted-field Ising chain and state or claimed MLSI constant:
```bash
python3 -W error -B verify.py --check-json candidate.json
```
