# Unassisted Quantum Capacity of Higher-Dimensional Depolarizing Channels (`op_6690dfacb75e8dc0`)

This directory contains a Physics Commons `[New problem]` proposal and deterministic calibration/verification suite for **QIQCOP `op_6690dfacb75e8dc0`**: determining the exact unassisted quantum capacity $Q(\mathcal{N}_{d, \lambda})$ and exact zero-capacity noise threshold for the memoryless qudit depolarizing channel in every finite local dimension $d \ge 3$.

## Problem Summary

For integer local dimension $d \ge 3$ and contraction parameter $\lambda \in [0, 1]$ (equivalently replacement probability $p := 1 - \lambda \in [0, 1]$ and total nonidentity Weyl error probability $q_{\mathrm{Weyl}} := p(1 - d^{-2})$), the qudit depolarizing channel on $\mathcal{L}(\mathbb{C}^d)$ is
$$\mathcal{N}_{d, \lambda}(\rho) := \lambda \rho + (1 - \lambda)\operatorname{Tr}(\rho)\frac{I_d}{d}.$$
By the Lloyd–Shor–Devetak coding theorem, its unassisted quantum capacity (in qubits per channel use) equals the regularized coherent information
$$Q(\mathcal{N}_{d, \lambda}) = \sup_{n \ge 1} \frac{1}{n} \max_{\rho \in \mathcal{D}((\mathbb{C}^d)^{\otimes n})} \Big[S\big(\mathcal{N}_{d, \lambda}^{\otimes n}(\rho)\big) - S\big((\mathcal{N}_{d, \lambda}^c)^{\otimes n}(\rho)\big)\Big],$$
where $\mathcal{N}_{d, \lambda}^c$ is any complementary channel and $S(\sigma) = -\operatorname{Tr}(\sigma \log_2 \sigma)$.

- **Open question:** Determine $Q(\mathcal{N}_{d, \lambda})$ for every finite $d \ge 3$ across the remaining unresolved non-antidegradable noise regime $p \in (0, \frac{d}{2(d+1)})$ (outside the proved December 2026 low-noise additivity intervals), including the exact positivity threshold $p_c(d) := \sup\{p \in [0, 1] : Q(\mathcal{N}_{d, 1 - p}) > 0\}$.
- **Key features distinguishing $d \ge 3$ from the qubit case (`PC-000248`, `PC-006558`):**
  - *Single-letter sub-full-rank advantage (Ganesan, Oct 2026, `doi:10.5281/zenodo.23492159`):* Unlike qubits ($d = 2$), for every $3 \le d \le 64$ a rank-$2$ uniform subspace input $\sigma_2 = P_2 / 2$ strictly beats the maximally mixed hashing bound already on a **single** channel use ($p_2(3) \approx 0.2910672360 > p_{\mathrm{h}}(3) \approx 0.2870866652$).
  - *December 2026 multi-copy & low-noise breakthroughs:* Mao–Fang (`arXiv:2612.20522v2`) and Correia (`doi:10.5281/zenodo.25260795`) proved exact hashing-rate capacity at sufficiently low noise ($p \le 0.057964657$ for $d = 3$, $p \le 0.055194343$ for $d = 4$); Bhalerao–Bhatia–Leditzky (`arXiv:2612.25015v1`, Sec. 6.5) gave a 14-qutrit permutation-invariant code positive up to $p \approx 0.2914077$; and Pirinen (`doi:10.5281/zenodo.25125540`) derived an unconditional threshold lower bound $p_c(d) > \frac{1}{2} - \frac{3}{d}$ for all $d \ge 2$ plus certified qutrit positivity at $p = 0.31500 < p_{\mathrm{ad}}(3) = 0.375$.
  - *Asymptotic dimension scaling (Etxezarreta Martinez–deMarti iOlius–Crespo 2023):* Divided by $\log_2 d$, the no-cloning and hashing bounds both converge to $\max\{0, 1 - 2p\}$ as $d \to \infty$, yet the *absolute* gap in qubits converges to $h_2(p) > 0$ rather than vanishing.

## Files

- `verify.py`: Pure Python 3 standard library calibration and verification suite (`0.0348 s` runtime) plus `--check-json` candidate checker.
- `verification_output.txt`: Verbatim stdout from `python3 -B verify.py`.
- `title.txt` / `issue.md`: Draft Physics Commons issue title and exact 12-heading body matching `.github/ISSUE_TEMPLATE/submit-problem.yml`.

## Usage

Run the deterministic verification and calibration suite:
```bash
python3 -B verify.py
```

Check candidate capacity tables or threshold claims against all proved lower/upper bounds:
```bash
python3 -B verify.py --check-json candidate.json
```
