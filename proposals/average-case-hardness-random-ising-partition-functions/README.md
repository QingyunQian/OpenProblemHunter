# Average-Case #P-Hardness of Random Complex-Temperature Ising Partition Functions (`op_378472b2da3c533d`)

This directory contains a Physics Commons `[New problem]` proposal and deterministic calibration/verification suite for **QIQCOP `op_378472b2da3c533d`** (Bremner–Montanaro–Shepherd `BMS16` Conjecture 2 and its nontrivial $(a, b)$ parameterization): determining whether approximating $|Z_R|^2$ to constant relative multiplicative error $a + o(1)$ ($0 < a < 1$) on a constant fraction $b \in (0, 1]$ of random complex-temperature Ising instances at $\omega = e^{i\pi/8}$ is $\#\mathrm{P}$-hard.

## Problem Summary

On the complete graph $K_n$, draw edge weights $w_{ij}$ ($1 \le i < j \le n$) and vertex weights $v_k$ ($1 \le k \le n$) independently and uniformly from $\{0, 1, \dots, 7\}$. With $\omega = e^{i\pi/8}$, define the complex-temperature Ising partition function
$$Z_R(w, v) := \sum_{z \in \{-1, +1\}^n} \omega^{\sum_{1 \le i < j \le n} w_{ij} z_i z_j + \sum_{k=1}^n v_k z_k}.$$
Up to an explicit global phase, $Z_R(w, v)/2^n = \langle 0^n | \mathcal{C}_I | 0^n \rangle$ is the output amplitude of an $n$-qubit IQP circuit $\mathcal{C}_I = H^{\otimes n} D_{w,v'} H^{\otimes n}$ built solely from pairwise 2-qubit $\sqrt{\mathrm{CZ}} = \operatorname{diag}(1, 1, 1, i)$ and 1-qubit $T = \operatorname{diag}(1, e^{i\pi/4})$ gates.

- **Open question:** For constant parameters $0 < a < 1$ and $0 < b \le 1$ independent of $n$—and specifically for the canonical `BMS16` Conjecture 2 choice $(a, b) = (1/4, 1/24)$—is it $\#\mathrm{P}$-hard to produce an estimate $\widetilde{Q}_R$ satisfying $|\widetilde{Q}_R - |Z_R(w, v)|^2| \le (a + o(1))|Z_R(w, v)|^2$ on at least a $b$ fraction of random instances $(w, v)$? *(Note: $a < 1$ is essential because for $a \ge 1$ the constant zero estimator $\widetilde{Q}_R \equiv 0$ trivially succeeds on every instance.)*
- **Why it matters:** By `BMS16` Theorems 1 and 7, an affirmative proof at $(a, b) = (1/4, 1/24)$ collapses the Polynomial Hierarchy to $\Sigma_3^p$ if any polynomial-time classical algorithm samples from two-body IQP circuits to $\ell_1$ distance $1/192$. Moreover, $\omega = e^{i\pi/8}$ sits strictly above the Clifford/affine-type $\mathrm{FP}$ boundary $\omega = e^{i\pi/4}$ (`Goldberg–Guo` Theorems 3 & 5).

## Files

- `verify.py`: Pure Python 3 standard library calibration and verification suite (`< 1 s` runtime) plus `--check-json` checker.
- `verification_output.txt`: Verbatim stdout from `python3 -B verify.py`.
- `title.txt` / `issue.md`: Draft Physics Commons issue title and exact 12-heading body matching `.github/ISSUE_TEMPLATE/submit-problem.yml`.

## Usage

Run the deterministic calibration and verification suite:
```bash
python3 -B verify.py
```

Check a candidate $(a, b)$ regime or batch of small-instance $|Z_R|^2$ estimates:
```bash
python3 -B verify.py --check-json candidate.json
```
