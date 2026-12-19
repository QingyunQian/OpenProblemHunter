# Finite-Energy Capacity Boundary of the Two-User Optical Multiple-Access Channel (`op_f6b3fc288ec9e053`)

This directory contains a Physics Commons `[New problem]` proposal and deterministic calibration/verification suite for **QIQCOP `op_f6b3fc288ec9e053`**: determining the exact unassisted classical capacity region boundary of the two-user pure-loss bosonic (beam-splitter) multiple-access channel under separate finite mean photon-number constraints $N_A, N_B$.

## Problem Summary

Two independent classical transmitters Alice ($A$) and Bob ($B$) feed single bosonic modes with annihilation operators $a$ and $b$ into the two input ports of a lossless beam splitter of transmissivity $\eta \in (0, 1)$, whose unitary $U_\eta$ acts in the Heisenberg picture as
$$U_\eta^\dagger c\, U_\eta = \sqrt{\eta}\,a + \sqrt{1 - \eta}\,b, \qquad U_\eta^\dagger d\, U_\eta = -\sqrt{1 - \eta}\,a + \sqrt{\eta}\,b.$$
The common receiver Charlie accesses only port $C$ via the CPTP map $\mathcal{B}_\eta(\omega) := \operatorname{Tr}_D(U_\eta \omega U_\eta^\dagger)$. Over $n$ channel uses $\mathcal{B}_\eta^{\otimes n}$, Alice and Bob independently encode uniform messages $x \in \{1,\dots,M_A\}$ and $y \in \{1,\dots,M_B\}$ into product codewords $\rho_x^{A^n} \otimes \sigma_y^{B^n}$ (each sender may entangle across their own $n$ modes, without inter-sender cooperation or preshared entanglement) satisfying separate mean photon budgets
$$\frac{1}{n}\sum_{j=1}^n \operatorname{Tr}(\bar{\rho}_{A^n} a_j^\dagger a_j) \le N_A, \qquad \frac{1}{n}\sum_{j=1}^n \operatorname{Tr}(\bar{\sigma}_{B^n} b_j^\dagger b_j) \le N_B,$$
where $\bar{\rho}_{A^n} = M_A^{-1}\sum_x \rho_x^{A^n}$ and $\bar{\sigma}_{B^n} = M_B^{-1}\sum_y \sigma_y^{B^n}$. Charlie applies an arbitrary joint decoding POVM on $C^n$ to recover $(x, y)$ with vanishing average error probability.

- **Open question:** For given $\eta \in (0, 1)$ and finite budgets $N_A, N_B > 0$, what is the exact boundary of the unassisted classical capacity region $\mathcal{C}(\eta, N_A, N_B) \subset \mathbb{R}_{\ge 0}^2$ of achievable rate pairs $(R_A, R_B)$ (in bits per channel use)?
- **Best known results (Yen–Shapiro, PRA 72, 062312, 2005; Anderson–Bash, `arXiv:2207.00139v2`, 2022):**
  - *Exact sum-rate capacity:* Coherent-state Gaussian random coding with joint detection attains the unrestricted sum-rate upper bound $R_A + R_B \le g(\eta N_A + (1-\eta)N_B)$, where $g(x) := (x+1)\log_2(x+1) - x\log_2 x$ ($g(0)=0$).
  - *Individual-rate gap:* Coherent-state coding only guarantees $R_A \le g(\eta N_A)$ and $R_B \le g((1-\eta)N_B)$, whereas the super-receiver outer bound gives $R_A \le g(N_A)$ and $R_B \le g(N_B)$. Squeezed Gaussian inputs strictly beat coherent-state individual rates—for instance at $\eta = 1/2, N_A = 10, N_B = 8$, matched squeezing (`YS05` Eq. 66) raises $R_A$ from $3.900135$ to $4.088619$ bits and $R_B$ from $3.609640$ to $3.837126$ bits while preserving the sum rate $g(9) = 4.689956$ bits, and general single-mode Gaussian optimization reaches $R_A \approx 4.421177$ bits and $R_B \approx 4.129050$ bits—yet a substantial finite-energy corner gap remains below $\min\{g(N_A), g(\eta N_A+(1-\eta)N_B)\}$ (and similarly for $R_B$). Although `YS05` Theorem 1 (unconditional via Giovannetti–Holevo–García-Patrón 2014) closes *one* sender's axis corner when $N_A \ge \sqrt{N_B(N_B+1)}/\eta + N_B$, both senders can never exceed their thresholds simultaneously.

## Files

- `verify.py`: Pure Python 3 standard library calibration and verification suite (`0.8165 s` runtime) plus `--check-json` candidate rate-pair classifier.
- `verification_output.txt`: Verbatim output of `python3 -W error -B verify.py`.
- `title.txt` / `issue.md`: Draft Physics Commons issue title and exact 12-heading body matching `.github/ISSUE_TEMPLATE/submit-problem.yml`.

## Usage

Run the deterministic verification and calibration suite:
```bash
python3 -W error -B verify.py
```

Classify a candidate rate pair $(R_A, R_B)$ against outer, coherent, and single-mode Gaussian bounds:
```bash
python3 -W error -B verify.py --check-json candidate.json
```
