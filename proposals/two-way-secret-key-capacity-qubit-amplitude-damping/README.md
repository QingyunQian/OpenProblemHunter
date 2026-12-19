# Two-Way Secret-Key Capacity of the Qubit Amplitude-Damping Channel (`op_c4726b570e765f51`)

This directory contains a Physics Commons `[New problem]` proposal and deterministic calibration/verification suite for **QIQCOP `op_c4726b570e765f51`**: determining the exact two-way assisted secret-key agreement capacity $K_2(\mathcal{A}_p)$ of the qubit amplitude-damping channel $\mathcal{A}_p$ across every decay probability $p \in (0, 1)$.

## Problem Summary

For excited-state decay probability $p \in [0, 1]$, the qubit amplitude-damping channel $\mathcal{A}_p : \mathcal{L}(\mathbb{C}^2) \to \mathcal{L}(\mathbb{C}^2)$ acts as $\mathcal{A}_p(\rho) = A_0 \rho A_0^\dagger + A_1 \rho A_1^\dagger$ with Kraus operators $A_0 = |0\rangle\langle 0| + \sqrt{1-p}\,|1\rangle\langle 1|$ and $A_1 = \sqrt{p}\,|0\rangle\langle 1|$. Alice and Bob start with no preshared entanglement or secret key (beyond a vanishing-rate authentication seed) and interleave $n$ forward uses of $\mathcal{A}_p$ with arbitrary adaptive local quantum operations and unlimited authenticated two-way public classical communication to establish a uniformly random secret key decoupled from an eavesdropper holding the channel environments and full public transcript.

- **Open question:** Determine the exact two-way secret-key capacity $K_2(\mathcal{A}_p)$ (equivalently the two-way private capacity $P_2(\mathcal{A}_p)$) in secret bits per channel use for every $p \in (0, 1)$, with matching achievability and converse proofs—and determine whether $K_2(\mathcal{A}_p)$ coincides with $Q_2(\mathcal{A}_p)$, strictly exceeds it via private-state shield protocols, or attains Pirandola's sector-REE converse $B_{\mathrm{sec}}(p) = \log_2[1 + (1-p)p^{p/(1-p)}]$.
- **Key distinction from `PC-90327` (`#3031`):** `PC-90327` asks specifically for the two-way *quantum / entanglement-distribution* capacity $Q_2(\mathcal{A}_p)$ and explicitly disambiguates it from $K_2(\mathcal{A}_p) \ge Q_2(\mathcal{A}_p)$. Secret-key generation permits general private states with shield registers rather than pure ebits, PPT/Rains-type converses proved only for $Q_2$ (such as Fawzi–Shayeghi–Ta's 6-copy PPT SDP bound) do not automatically bound $K_2$, and Pirandola's (`arXiv:2611.29650v2`) probe reduction and exact SEP/PPT capacity equalities apply strictly to $Q_2$, while $B_{\mathrm{sec}}(p)$ bounds all four two-way capacities.

## Files

- `verify.py`: Pure Python 3 standard library calibration suite (`0.0283 s` runtime) reproducing all secret-key-valid converses (`U_PLOB`, `E_max`, `U_sq`, `B_sec`), baseline lower bounds (`L_RCI`, `R_3`, `Y_HW2`), and an independent pure-Python recursive sector-splitting LOCC DP (`n <= 12`, yielding $0.3020344631$ at $p = 1/2$, $93.82\%$ of $B_{\mathrm{sec}}(1/2) = \log_2(5/4) \approx 0.3219280949$), plus `--check-json` candidate checking.
- `verification_output.txt`: Verbatim output of `python3 -B verify.py`.
- `title.txt` / `issue.md`: Draft Physics Commons issue title and exact 12-heading body matching `.github/ISSUE_TEMPLATE/submit-problem.yml`.

## Usage

Run the deterministic calibration suite:
```bash
python3 -B verify.py
```

Check a candidate secret-key rate `{"p": 0.5, "rate": 0.31}`:
```bash
python3 -B verify.py --check-json candidate.json
```
