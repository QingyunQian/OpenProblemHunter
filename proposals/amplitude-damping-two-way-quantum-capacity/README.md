# Two-Way Assisted Quantum Capacity of the Qubit Amplitude-Damping Channel (`op_e490c9462b37a548`)

This directory contains a Physics Commons `[New problem]` proposal and reproducible calibration/verification suite for **QIQCOP `op_e490c9462b37a548`**: determining the exact two-way classically assisted quantum capacity $Q_2(\mathcal{A}_p)$ of the qubit amplitude-damping channel $\mathcal{A}_p$ for every decay probability $p \in (0, 1)$.

## Problem Summary

Let $\mathcal{A}_p : \mathcal{L}(\mathbb{C}^2) \to \mathcal{L}(\mathbb{C}^2)$ be the qubit amplitude-damping channel with excited-state decay probability $p \in [0, 1]$ and Kraus operators
$$A_0 = |0\rangle\langle 0| + \sqrt{1-p}\,|1\rangle\langle 1|, \qquad A_1 = \sqrt{p}\,|0\rangle\langle 1|, \qquad \mathcal{A}_p(\rho) = A_0 \rho A_0^\dagger + A_1 \rho A_1^\dagger.$$
Alice and Bob share no prior entanglement or secret key and are permitted adaptive local quantum operations interleaved with unlimited authenticated two-way public classical communication between channel uses. The capacity $Q_2(\mathcal{A}_p)$ (equal to the two-way entanglement-distribution capacity $D_2(\mathcal{A}_p)$) is the supremum of asymptotic quantum transmission rates (in qubits per channel use) achievable with vanishing entanglement infidelity.

- **Unassisted capacity baseline:** $\mathcal{A}_p$ is degradable for $0 \le p \le 1/2$ and antidegradable for $1/2 \le p \le 1$, so $Q(\mathcal{A}_p) = 0$ for all $p \ge 1/2$ (`arXiv:quant-ph/0607070`).
- **Best known achievable lower bounds:** Reverse coherent information (`arXiv:0808.0210`, `arXiv:1510.08863`, `arXiv:2609.31609v1`) yields
  $$R_{\mathrm{RCI}}(p) = \max_{0 \le u \le 1}\bigl[h_2(u) - h_2(pu)\bigr] = Q(\mathcal{A}_{p/(1+p)}) > 0 \quad (0 < p < 1),$$
  which equals $-\log_2[2(\sqrt{2}-1)] \approx 0.271553$ at $p = 1/2$. Adaptive channel-reshaping protocols (`arXiv:2410.22295`, *Phys. Rev. Research* **8**, 013018, 2026) strictly improve $R_{\mathrm{RCI}}(p)$ in intermediate and strong-damping regimes, including the Hamming-weight-2 ($n=6$) rate $Y_{\mathrm{HW2}}(6, p) = \frac{1}{6}[(1-p)^2\log_2 15 + 2p(1-p)\log_2(5/2)]$ ($\approx 0.272948$ at $p = 1/2$) and the triple-rail rate $R_3(p) = \frac{1-p}{3}\log_2 3$.
- **Previous upper bounds:** PLOB optical-embedding REE $U_{\mathrm{PLOB}}(p) = \min\{1, -\log_2 p\}$, max-REE $U_{\max}(p) = \log_2(2-p)$ (`arXiv:1707.05543`), Fawzi–Shayeghi–Ta symmetry-reduced 6-copy $D_2^\#$ SDP bound (`arXiv:2203.02127`), and Pirandola's optimized balanced environmental-squashing bound (`arXiv:1510.08863`, `arXiv:2609.31609v1`)
  $$U_{\mathrm{sq}}(p) = \max_{0 \le u \le 1}\!\left[h_2\!\left(\left(1-\frac{p}{2}\right)u\right) - h_2\!\left(\frac{pu}{2}\right)\right] = Q(\mathcal{A}_{p/2}),$$
  which equals $\log_2(4/3) \approx 0.415037$ at $p = 1/2$ (fixing the $u=1/2$ simplification $0.410870$ in the original 2017 printed evaluation).
- **Nov/Dec 2026 tightened upper bound (`arXiv:2611.29650v2`):** Using fixed-excitation sector teleportation simulation and exact regularized relative entropy of entanglement (with decay parameter $\gamma \equiv p$), Pirandola establishes
  $$Q_2(\mathcal{A}_p) \le B_{\mathrm{sec}}(p) := \log_2\!\left[1 + (1-p)\,p^{p/(1-p)}\right] \quad (0 < p < 1),$$
  strictly below $\min\{U_{\mathrm{PLOB}}(p), U_{\max}(p), U_{\mathrm{sq}}(p)\}$ and FST22 across $(0, 1)$ (giving $\log_2(5/4) \approx 0.321928$ at $p = 1/2$, a $22.43\%$ reduction vs. $U_{\mathrm{sq}}(1/2)$). Furthermore, $B_{\mathrm{sec}}(p)$ equals the exact assisted capacity under separable (SEP) or completely PPT-preserving operations, and $Q_2(\mathcal{A}_p) = \max_{x\in[0,1]} D_{\mathrm{LOCC}}(\Omega_{p,x})$ reduces to two-way LOCC distillation of two-qubit probe states $\Omega_{p,x}$, yet whether two-way LOCC attains $B_{\mathrm{sec}}(p)$ remains open and a strictly positive gap persists for every $p \in (0, 1)$.

## Files

- `verify.py`: Deterministic calibration and candidate-checking suite (`< 0.2 s`).
- `verification_output.txt`: Verbatim stdout of `python3 -B verify.py`.
- `trace/session_trajectory_redacted.jsonl`: Redacted preparation and primary-source audit trajectory.
- `SHA256SUMS`: SHA-256 manifest covering `README.md`, `verify.py`, `verification_output.txt`, and `trace/session_trajectory_redacted.jsonl`.
- `title.txt` / `issue.md`: Draft Physics Commons `[New problem]` title and 12-heading issue body matching `.github/ISSUE_TEMPLATE/submit-problem.yml`.

## Usage

Run the built-in self-tests:
```bash
python3 -B verify.py
```

Validate a claimed rate, bracket, or probe state in JSON format:
```bash
python3 -B verify.py --check-json candidate.json
```
