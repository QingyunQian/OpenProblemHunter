# Constant-Round Interactive Unitary Synthesis from One Input State (`op_56a94cef9e09d45c`)

This directory contains a Physics Commons `[New problem]` proposal and deterministic calibration/verification suite for **QIQCOP `op_56a94cef9e09d45c`** (He, Ou, and Zhao, `arXiv:2611.02819v1`, Section 1.3): determining whether every unitary family in $\mathsf{unitaryQIP} = \mathsf{unitaryPSPACE}$ can be synthesized interactively in a **constant** number of rounds (independent of the qubit number $n$) with perfect completeness, constant soundness threshold $s = 1/2$, and inverse-polynomial trace-distance error when the verifier receives only a **single copy** of the unknown pure input state $|\psi\rangle$.

## Problem Summary

A $k$-round quantum verifier is a tuple of circuits $V = (V_1, \dots, V_k)$ acting on a private register $Z = (Z_{\mathrm{work}}, Z_{\mathrm{flag}}, Z_{\mathrm{out}})$ and a message register $M$, interacting alternately for $2k$ steps (prover first) with an unbounded unitary prover $P$ on $(M, Y)$. Given **one** copy of an arbitrary unknown $n$-qubit pure state $|\psi\rangle \in (\mathbb{C}^2)^{\otimes n}$, the verifier accepts if measuring $Z_{\mathrm{flag}}$ yields $1$, producing conditional output state $\rho_{P,\psi}$ on $Z_{\mathrm{out}}$. For a family of $n$-qubit unitaries $\{U_n\}_{n \in \mathbb{N}}$, membership in $\mathsf{unitaryQIP}_{0, 1/2, 1/p}[\ell]$ requires a time-uniform family of $\ell(n)$-round verifiers such that:
1. **Perfect completeness:** Some honest prover $P_n^*$ causes acceptance with probability $1$ on every $n$-qubit pure state $|\psi\rangle$;
2. **Soundness at threshold $1/2$:** For every prover $P_n$ and every $n$-qubit pure state $|\psi\rangle$ accepted with probability strictly exceeding $1/2$, $\mathrm{TD}(\rho_{P_n,\psi}, U_n|\psi\rangle\langle\psi|U_n^\dagger) \le 1/p(n)$.

- **Open question:** Letting $\mathsf{unitaryQIP} := \bigcap_{p \in \mathrm{poly}} \mathsf{unitaryQIP}_{0, 1/2, 1/p}$ (allowing polynomially many rounds), does $\mathsf{unitaryQIP} = \mathsf{unitaryQIP}[O(1)]$ hold (i.e., for each fixed positive polynomial $p$, does a round count $\ell = \ell(p)$ independent of $n$ suffice with one input copy), and more ambitiously does $\mathsf{unitaryQIP} = \mathsf{unitaryQIP}[3]$?
- **Best known results & structural obstructions (`HOZ26`, `arXiv:2611.02819v1`):**
  - *Polynomial-round equality (Theorems 1.1–1.3):* $\mathsf{unitaryQIP} = \mathsf{unitaryPSPACE}$, matching $\mathsf{QIP} = \mathsf{PSPACE}$ (`JJUW11`) and $\mathsf{stateQIP} = \mathsf{statePSPACE}$ (`RY22`, `MY23`). The simulation $\mathsf{unitaryQIP} \subseteq \mathsf{unitaryPSPACE}$ rests on the Acceptance Rigidity Lemma (Lemma 3.2).
  - *Single-copy 3-round compression with vanishing gap (Lemma 5.1):* Kitaev–Watrous history-state round compression gives $\mathsf{unitaryPSPACE}_{\varepsilon_0^2/2^{20}} \subseteq \mathsf{unitaryQIP}^{(1)}_{0, 1-p_0, \varepsilon_0}[3]$, but only with an inverse-polynomial completeness–soundness gap $p_0 = \Omega(\varepsilon_0^3 / k^2)$ (soundness threshold $1 - p_0$ close to $1$).
  - *Multi-copy 3-round protocol at threshold $1/2$ (Lemma 5.3 & Theorem 1.4):* Given polynomially many identical input copies $|\psi\rangle^{\otimes r(n)}$, parallel repetition via Gutoski–Watrous's product rule (`GW07`, Theorem 9) lowers the threshold to $1/2$ in $3$ rounds: $\mathsf{unitaryPSPACE}_{\varepsilon^4/2^{24}} \subseteq \mathsf{unitaryQIP}^{(\mathrm{poly})}_{0, 1/2, \varepsilon}[3]$. In the single-copy setting, quantum no-cloning obstructs parallel repetition and ties round compression directly to single-copy gap amplification.

## Files

- `verify.py`: Pure Python 3 standard library calibration and verification suite (`0.1776 s` runtime) plus `--check-json` CPTNI accepting-branch checker.
- `verification_output.txt`: Verbatim output of `python3 -B verify.py`.
- `title.txt` / `issue.md`: Draft Physics Commons issue title and exact 12-heading body matching `.github/ISSUE_TEMPLATE/submit-problem.yml`.

## Usage

Run the deterministic verification and calibration suite:
```bash
python3 -B verify.py
```

Check a candidate finite-dimensional CPTNI accepting-branch map (JSON with `U`, `kraus`, `s`, `delta`, and optional `samples`):
```bash
python3 -B verify.py --check-json candidate.json
```
