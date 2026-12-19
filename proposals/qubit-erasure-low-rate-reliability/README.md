# Low-Rate Reliability Function of the Qubit Erasure Channel (`op_ebdd8afcc5dfa08c`)

This directory contains a Physics Commons `[New problem]` proposal and deterministic calibration/verification suite for **QIQCOP `op_ebdd8afcc5dfa08c`**: determining the exact unassisted quantum reliability function (optimal error exponent for entanglement transmission) $E(r, p)$ of the qubit erasure channel in the open low-rate regime $0 < p < (1-r)/(5+3r)$ (equivalently $0 < p < 1/5$ and $0 < r < r_{\mathrm{crit}}(p) = (1-5p)/(1+3p)$).

## Problem Summary

The single-qubit erasure channel $\mathcal{E}_p(\rho) = (1-p)\rho + p\,|e\rangle\langle e|$ independently replaces each transmitted qubit with an orthogonal erasure flag $|e\rangle$ with probability $p \in (0, 1/2)$ and otherwise delivers it intact, leaving the erased positions visible to the receiver. Its unassisted quantum capacity is $\mathcal{Q}(p) = 1 - 2p$ qubits per channel use (Bennett–DiVincenzo–Smolin 1997). For blocklength $n$ and target rate $0 < r < 1 - 2p$, an unassisted entanglement-transmission code encodes $k$ logical qubits ($\lceil nr \rceil \le k \le n$)—holding one half of a maximally entangled state $|\Phi_{2^k}\rangle_{RA}$—into $n$ physical qubits via an arbitrary CPTP encoder $\mathcal{C}_n$, transmits through $\mathcal{E}_p^{\otimes n}$, and applies an arbitrary CPTP decoder $\mathcal{R}_n$ (no preshared entanglement, feedback, or classical side communication). Letting $\varepsilon_n(r, p)$ denote the infimum over all such codes of the average entanglement infidelity $1 - \langle\Phi_{2^k}|(\mathrm{id}_R \otimes (\mathcal{R}_n \circ \mathcal{E}_p^{\otimes n} \circ \mathcal{C}_n))(\Phi_{2^k})|\Phi_{2^k}\rangle$, define the upper reliability exponent in natural logarithms:
$$E(r, p) := \limsup_{n \to \infty} -\frac{1}{n}\ln \varepsilon_n(r, p).$$

- **Open question:** Determine the exact value of $E(r, p)$ (and whether the limit exists) for every $(p, r)$ with $0 < r < 1 - 2p$ and $0 < p < (1-r)/(5+3r)$ (equivalently $0 < p < 1/5$ and $0 < r < r_{\mathrm{crit}}(p) := (1-5p)/(1+3p)$).
- **Best known results (Mao–Fang, `arXiv:2611.24054v1`, Nov 2026):**
  - *Exact solution at and above the critical rate (`Corollary 3.1`):* Whenever $r \ge r_{\mathrm{crit}}(p) = (1-5p)/(1+3p)$ (which covers *all* positive rates below capacity when $1/5 \le p < 1/2$), the limit exists and equals $E(r, p) = D_{\mathrm{bin}}((1-r)/2 \,\|\, p)$ in nats, attained by stabilizer encoding with syndrome recovery.
  - *Strict gap in the open low-rate regime (`Theorem 3.1`, `Propositions 3.1–3.5`, Eq. (145)):* For $0 < p < 1/5$ and $0 < r < r_{\mathrm{crit}}(p)$, the combined achievable lower bound $\max\{E_{\mathrm{rc}}(r, p), E_{\mathrm{expur}}(r, p)\}$ from random-stabilizer coding and logical-spectrum expurgation lies strictly below the arbitrary-code converse $D_{\mathrm{bin}}((1-r)/2 \,\|\, p)$ (for instance, at $p = 0.01, r = 0.20$: $E_{\mathrm{rc}} = 0.524959 < E_{\mathrm{expur}} = 0.638019 < D_{\mathrm{bin}}(0.4 \| 0.01) = 1.175087$).

## Files

- `verify.py`: Pure Python 3 standard library calibration and verification suite (`0.0406 s` runtime) plus `--check-json` candidate exponent and stabilizer-code checker.
- `verification_output.txt`: Verbatim output of `python3 -W error -B verify.py`.
- `title.txt` / `issue.md`: Draft Physics Commons issue title and exact 12-heading body matching `.github/ISSUE_TEMPLATE/submit-problem.yml`.

## Usage

Run the deterministic verification and calibration suite:
```bash
python3 -W error -B verify.py
```

Check a candidate exponent claim or explicit finite-blocklength qubit stabilizer code:
```bash
python3 -W error -B verify.py --check-json candidate.json
```
