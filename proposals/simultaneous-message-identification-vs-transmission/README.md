# Simultaneous Message Identification Versus Transmission (`op_3fae68efd7f29d59`)

This directory contains a Physics Commons `[New problem]` proposal and deterministic calibration/verification suite for **QIQCOP `op_3fae68efd7f29d59`**: determining whether the unassisted simultaneous classical message identification capacity $C_{\mathrm{ID}}^{\mathrm{sim}}(\mathcal{N})$ equals the ordinary unassisted classical transmission capacity $C(\mathcal{N})$ for every finite-dimensional memoryless quantum channel $\mathcal{N}$.

## Problem Summary

Let $\mathcal{N} : \mathcal{L}(\mathcal{H}_A) \to \mathcal{L}(\mathcal{H}_B)$ be a finite-dimensional quantum channel (completely positive, trace-preserving map) used $n$ times independently without shared entanglement, shared randomness, or auxiliary channels. Alice encodes each message $i \in \{1, \dots, M_n\}$ ($M_n \ge 2$) into an arbitrary density operator $\rho_i$ on $\mathcal{H}_A^{\otimes n}$ (possibly mixed and possibly entangled across channel uses), producing channel output $\sigma_i := \mathcal{N}^{\otimes n}(\rho_i)$ on $\mathcal{H}_B^{\otimes n}$. In **simultaneous identification**, Bob performs a single common POVM $\{F_y\}_{y \in \mathcal{Y}}$ on $\mathcal{H}_B^{\otimes n}$ ($F_y \succeq 0$, $\sum_y F_y = I_{B^n}$) independent of which message $j$ he wishes to test, and accepts query $j$ with probability $q_j(y) \in [0, 1]$ upon observing outcome $y$, yielding coexistent acceptance effects $D_j := \sum_{y \in \mathcal{Y}} q_j(y)\,F_y$. The worst-case type-I (missed-detection) and type-II (false-acceptance) errors are
$$\alpha_n := \max_{i} \bigl(1 - \operatorname{Tr}(\sigma_i D_i)\bigr), \qquad \beta_n := \max_{i \neq j} \operatorname{Tr}(\sigma_i D_j).$$
The **simultaneous identification capacity** $C_{\mathrm{ID}}^{\mathrm{sim}}(\mathcal{N})$ is the supremum of doubly exponential rates $r > 0$ achievable with $M_n \ge 2$, $\lim_{n\to\infty}\alpha_n = \lim_{n\to\infty}\beta_n = 0$, and $\liminf_{n\to\infty} n^{-1}\log_2\log_2 M_n \ge r$ (or $0$ if no positive rate is achievable).

- **Open question:** Does $C_{\mathrm{ID}}^{\mathrm{sim}}(\mathcal{N}) = C(\mathcal{N})$ hold for every finite-dimensional memoryless quantum channel $\mathcal{N}$, where $C(\mathcal{N})$ is the unassisted single-exponential classical transmission capacity?
- **Key context:**
  - *Universal lower bound & pure-state equivalence:* Löber (`arXiv:quant-ph/9907019`, 1999) introduced simultaneous quantum ID coding and proved $C_{\mathrm{ID}}^{\mathrm{sim}}(\mathcal{N}) \ge C(\mathcal{N})$. Colomer, Deppe, Boche, and Winter (`arXiv:2402.09116v2`, 2024; LNCS 14620, 2025, Theorem 14) proved $C_{\mathrm{ID}}^{\mathrm{sim}}(\mathcal{N}) = C_{\mathrm{ID}}^{\mathrm{sim}, 0}(\mathcal{N})$ (pure-state encoders suffice) and explicitly noted that $C_{\mathrm{ID}}^{\mathrm{sim}}(\mathcal{N}) \stackrel{?}{=} C(\mathcal{N})$ remains open.
  - *Known special-case equalities:* Classical channels (Ahlswede–Dueck 1989; Han–Verdú 1992), classical–quantum channels (Ahlswede–Winter 2002), noiseless identity channels ($C_{\mathrm{ID}}^{\mathrm{sim}}(\mathrm{id}_d) = \log_2 d = C(\mathrm{id}_d) < 2\log_2 d = C_{\mathrm{ID}}(\mathrm{id}_d)$, Atif–Pradhan–Winter 2024, Theorem 38), and the qubit depolarizing channel $\mathcal{D}_p$ under the extra restriction of complete product measurements ($\tilde{C}_{\mathrm{ID}}^{\mathrm{sim}}(\mathcal{D}_p) = 1 - h_2(p/2) = C(\mathcal{D}_p)$, Ye–Bergh–Datta, `arXiv:2603.29987v1`, 2026, Theorem 3).
  - *Strongest general 2026 upper bounds:* Combining Atif–Pradhan–Winter (`arXiv:2306.12416`, Theorem 38: $C_{\mathrm{ID}}^{\mathrm{sim}}(\mathcal{N}) \le \log_2\min\{|A|, |B|\}$) with Satvik Singh's universal strong converse (`arXiv:2608.11000v1`, August 2026, Theorem 3.3: $C_{\mathrm{ID}}(\mathcal{N}) \le C_E(\mathcal{N})$) gives $C_{\mathrm{ID}}^{\mathrm{sim}}(\mathcal{N}) \le \min\{\log_2|A|, \log_2|B|, C_E(\mathcal{N})\}$, which still strictly exceeds $C(\mathcal{N})$ on generic noisy quantum channels (for example, $C(\mathcal{D}_{1/2}) = 0.188722 < 0.451205 = C_E(\mathcal{D}_{1/2})$).

## Files

- `verify.py`: Pure Python 3 standard-library calibration and verification suite (`0.0113 s` runtime) plus `--check-json` simultaneous ID code verifier.
- `verification_output.txt`: Clean stdout of `python3 -W error -B verify.py`.
- `title.txt` / `issue.md`: Draft Physics Commons issue title and 12-heading body matching `.github/ISSUE_TEMPLATE/submit-problem.yml`.

## Usage

Run the deterministic calibration and verification suite:
```bash
python3 -W error -B verify.py
```

Check an explicit finite-dimensional simultaneous ID code candidate:
```bash
python3 -W error -B verify.py --check-json candidate.json
```
