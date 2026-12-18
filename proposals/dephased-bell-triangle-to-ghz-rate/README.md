# GHZ Distillation Rate of a Triangle of Dephased Bell Pairs (`op_4ada32907dfeb9b5`)

This directory contains a Physics Commons `[New problem]` proposal and self-contained verification/candidate-checking suite for **QIQCOP `op_4ada32907dfeb9b5`**: determining the exact asymptotic rate $R_{\triangle}(p)$ at which three-qubit Greenberger–Horne–Zeilinger (GHZ) states can be distilled from $n$ copies of a triangle of independently dephased two-qubit Bell pairs under trace-preserving local operations and classical communication (LOCC) with vanishing trace-norm error.

## Problem Summary

Let $\Phi_2 := |\Phi^+\rangle\langle\Phi^+|$ and $\Phi_2^- := |\Phi^-\rangle\langle\Phi^-|$ with $|\Phi^\pm\rangle = \frac{1}{\sqrt{2}}(|00\rangle \pm |11\rangle)$, and define the dephased Bell edge state $\sigma_p := (1-p)\Phi_2 + p\Phi_2^-$ for $p \in (0, 1/2)$. Alice ($A$), Bob ($B$), and Charlie ($C$) share $n$ copies of the triangle state
$$\tau_p := \sigma_p^{AB} \otimes \sigma_p^{BC} \otimes \sigma_p^{CA}.$$
The asymptotic trace-preserving LOCC GHZ distillation rate (in $\mathrm{GHZ}_3$ copies per triangle) is
$$R_{\triangle}(p) := \sup\left\{ r \ge 0 : \lim_{n\to\infty} \inf_{\Lambda_n \in \mathrm{LOCC}} \left\| \Lambda_n\!\left(\tau_p^{\otimes n}\right) - \mathrm{GHZ}_3^{\otimes \lfloor rn \rfloor} \right\|_1 = 0 \right\}.$$

With $d(p) := 1 - h_2(p)$ (bipartite distillable entanglement / Rains relative entropy of $\sigma_p$) and $c(p) := h_2\bigl(\frac{1}{2} - \sqrt{p(1-p)}\bigr)$ (entanglement of formation / entanglement cost of $\sigma_p$):

- **Published peer-reviewed bounds:**
  $$\tfrac{3}{2}\,d(p) \;\le\; R_{\triangle}(p) \;\le\; 2\,d(p).$$
  - *Lower bound (Bennett, DiVincenzo, Smolin, and Wootters 1996, Sec. 3.2.3; Meignant, Markham, and Grosshans 2019):* Distilling each edge independently via one-way hashing at rate $d(p)$ and applying cyclic spanning-tree packing with local CNOT-and-$Z$-measurement fusion across two triangles gives $\frac{3}{2} d(p)$.
  - *Bipartite-cut upper bound (Rains 1999, 2001 Thm. 6.2):* Merging Bob and Charlie into one party leaves two copies of the maximally correlated state $\sigma_p$ across $A:BC$, bounding the rate by $2 D_\Gamma(\sigma_p) = 2 d(p)$.
- **2026 network & irreversibility bounds (including unrefereed preprints):**
  - *Marginal entanglement balance (`arXiv:2611.38674v1`, Nov 2026):* Theorem 1 yields $\tilde{M}_{\{A,B,C\},\infty}(\tau_p) = \frac{3}{2} + \frac{1}{2}h_2(p)$ directly, while Theorem 2 (diluting each edge from pure Bell pairs at entanglement cost $c(p)$) yields $R_{\triangle}(p) \le \frac{3}{2} c(p)$.
  - *Mixed-state irreversibility gap (Vidal, Dür, and Cirac 2002; `arXiv:2612.22293v1`, Dec 2026):* Because $E_C(\sigma_p) = c(p) > d(p) = E_D(\sigma_p)$ for all $0 < p < 1/2$, Theorem 2 of `arXiv:2611.38674v1` leaves an unclosed gap above $\frac{3}{2} d(p)$ throughout $(0, 1/2)$, even when combined with the bipartite Rains cut as $\min\{2 d(p), \frac{3}{2} c(p)\}$ (with crossover at $p_* \approx 0.0915232491$).
  - *Additional 2026 literature:* `arXiv:2608.11406` (multipartite Rains / hurricane entanglement gives $2 d(p)$ and leaves noisy pairwise networks open), `arXiv:2605.18399` (LOSR+PP conference key bound $\frac{3}{2} c(p)$), and `arXiv:2611.37558` (pure-edge and publicly flagged networks) all leave $R_\triangle(p)$ open for $0 < p < 1/2$.

## Files

- `verify.py`: Self-contained Python 3 + NumPy/SciPy verification suite and JSON candidate checker (`< 0.1 s`).
- `verification_output.txt`: Verbatim stdout of `python3 -B verify.py`.
- `trace/session_trajectory_redacted.jsonl`: Redacted preparation and primary-source audit trajectory.
- `SHA256SUMS`: SHA-256 manifest covering `README.md`, `verify.py`, `verification_output.txt`, and `trace/session_trajectory_redacted.jsonl`.
- `title.txt` / `issue.md`: Draft Physics Commons `[New problem]` title and 12-heading issue body matching `.github/ISSUE_TEMPLATE/submit-problem.yml`.

## Usage

Run the full calibration and boundary test suite:
```bash
python3 -B verify.py
```

Check a candidate rate table (`rate_table`) or finite-$n$ separable/product-Kraus LOCC protocol (`finite_locc`):
```bash
python3 -B verify.py --check-json candidate.json
```
