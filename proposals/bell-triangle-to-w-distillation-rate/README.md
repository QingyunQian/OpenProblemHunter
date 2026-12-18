# Distillation Rate of W States from a Bell Triangle (`op_da0450f40da1eea8`)

This directory contains a Physics Commons `[New problem]` proposal and lightweight verification/candidate-checking suite for **QIQCOP `op_da0450f40da1eea8`**: determining the optimal asymptotic rate $R_{\triangle\to\mathrm{W}}$ at which standard three-qubit W states can be distilled from $n$ copies of a Bell triangle (one maximally entangled qubit pair per edge $AB$, $BC$, $CA$) under trace-preserving local operations and classical communication (LOCC) with vanishing trace-norm error.

## Problem Summary

Let $|\Phi_2\rangle = \frac{1}{\sqrt{2}}(|00\rangle + |11\rangle)$ and $|W_3\rangle = \frac{1}{\sqrt{3}}(|100\rangle + |010\rangle + |001\rangle)$, with rank-1 projectors $\Phi_2 = |\Phi_2\rangle\langle\Phi_2|$ and $\mathrm{W}_3 = |W_3\rangle\langle W_3|$. Each Bell triangle is the tripartite pure state $\tau_\triangle = \Phi_2^{AB}\otimes\Phi_2^{BC}\otimes\Phi_2^{CA}$ on $(\mathbb{C}^4)^{\otimes 3}$. The asymptotic trace-preserving LOCC distillation rate (counting W states per triangle) is
$$R_{\triangle\to\mathrm{W}} = \sup\left\{ r \ge 0 : \lim_{n\to\infty} \inf_{\Lambda_n \in \mathrm{LOCC}} \left\| \Lambda_n\!\left(\tau_\triangle^{\otimes n}\right) - \mathrm{W}_3^{\otimes \lfloor rn \rfloor} \right\|_1 = 0 \right\}.$$

- **Best published lower bound (Streltsov, Meignant, and Eisert, 2020):** One party prepares $\mathrm{W}_3^{\otimes m}$ locally, applies Schumacher compression to the two remote qubit blocks (each of marginal entropy $h := h_2(1/3) = \log_2 3 - \frac{2}{3} \approx 0.9182958341$ bits), and teleports them along its two incident edges; balancing equally over all three preparing parties via time-sharing consumes $\frac{2}{3}h$ Bell pairs per edge per target copy, yielding
  $$R_{\triangle\to\mathrm{W}} \ge \frac{3}{2\,h_2(1/3)} \approx 1.6334605302.$$
  This improves on Eisert's (2001, Example 2.28) uncompressed single-share teleportation rate $\frac{3}{1+h_2(1/3)} \approx 1.5638880858$ and single-star entanglement combing $\frac{1}{h_2(1/3)} \approx 1.0889736868$ (and finite-$n=2$ exact zero-error teleportation rate $3/2$).
- **Best published upper bound (Streltsov, Meignant, and Eisert, 2020, Eq. (3)):** Grouping Bob and Charlie into one laboratory reduces to a pure bipartite cut carrying $2$ ebits per triangle vs. $h_2(1/3)$ ebits per $\mathrm{W}_3$, giving
  $$R_{\triangle\to\mathrm{W}} \le \frac{2}{h_2(1/3)} \approx 2.1779473736.$$
- **Unrefereed Nov–Dec 2026 MEB / two-sided balance converse (`arXiv:2611.38674v1`; `arXiv:2612.22293v1`):** Applying Ishihara, Roga, and Takeoka's fixed-partition marginal entanglement balance $M_{\{A,B,C\},\infty}$—or equivalently the zero-budget ($t = 0$) case of Gu, Wang, and Qiu's two-sided LOCC balance law—yields
  $$R_{\triangle\to\mathrm{W}} \le \frac{3}{2\,h_2(1/3) - E_R^\infty(\rho_{BC})} \le \frac{3}{\log_2 3} \approx 1.8927892607,$$
  via the explicit PPT/separable two-qubit witness $\sigma_* = \frac{4}{9}|00\rangle\langle 00| + \frac{4}{9}|\Psi^+\rangle\langle\Psi^+| + \frac{1}{9}|11\rangle\langle 11|$ ($E_R(\rho_{BC}) \le \log_2 3 - \frac{4}{3} \approx 0.2516291674$). A recycled two-copy bilateral CNOT protocol on $\rho_{BC}^{\otimes 2}$ yields $E_R^\infty(\rho_{BC}) \ge E_D(\rho_{BC}) \ge \frac{2}{15}$, placing the MEB converse ceiling in $[1.76133000,\, 1.89278926]$ and leaving a wide open gap above $\frac{3}{2h_2(1/3)} \approx 1.63346053$.
- **Exact asymptotic SLOCC contrast (`arXiv:1310.3244v2`):** Under zero-error asymptotic SLOCC (with postselection), 3-AP-free Salem–Spencer diagonalization of $\tau_\triangle^{\otimes m} = \langle 2^m, 2^m, 2^m\rangle \to \mathrm{GHZ}$ composed with border-rank degeneration $\mathrm{GHZ}_3 \to \mathrm{W}_3$ gives $R_{\mathrm{SLOCC}}(\tau_\triangle \to \mathrm{W}_3) = 2$ (strictly separating from exact finite-copy SLOCC impossibility $\tau_\triangle^{\otimes n} \not\to \mathrm{W}_3^{\otimes 2n}$).

## Files

- `verify.py`: Self-contained Python 3 (`numpy`/`scipy`) verification suite and `--check-json` candidate validator.
- `verification_output.txt`: Verbatim stdout of remote `python3 -B verify.py` execution.
- `trace/session_trajectory_redacted.jsonl`: Redacted preparation and primary-source verification trajectory.
- `SHA256SUMS`: SHA-256 manifest covering `README.md`, `verify.py`, `verification_output.txt`, and `trace/session_trajectory_redacted.jsonl`.
- `title.txt` / `issue.md`: Draft Physics Commons `[New problem]` title and 12-heading issue body matching `.github/ISSUE_TEMPLATE/submit-problem.yml`.

## Usage

Run the built-in calibration and boundary test suite:
```bash
python3 -B verify.py
```

Check a finite-copy product-Kraus LOCC protocol (`finite_locc`) or an asymptotic rate claim (`rate_claim`):
```bash
python3 -B verify.py --check-json candidate.json
```
