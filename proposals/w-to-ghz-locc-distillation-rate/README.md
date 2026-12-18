# Distillable Tripartite GHZ States from Tripartite W States by LOCC (`op_89a8760b846e58b1`)

This directory contains a Physics Commons `[New problem]` proposal and lightweight verification/candidate-checking suite for **QIQCOP `op_89a8760b846e58b1`**: determining the exact asymptotic rate $R_{\mathrm{W}\to\mathrm{GHZ}}$ at which standard three-qubit Greenberger–Horne–Zeilinger (GHZ) states can be distilled from $n$ copies of the standard three-qubit W state under trace-preserving local operations and classical communication (LOCC) with vanishing trace-norm error.

## Problem Summary

Let $|W_3\rangle = \frac{1}{\sqrt{3}}(|100\rangle + |010\rangle + |001\rangle)$ and $|\mathrm{GHZ}_3\rangle = \frac{1}{\sqrt{2}}(|000\rangle + |111\rangle)$, with rank-1 projectors $\mathrm{W}_3 = |W_3\rangle\langle W_3|$ and $\mathrm{GHZ}_3 = |\mathrm{GHZ}_3\rangle\langle\mathrm{GHZ}_3|$. The asymptotic trace-preserving LOCC distillation rate is
$$R_{\mathrm{W}\to\mathrm{GHZ}} = \sup\left\{ r \ge 0 : \lim_{n\to\infty} \inf_{\Lambda_n \in \mathrm{LOCC}} \left\| \Lambda_n\!\left(\mathrm{W}_3^{\otimes n}\right) - \mathrm{GHZ}_3^{\otimes \lfloor rn \rfloor} \right\|_1 = 0 \right\}.$$

- **Best published lower bound (Smolin, Verstraete, and Winter, 2005, Example 11):** Simultaneously distilling GHZ states and Bell pairs between two chosen parties (using $E_F(\rho_{BC}) = h_2\big(\frac{3-\sqrt{5}}{6}\big) \approx 0.550048$ ebits) and time-sharing across two pairs to fuse Bell pairs into additional GHZ states yields
  $$R_{\mathrm{W}\to\mathrm{GHZ}} \ge h_2\!\left(\tfrac{1}{3}\right) - \tfrac{1}{2} h_2\!\left(\tfrac{3-\sqrt{5}}{6}\right) \approx 0.64327195.$$
- **Vrana–Christandl combinatorial & omniscience lower bound (2019, Example 4.8; Salek–Winter, 2022):** Applying Theorem 1 of Vrana and Christandl in the computational basis gives $\log_2 3 - 1 \approx 0.58496250$, strictly below the Smolin–Verstraete–Winter protocol.
- **Best published upper bound (Bennett, Bernstein, Popescu, and Schumacher, 1996):** Merging Bob and Charlie into one party gives a pure bipartite state of entanglement entropy $S(\rho_A) = h_2(1/3) \approx 0.91829583$ ebits, yielding $R_{\mathrm{W}\to\mathrm{GHZ}} \le h_2(1/3)$.
- **Stochastic (SLOCC) contrast (Vrana and Christandl, 2015, Theorem 11):** Under asymptotic SLOCC (allowing arbitrarily small nonzero postselection probability), the exact rate is $h_2(1/3) \approx 0.91829583$.
- **Unrefereed Nov 2026 MEB converse (`arXiv:2611.38674`):** Ishihara, Roga, and Takeoka's marginal entanglement balance $M_{3,\infty}(W_3) = h_2(1/3) - \frac{1}{2} E_R^\infty(\rho_{BC})$ satisfies $\frac{1}{2}\log_2 3 \approx 0.792481 \le M_{3,\infty}(W_3) \le h_2(1/3) - \frac{1}{18} \approx 0.862740$, leaving a wide open gap above $0.643272$ even if confirmed.

## Files

- `verify.py`: Self-contained Python 3 + NumPy verification suite and candidate checker (`< 0.02 s`).
- `verification_output.txt`: Verbatim stdout of `python3 -B verify.py`.
- `trace/session_trajectory_redacted.jsonl`: Redacted preparation and primary-source verification trajectory.
- `SHA256SUMS`: SHA-256 manifest covering `README.md`, `verify.py`, `verification_output.txt`, and `trace/session_trajectory_redacted.jsonl`.
- `title.txt` / `issue.md`: Draft Physics Commons `[New problem]` title and 12-heading issue body matching `.github/ISSUE_TEMPLATE/submit-problem.yml`.

## Usage

Run the built-in calibration and boundary test suite:
```bash
python3 -B verify.py
```

Check a finite-$n$ separable/product-Kraus LOCC protocol (`finite_locc`) or multi-copy Vrana–Christandl local unitary basis (`vc_basis`):
```bash
python3 -B verify.py --check-json candidate.json
python3 -B verify.py --check-npz candidate.npz
```
