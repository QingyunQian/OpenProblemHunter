# Quantum Erasure-Channel Upper Bound for Binary Information Combining (`op_d2e499b973f792e7`)

This directory contains a Physics Commons `[New problem]` proposal and deterministic calibration/verification suite for **QIQCOP `op_d2e499b973f792e7`**: Hirche and Reeb's Conjecture VII.2 on the sharp erasure-channel upper bound for combining two independent uniform classical bits with arbitrary finite-dimensional quantum side information.

## Problem Summary

Consider two independent binary-input classical-quantum (CQ) states
$$\rho_{X_i B_i} := \frac{1}{2} \sum_{x=0}^1 |x\rangle\langle x|_{X_i} \otimes \rho_x^{(i)}, \qquad \rho_{X_1 B_1 X_2 B_2} := \rho_{X_1 B_1} \otimes \rho_{X_2 B_2},$$
with uniform classical bits $X_1, X_2 \in \{0, 1\}$ and arbitrary (possibly noncommuting and rank-deficient) finite-dimensional density matrices $\rho_0^{(i)}, \rho_1^{(i)} \in \mathcal{D}(\mathbb{C}^{d_i})$. Let $Z := X_1 \oplus X_2$ be the parity bit, and write $s_i := H(X_i \mid B_i) \in [0, 1]$ using base-$2$ von Neumann entropy.

- **Open question (Hirche and Reeb, Conjecture VII.2):** Does
  $$H(X_1 \oplus X_2 \mid B_1 B_2) \le s_1 + s_2 - s_1 s_2$$
  hold for every pair of finite dimensions $d_1, d_2 \ge 1$ and arbitrary conditional density operators $\rho_0^{(i)}, \rho_1^{(i)} \in \mathcal{D}(\mathbb{C}^{d_i})$?
- **Equivalent formulations:** Via polar-transform entropy conservation $H(X_1 \oplus X_2 \mid B_1 B_2) + H(X_2 \mid X_1 \oplus X_2, B_1 B_2) = s_1 + s_2$, the conjecture is equivalent to the variable-node lower bound $H(X_2 \mid X_1 \oplus X_2, B_1 B_2) \ge s_1 s_2$, and in terms of Holevo information $I_i := I(X_i : B_i) = 1 - s_i$ it is equivalent to supermultiplicativity $I(X_1 \oplus X_2 : B_1 B_2) \ge I(X_1 : B_1)\, I(X_2 : B_2)$.
- **Relation to companion lower bound:** This upper-bound conjecture is independent of Hirche and Reeb's companion lower-bound conjecture (Conjecture VII.1, the two-branch quantum Mrs. Gerber's Lemma). Unlike Conjecture VII.1, the erasure upper bound is self-dual under channel duality ($\mathrm{BEC}(\epsilon)^\perp = \mathrm{BEC}(1-\epsilon)$), so a single curve is conjectured for all noncommuting quantum side information.

## Files

- `verify.py`: Pure Python 3 standard library calibration and candidate-checking suite (`0.4224 s` runtime) with `--check-json` mode.
- `verification_output.txt`: Verbatim stdout from `python3 -W error -B verify.py`.
- `title.txt` / `issue.md`: Draft Physics Commons issue title and exact 12-heading body matching `.github/ISSUE_TEMPLATE/submit-problem.yml`.

## Usage

Run the deterministic calibration and benchmark suite:
```bash
python3 verify.py
```

Check a candidate quadruple of density matrices `rho0_1, rho1_1, rho0_2, rho1_2`:
```bash
python3 verify.py --check-json candidate.json
```
