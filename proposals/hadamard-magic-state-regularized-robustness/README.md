# Regularized Robustness of Magic of the Hadamard Magic State (`op_0d94cb670442ccdc`)

This directory contains a Physics Commons `[New problem]` proposal and deterministic calibration/verification suite for **QIQCOP `op_0d94cb670442ccdc`**: determining the exact asymptotic growth rate (regularized robustness of magic) $\lim_{n\to\infty} \mathcal{R}(H^{\otimes n})^{1/n}$ for tensor powers of the single-qubit Hadamard magic state $H = |h\rangle\langle h|$.

## Problem Summary

Let $|h\rangle := \cos(\pi/8)|0\rangle + \sin(\pi/8)|1\rangle$ be the single-qubit Hadamard magic state ($H := |h\rangle\langle h| = \frac{1}{2}(I + \frac{1}{\sqrt{2}}X + \frac{1}{\sqrt{2}}Z)$, Clifford-equivalent to the $T$-gate magic state $T|+\rangle = (|0\rangle + e^{i\pi/4}|1\rangle)/\sqrt{2}$). Let $\mathcal{S}_n$ denote the finite set of all $n$-qubit pure stabilizer projectors $U|0^n\rangle\langle 0^n|U^\dagger$ ($|\mathcal{S}_n| = 2^n \prod_{k=1}^n (2^k + 1)$), including all entangled stabilizer states. The **robustness of magic** of an $n$-qubit density operator $\rho$ is the minimum $\ell_1$-norm of a real affine decomposition over $\mathcal{S}_n$:
$$\mathcal{R}(\rho) := \min_{c \in \mathbb{R}^{\mathcal{S}_n}} \left\{ \sum_{\sigma \in \mathcal{S}_n} |c_\sigma| \;:\; \rho = \sum_{\sigma \in \mathcal{S}_n} c_\sigma \sigma \right\}.$$
Because tensor products of stabilizer projectors are stabilizer projectors, $a_n := \mathcal{R}(H^{\otimes n}) \ge 1$ is submultiplicative ($a_{m+n} \le a_m a_n$), so Fekete's lemma guarantees existence of the regularized limit
$$\mathcal{R}_{\mathrm{reg}}(H) := \lim_{n \to \infty} \mathcal{R}(H^{\otimes n})^{1/n} = \inf_{n \ge 1} \mathcal{R}(H^{\otimes n})^{1/n}.$$

- **Open question:** What is the exact value of $\mathcal{R}_{\mathrm{reg}}(H)$?
- **Distinction from stabilizer rank:** This problem concerns the convex-geometric $\ell_1$-norm quasiprobability cost $\mathcal{R}(H^{\otimes n})$ (governing Monte Carlo quasiprobability simulation overhead), distinct from exact or approximate stabilizer rank $\chi(H^{\otimes n})$ (`PC-000294`, `PC-012177`, `PC-012178`).
- **Best known bounds:**
  - *Lower bound (Howard–Campbell, PRL 118, 090501, 2017):* The multiplicative Pauli $\ell_1$-norm (`st`-norm) gives $\mathcal{R}_{\mathrm{reg}}(H) \ge D(H) = (1 + \sqrt{2})/2 \approx 1.207107$ (strictly tighter than the stabilizer-extent lower bound $\xi(H) = 4 - 2\sqrt{2} \approx 1.171573$).
  - *Exact finite-$n$ evaluations & upper bounds (Heinrich–Gross, Quantum 3, 132, 2019; Hamaguchi–Hamada–Yoshioka, Quantum 8, 1461, 2024):* Exact values are known up to $n = 9$, with $\mathcal{R}(H) = \sqrt{2}$, $\mathcal{R}(H^{\otimes 2}) = (1+3\sqrt{2})/3 \approx 1.747547$, $\mathcal{R}(H^{\otimes 3}) = (1+4\sqrt{2})/3 \approx 2.218951$, $\mathcal{R}(H^{\otimes 4}) = (3+8\sqrt{2})/5 \approx 2.862742$, and $\mathcal{R}(H^{\otimes 9})^{1/9} \approx 1.291190$. Restricting to the $H$-projected Bell-product subpolytope $Q_n^H$ yields a rigorous exact $\mathbb{Q}(\sqrt{2})$ upper bound $(r_{24}^H)^{1/24} \approx 1.286086$, while exponential fits in `HG19` suggest $\mathcal{R}_{\mathrm{reg}}(H) \approx 1.283 \pm 0.002$.

## Files

- `verify.py`: Pure Python 3 standard library calibration and verification suite (`0.8166 s` runtime) plus `--check-json` candidate primal/dual checker.
- `verification_output.txt`: Verbatim output of `python3 -W error -B verify.py`.
- `title.txt` / `issue.md`: Draft Physics Commons issue title and exact 12-heading body matching `.github/ISSUE_TEMPLATE/submit-problem.yml`.

## Usage

Run the deterministic verification and calibration suite:
```bash
python3 -W error -B verify.py
```

Check a candidate $H$-projected primal decomposition or small-$n$ dual witness:
```bash
python3 -W error -B verify.py --check-json candidate.json
```
