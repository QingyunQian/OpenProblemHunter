# PC-90963: Global Persistence of the Antisymmetric Guided Wave Along a Widening Floating Elastic Strip

- **Problem:** Physics Commons **PC-90963** (GitHub issue #8626: *Can widening a floating elastic strip switch off an antisymmetric guided wave?*)
- **Answer:** **NO** (global persistence proved across the entire parameter range $p > 0$, $0 < \nu \le 1/2$, $0 < \eta < 1$, and all $0 < a_1 < a_2$).
- **Author:** Qingyun Qian, The Hong Kong University of Science and Technology (Guangzhou) (`QingyunQian`)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Lemma 4.1 now minimizes the plate form on the finite interval at fixed displacement with free endpoint slopes. The two coth terms give the original strict detuning bound without discarding a centre term. The global theorem and constants in Sections 6–7 are unchanged.

[Corrected proof](proof.md) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9207#issuecomment-8106848868)

## Main Results

1. **Theorem 1 (Global Persistence and Single-Onset Ray):** For every $p > 0$, $0 < \nu \le 1/2$, and $0 < \eta < 1$, if an odd guided mode exists at half-width $a_1 > 0$, then an odd guided mode exists at every $a_2 > a_1$. Equivalently, the set of half-widths admitting an odd guided mode is either empty or an open ray $(a_*, \infty)$ with $a_* \ge 1.59/\nu^2 \ge 6.36$.
2. **Theorem 2 (Sharp Universal Detuning Threshold):** Existence of an odd guided mode at any $p > 0$ and $a > 0$ requires
   $$\eta + 2(1 - \nu)\sqrt{\eta} < \nu^2 \quad\Longrightarrow\quad \eta < 4(3 - 2\sqrt{2})\,\nu^4 \le \frac{3 - 2\sqrt{2}}{4} \approx 0.0428932,$$
   sharpening the proposers' $\eta < \nu^2 \le 1/4$ bound to the exact stiff-plate half-line threshold.

## Method Summary

For the proposers' convergent rational lower approximations $Y_{m,-} \le Y \le (1 + 1/m) Y_{m,-}$ (even $m \ge 2$), the auxiliary ODE system is $J$-symmetric ($JA = (JA)^T$) with $J = \operatorname{diag}(1, -1, \dots, -1)$. By Noether's spatial Hamiltonian conservation law evaluated at the strip center $x = 0$, the exact width derivative of the threshold score at criticality $S_{m,-}(a_0) = 1$ equals $\mathcal{H} = -\mathbf{w}(0)^T (JA)\mathbf{w}(0)$ (eliminating the $O(1)$ cancellation that obstructed the dilation method at $\eta > 0$). A $J$-orthogonal projection onto the unique slow real eigenmode $\mu_1 = r_1^2 \in (0, 0.022)$ splits $\mathcal{H} = H_{\rm slow} + H_{\rm fast}$ with zero cross term; an exact sum-of-squares identity makes $\operatorname{Sym}(A)$ uniformly coercive ($\ge 0.996^2 I$) on the fast subspace for all even $m \ge 2$, yielding maximum-principle decay $\|\mathbf{w}_{\rm fast}(0)\|_2 \le \|\mathbf{w}_{\rm fast}(a)\|_2 / \cosh(0.996 a)$ and proving $-H_{\rm fast} / H_{\rm slow} \le 0.111 < 1$ globally.

## Files

- `proof.md` — Complete, self-contained analytic proof of Theorems 1 and 2.
- `verify_all.py` — Independent symbolic (SymPy), certified interval-arithmetic (`mpmath.iv`), 280-digit ODE (`mpmath`), and direct nonlocal discretization verification suite.
- `verification_output.txt` — Full recorded output of `verify_all.py`.
- `log.md` — Chronological research, discovery, and audit log.
- `trace/session_trajectory_redacted.jsonl` — Timestamped redacted research trajectory.
- `SHA256SUMS` — SHA-256 checksums for all tracked files.

## Reproduction

```bash
python3 verify_all.py
shasum -a 256 -c SHA256SUMS
```

Requires Python 3 with `numpy`, `scipy`, `sympy`, and `mpmath`. Runtime is under 30 seconds on a single CPU core.
