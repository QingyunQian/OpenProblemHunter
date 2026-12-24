# PC-090321: Canonical Weakest-Edge Obstructions to Three-Qubit Bell Nonlocality Transitivity

**Physics Commons Problem:** `PC-090321` ([#3036](https://github.com/OpenRSI-Foundation/physics-commons/issues/3036))  
**Builds directly on:** Prior accepted solution [#3170](https://github.com/OpenRSI-Foundation/physics-commons/issues/3170)  
**Author:** Qingyun Qian (The Hong Kong University of Science and Technology (Guangzhou))

---

## Executive Summary

Prior solution `#3170` reduced unrestricted three-qubit Bell-nonlocality transitivity to pure three-qubit states with all three marginals Bell-nonlocal (`#3170` Theorem 1) and ruled out all $3\times 3$ binary-outcome POVM tests on a minimizing-Frobenius edge ($`\|T\|_F^2 \le 1`$, `#3170` Theorem 4), leaving open **(1) nonbinary-outcome POVM menus**, **(2) binary menus with at least $`(4,3)`$ settings**, and **(3) arbitrary $m\times n$ Bell scenarios**.

This submission advances all three open frontiers on a **single canonical weakest edge** $`e^*`$ of every three-qubit pure state:

| Frontier left open by `#3170` | New Rigorous Result in This Submission | Proof Method |
|---|---|---|
| Nonbinary-outcome POVM menus | **Theorem 1:** Every pure three-qubit state has a single canonical edge $`e^* = \{A,B\}`$ (opposite $`C = \arg\min_X \operatorname{Tr}\rho_X^2`$) that simultaneously achieves $`\Vert T_{e^*}\Vert _F^2 = \min_e \Vert T_e\Vert _F^2 \le 1`$ **and** is **two-sided $`2`$-symmetric extendible**, yielding an exact LHV model for **all $`(2, m, d_A, d_B)`$ and $`(m, 2, d_A, d_B)`$ arbitrary finite-outcome POVM tests** ($`m, d_A, d_B \ge 2`$, ruling out Vértesi–Bene's $`I_{CH3}`$ and all CGLMP tests on $`e^*`$). Sharp at $k = 2$ on $`\vert W_3\rangle`$ ($`\tau_3`$). | 100% purely analytic (exact purity identity + self-contained IVT construction + 4-line support-subspace sharpness bound) |
| Binary $4\times 3$ / $3\times 4$ polytope ($`I_{4322}^3`$, 4,608 facets) | **Theorem 2A:** Every two-qubit state with $`\Vert T\Vert _F^2 \le 1`$ satisfies $`I_{4322}^3 \le 0`$ across **all 4,608 facet orientations and all binary POVMs** (completely eliminating the largest and strongest $4322$ facet orbit, $`Q = \frac{\sqrt{15}-3}{2}`$). | Purely analytic Minkowski Positivity Lemma + exact $2\times 2$ reduction + 4-line SOS on $\alpha \ge d$ + **depth-$`0`$ exact integer Bernstein certificate** (zero subdivisions, zero floating-point rounding) on $`\alpha \in [-d, d]`$ and $`\alpha \in [-1, -d]`$ |
| Binary $4\times 3$ centered regimes ($`I_{4322}^1, I_{4322}^2`$) | **Theorem 2B:** Whenever $`\Vert T\Vert _F^2 \le 1`$, $`I_{4322}^1 \le 0`$ for all $`c = \frac{1}{4}\Vert u_0+u_1+u_2+u_3\Vert _2 \le \frac{1}{2}`$ (ruling out all tetrahedral / Elegant-Bell settings $`c=0`$), and $`I_{4322}^2 \le 0`$ for all $`d = \frac{1}{3}\Vert v_0+v_1+v_2\Vert _2 \le \frac{1}{3}`$. | 100% purely analytic (5-line Triangle Perimeter Lemma $`\sum_{i<j}\Vert T(v_i-v_j)\Vert _2 \le 4\Vert T\Vert _F`$ via $`4 - \frac{(3-t)(3+t)^2}{8} = \frac{(t-1)^2(t+5)}{8} \ge 0`$) |
| All-$`m\times n`$ correlation Bell tests & rank-$`2`$ LHV barrier | **Theorem 3:** Exact three-vertex correlation-LHV polytope $`\mathcal{P}(v_W)`$ ($`t_1 + (\sqrt{2}-1)t_2 + (\frac{1}{v_W}-\sqrt{2})t_3 \le 1`$) rules out **every** $m\times n$ correlation Bell inequality ($`m, n \ge 2`$) on $`\tau_3`$ (exact rational gauge $`\frac{16}{33} + \frac{\sqrt{2}}{3} \approx 0.95625 < 1`$) and on $92.79\%$ of Haar three-qubit pure states; $`\bar{\tau}_3`$ admits an all-projective LHV model; plus spherical-integral bound $`\Vert T\Vert _{\mathrm{Groth}} \le g_{\mathrm{NV}}(T)`$ and rigorous rank-$`2`$ kernel product-state barrier against finite-polyhedron shrinking. | 100% purely analytic + exact rational arithmetic |

---

## Repository Contents

- [`proof.md`](proof.md): Complete, self-contained mathematical proofs of Theorems 1, 2A, 2B, and 3, Lemmas 2.1–2.3, and full verified bibliography.
- [`verify_all.py`](verify_all.py): Standalone deterministic Python verification suite (reproduces all exact integer Bernstein certificates at depth $0$, exact `Fraction` algebraic identities, explicit IVT two-sided $`2`$-symmetric extensions, exact $`128`$-strategy deterministic bounds, positive quantum controls on $`|\Phi^+\rangle`$, and stress tests).
- [`verification_output.txt`](verification_output.txt): Captured clean output of `python3 verify_all.py` (all checks pass with zero errors).
- [`trace/log.md`](trace/log.md): Concise research log of derivations, dead ends identified, and verification checks.
- [`SHA256SUMS`](SHA256SUMS): SHA-256 checksums for all tracked files in this directory.

---

## Reproducing Verification

Run with Python 3 (with `numpy`; do **not** pass `-O` so all `assert` statements execute):

```bash
python3 verify_all.py
```

Verify file integrity:

```bash
sha256sum -c SHA256SUMS
```
