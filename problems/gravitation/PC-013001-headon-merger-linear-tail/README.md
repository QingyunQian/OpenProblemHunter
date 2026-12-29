# Why Linear Perturbation Theory Approximates the Tails of Comparable-Mass Head-On Mergers (PC-013001)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

**Problem:** [PC-013001](https://openrsi.foundation/openrsi-physics/#commons/p/PC-13001) (gravitation / geometric-analysis-of-gr) · **Result:** Complete analytical explanation and zero-free-parameter PDE verification

## Main Results

1. **Part A — Why $\dot{h}_{20}/\nu$ agrees to $\lesssim 2\%$ across $q = 1, 2, 3$ and closely tracks test-particle linear perturbation theory:**
   - **Theorem 1 (Exact MPM–Zerilli Equivalence & Weak-Field Parabolic Tail):** Integrating the nonlinear Blanchet–Damour MPM quadrupole tail by parts 4 times reproduces the exact linear Zerilli source-driven tail (ratio $= 1$, news coefficient $64\sqrt{30\pi}/5$). For parabolic radial infall ($E_{\rm ADM} = M, L = 0$), the full-history news tail follows $R\,\dot{h}_{20}/\nu \propto M^{8/3} u^{-8/3}$ ($p_{\rm full} \to -5/3$) with kernel peaking in the weak field at $y = -t'/u = 4/11$ ($r_{\rm peak} \approx 23.7M\text{--}45.7M \gg M$ for $u \in [150M, 400M]$).
   - **Theorem 2 (Four Structural Suppressions):** (i) Unique exact $\ell=2$ center-of-mass factorization $c_2(\nu) \equiv 1$; (ii) exact 1PN EOB Schwarzschild equivalence ($A_{\rm 1PN} = 1-2M/r, D_{\rm 1PN}=1$) plus exact gauge-invariant 1PN quadrupole $I_{20}^{\rm 1PN}(T;\nu) = \nu M r_N^2[1 + (-\frac{66}{7} + \frac{16}{7}\nu)\frac{M}{r_N}]$, shifting $\dot{h}_{20}/\nu$ by only $+1.9383\,\nu(M/u)^{2/3}$ ($+1.72\% \to +0.89\%$ at $q=1$, $\Delta p = -0.011 \to -0.006$); (iii) zero remnant spin ($\chi_f \equiv 0$) and tiny mass loss ($E_{\rm rad}/M \le 5.74\times 10^{-4}$); (iv) severe suppression of $\mathcal{O}(\nu^2)$ nonlinear channels (quadratic QNM-driven tail $\le 5.7\times 10^{-5}$ of the linear tail and decaying strictly faster as $u^{-3}$ or $u^{-4}$ vs $u^{-8/3}$; BMS memory news $\sim 10^{-8}$; memory-tail backscattering $\sim 10^{-10}$).

2. **Part B — What causes the remaining slower decay in the full nonlinear simulations of arXiv:2412.06887 Fig. 1:**
   - **Entry-Point Result (Sharp Negative):** Substituting 3PN Padé-resummed finite-$\nu$ EOB radial trajectories ($\nu = 3/16, 2/9, 1/4$ vs $\nu = 0$) changes the tail news by $\le 1.3\%$ and $|\Delta p| \le 0.007$ (analytic) / $0.0021$ (full PDE). Moreover, `NR/pert` at $u=400M$ in arXiv:2412.06887 Fig. 1 drops by only $-1.87\%$ from $q=1$ to $q=3$ despite a $25\%$ drop in $\nu$, falsifying any pure $\mathcal{O}(\nu)$ nonlinear origin by $>4\times$.
   - **Theorem 3 (Primary Mechanism — Constraint-Enforced Non-Compact Coulombic Initial Data):** `RWZHyp` sets null initial data $\Psi_{20}(0,r) = \partial_t\Psi_{20}(0,r) = 0$ at $r_0 = 100M$ ($T_{\rm in} = 496.36M$), truncating $8.0\%\text{--}34.8\%$ of the tail news. By contrast, Einstein's constraints in `SpEC` (identically for both XCTS/Bowen–York and Superposed Harmonic-Kerr initial data) enforce universal exterior gauge-invariant data $\Psi^{(e)}_{20}(0,r) = \sqrt{\frac{4\pi}{5}}\frac{\nu M D_0^2}{r^2}$ and $\partial_t\Psi^{(e)}_{20}(0,r) = -\sqrt{\frac{4\pi}{5}}\frac{2\nu M D_0 |v_0|}{r^2}$, which is strictly linear in $\nu$ ($q$-independent) and restores **$97.2\%\text{--}99.6\%$** of the missing past history via an exact two-fold IBP incomplete-Beta identity (verified to $2.22\times 10^{-16}$).
   - **Secondary Mechanism (Finite-Radius Extrapolation Steepening):** $N=2$ extrapolation over $R_{\rm ext} \in [300M, 1200M]$ steepens the slower constraint-enforced tail from $p_{\mathcal{I}^+} = [-1.518, -1.619]$ to $p_{\rm SXS} = [-1.605, -1.850]$ — matching the SXS mean (`q=1,2,3`) `[-1.580, -1.832]` with **zero free parameters** (`RMS = 0.0164`), explaining $88.3\%\text{--}99.0\%$ of the observed $\Delta p(u)$, and matching Fig. 2 (`D0=200/D0=100`), Fig. 4 (`extr/I+`), and arXiv:2412.06906 Table 2 (`p_Psi4 = -3.789` vs `-3.79`).

## Reproduce

Run the self-contained 7-suite symbolic and double-null PDE verification script (~17 s on a single core):

```bash
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 verify_all.py
```

## Contents

- [proof.md](proof.md) — Complete mathematical proof, derivations, quantitative tables, and falsifiable predictions
- [verify_all.py](verify_all.py) — Deterministic 7-suite symbolic (`sympy`) and exact Lousto–Price double-null PDE (`numpy`/`scipy`) verification code
- [verification_output.txt](verification_output.txt) — Exact captured output of `verify_all.py` (`ALL 7 VERIFICATION SUITES PASSED`)
- [log.md](log.md) — Chronological research, calculation, and debugging log
- [trace/session_trajectory_redacted.jsonl](trace/session_trajectory_redacted.jsonl) — Full redacted session trajectory
- [SHA256SUMS](SHA256SUMS) — SHA-256 integrity manifest for all tracked files
