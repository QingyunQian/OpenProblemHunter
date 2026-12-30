# Why Linear Perturbation Theory Approximates the Tails of Comparable-Mass Head-On Mergers (PC-013001)

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

**Problem:** [PC-013001](https://openrsi.foundation/openrsi-physics/commons/p/PC-013001/) (gravitation / geometric-analysis-of-gr) · **Result:** Partial analytical and double-null PDE resolution (Revision 2: solved XCTS conformal fields for Gaussian-attenuated SKS/SHK free data of arXiv:0805.4192 Eqs. (22)–(23) including exact $\mathcal{O}(v_a^2)$ boost quadrupole; Revision 1: absolute-amplitude reconciliation, strict like-for-like residuals, and explicit initial-data-family & quasi-static assumptions)

## Main Results

1. **Part A — Why $\dot{h}_{20}/\nu$ agrees to $\lesssim 2\%$ across $q = 1, 2, 3$ and closely tracks test-particle linear perturbation theory:**
   - **Theorem 1 (Exact MPM–Zerilli Equivalence & Weak-Field Parabolic Tail):** Integrating the nonlinear Blanchet–Damour MPM quadrupole tail by parts 4 times reproduces the exact linear Zerilli source-driven tail (ratio $= 1$, news coefficient $64\sqrt{30\pi}/5$). For parabolic radial infall ($E_{\rm ADM} = M, L = 0$), the full-history news tail follows $R\,\dot{h}_{20}/\nu \propto M^{8/3} u^{-8/3}$ ($p_{\rm full} \to -5/3$) with kernel peaking in the weak field at $y = -t'/u = 4/11$ ($r_{\rm peak} \approx 23.7M\text{--}45.7M \gg M$ for $u \in [150M, 400M]$).
   - **Theorem 2 (Four Structural Suppressions):** (i) Unique exact $\ell=2$ center-of-mass factorization $c_2(\nu) \equiv 1$; (ii) exact 1PN EOB Schwarzschild equivalence ($A_{\rm 1PN} = 1-2M/r, D_{\rm 1PN}=1$) plus exact gauge-invariant 1PN quadrupole $I_{20}^{\rm 1PN}(T;\nu) = \nu M r_N^2[1 + (-\frac{66}{7} + \frac{16}{7}\nu)\frac{M}{r_N}]$, shifting $\dot{h}_{20}/\nu$ by only $+1.9383\,\nu(M/u)^{2/3}$ ($+1.72\% \to +0.89\%$ at $q=1$, $\Delta p = -0.011 \to -0.006$); (iii) zero remnant spin ($\chi_f \equiv 0$) and tiny mass loss ($E_{\rm rad}/M \le 5.74\times 10^{-4}$); (iv) severe suppression of $\mathcal{O}(\nu^2)$ nonlinear channels (quadratic QNM-driven tail $\le 5.7\times 10^{-5}$ of the linear tail and decaying strictly faster as $u^{-3}$ or $u^{-4}$ vs $u^{-8/3}$; BMS memory news $\sim 10^{-8}$; memory-tail backscattering $\sim 10^{-10}$).

2. **Part B — What causes the remaining slower decay in the full nonlinear simulations of arXiv:2412.06887 Fig. 1:**
   - **Entry-Point Result (Sharp Negative):** Substituting 3PN Padé-resummed finite-$\nu$ EOB radial trajectories ($\nu = 3/16, 2/9, 1/4$ vs $\nu = 0$) changes the tail news by $\le 1.3\%$ and $|\Delta p| \le 0.007$ (analytic) / $0.0021$ (full PDE). Moreover, `NR/pert` at $u=400M$ in arXiv:2412.06887 Fig. 1 drops by only $-1.87\%$ from $q=1$ to $q=3$ despite a $25\%$ drop in $\nu$, falsifying any pure $\mathcal{O}(\nu)$ nonlinear origin by $>4\times$.
   - **Theorem 3 (Primary Mechanism — Initial-Data-Selected Non-Compact Coulombic Exterior Data from Solved Attenuated `SpEC` XCTS Free Data):** Away from the black holes, the Einstein constraints leave exterior radiative data free; however, under `SpEC`'s standard radiation-free XCTS free data (conformally flat Brill–Lindquist/Bowen–York, Gaussian-attenuated SHK, and Gaussian-attenuated **Superposed Kerr–Schild** of `arXiv:0805.4192` Eqs. (22)–(23); `arXiv:2412.06887` cites these XCTS/SKS methods without printing the explicit family label or numerical weights $(w_1, w_2)$ for `SXS:BBH:3991`/`3994–3998`), solving the linearized XCTS Hamiltonian constraint for the attenuated free data yields an exponentially conformally flat exterior physical metric with identical leading quadrupole $\Psi^{(e)}_{20}(0,r) = \sqrt{\frac{4\pi}{5}}\frac{\nu M D_0^2}{r^2}$ at $v_a = 0$ (independently of $w_a$) and $< 0.6\%$ $\mathcal{O}(v_a^2 w_a^2/D_0^2)$ boost correction ($c_{2,\rm int}^{(a)} = -\frac{11}{30}m_a v_a^2 w_a^2$, strictly linear in $\nu$) across $M_a \lesssim w_a \lesssim 0.75 D_0$. Combined with the quasi-static exterior time-derivative approximation $\partial_t\Psi^{(e)}_{20}(0,r) = -\sqrt{\frac{4\pi}{5}}\frac{2\nu M D_0 |v_0|}{r^2}$, this restores **$97.2\%\text{--}99.6\%$** of the missing past history truncated by `RWZHyp`'s null initial data (verified via an exact two-fold IBP incomplete-Beta identity to $2.22\times 10^{-16}$).
   - **Secondary Mechanism, Strict Like-for-Like Ratios & Absolute-Amplitude Reconciliation:** $N=2$ extrapolation over $R_{\rm ext} \in [300M, 1200M]$ steepens the Coulombic-ID tail from $p_{\mathcal{I}^+} = [-1.518, -1.619]$ to $p_{\rm SXS} = [-1.605, -1.850]$ (`RMS = 0.0164` vs SXS mean `[-1.580, -1.832]`, explaining $88.3\%\text{--}99.0\%$ of $\Delta p(u)$). In strict like-for-like comparison, `XCTS(SXS)/zero(I+)` $= 1.082\text{--}1.338$ vs observed `1.102–1.432` (`q=1`) and `1.108–1.405` (`q=3`), leaving an unnormalized residual of $+1.9\%\text{--}+7.0\%$ (`q=1`, $+2.4\%\text{--}+5.0\%$ `q=3`) or $-8.2\%\text{--}-3.6\%$ after dividing out the $+11.0\%$ SXS/pert ringdown-peak offset (`0.1852/0.1668`). For absolute amplitudes, our unrescaled $z$-axis PDE matches DRPP (1971) to $0.35\%$, arXiv:2406.17018 Fig. 4 to $0.4\text{--}2.7\%$, and arXiv:2412.06887 Fig. 6 (`SXS:BBH:3996` $D_0=400M$ rotated $(2,0)$ $|\Psi_4^{20}|/\nu$) to $1.5\text{--}2.9\%$ with zero rescaling, while sitting $29\text{--}33\%$ above Fig. 1 `pert` and $24\text{--}27\%$ above Fig. 1 `q=1` (documented explicitly as an overall normalization discrepancy on the `sqsum-m` news plots matching $\sqrt{8/5}\approx 1.265$ as a hypothesis, withdrawing any unqualified claim of reproducing absolute Fig. 1 amplitudes without a normalization factor).

## Reproduce

Run the self-contained 7-suite symbolic and double-null PDE verification script (~50 s on a single core):

```bash
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 python3 verify_all.py
```

## Contents

- [proof.md](proof.md) — Complete mathematical proof, derivations, quantitative tables, and falsifiable predictions
- [verify_all.py](verify_all.py) — Deterministic 7-suite symbolic (`sympy`) and exact Lousto–Price double-null PDE (`numpy`/`scipy`) verification code
- [verification_output.txt](verification_output.txt) — Exact captured output of `verify_all.py` (`ALL 7 VERIFICATION SUITES PASSED`)
- [log.md](log.md) — Chronological research, calculation, and debugging log
- [trace/session_trajectory_redacted.jsonl](trace/session_trajectory_redacted.jsonl) — Full redacted initial session trajectory
- [trace/revision_1_trajectory_redacted.jsonl](trace/revision_1_trajectory_redacted.jsonl) — Full redacted revision-1 session trajectory
- [trace/revision_2_trajectory_redacted.jsonl](trace/revision_2_trajectory_redacted.jsonl) — Full redacted revision-2 session trajectory
- [SHA256SUMS](SHA256SUMS) — SHA-256 integrity manifest for all tracked files
