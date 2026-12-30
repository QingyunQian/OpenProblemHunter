# PC-015725: Universal $N$-Body Repulsive Barrier in Efimov-Associated $N$-Boson Clusters with $N > 4$

**Status:** Solved (**Refutation** of the general Hiyama–Kamimura 2014 conjecture beyond $N = 4$, with an exact analytical and nonadiabatic computational classification of the boundary of residual universality).

## Summary of Main Results

1. **Exact Nonadiabatic Hyperradial Potential Identity (Theorem 1):** Proves the exact Sturm–Liouville decomposition of Hiyama and Kamimura's effective potential $U_N^{(v)}(R_N) = E_N^{(v)} + (\hbar^2/m)f_N^{(v)\prime\prime}/f_N^{(v)}$ into the hyperangular centrifugal wall, adiabatic expectation value, and a strictly nonnegative nonadiabatic Fisher repulsion $Q_{\mathrm{na}}^{(v)}(R_N) \ge 0$, establishing multichannel state-dependence $U_N^{(1)} \neq U_N^{(0)}$ and positive avoided-node Fisher spikes.
2. **3D Simplex Packing Obstruction at $N = 5$ & $N^{5/6}$ Law (Theorem 2):** Proves via the Cayley–Menger determinant ($\det\mathrm{CM}_5 = -5 \neq 0$) that simultaneous equal pairwise separation becomes impossible in $\mathbb{R}^3$ starting precisely at $N = 5$ ($R_5^{\mathrm{pack}}(d) = \sqrt{14/3}\,d = 2.1602\,d$, $+8.01\%$ above $\sqrt{N-1}\,d$), yielding the asymptotic Kepler–Hales scaling $R_N^{\mathrm{pack}}(d) \sim 0.605419\,N^{5/6}d$. Refutes the linear barrier extrapolation $R_{\mathrm{bar}}(N) \approx (N-1)\tilde{r}_{\mathrm{vdW}}$ (which overshoots $^4\mathrm{He}_{10}$ by $+46\%$) while matching DMC 5%-of-peak-height inner-wall radii $R_{5\%}/N^{5/6} \approx 0.915\,\tilde{r}_{\mathrm{vdW}}$ for $N = 5, 6, 8, 10$.
3. **Ground-State Energy & Barrier Refutation (Theorem 3):** Across 14 single-dimer ($n_b = 1$) unitarity potentials sharing the exact $-16/r^6$ tail:
   - Ruelle-unstable finite-core potentials ($\hat{V}(0) < 0$: `Soft6`, `Exp6`, and positive-core `SR20` with $V(0) = +17.05\,\tilde{E}_{\mathrm{vdW}} > 0$) collapse as $E_N \le -c N^2 + O(N)$ ($3.60\times$, $2.42\times$, and $1.78\times$ deeper than `LM2M2` at $N = 10$), while their van der Waals packing barrier collapses ($r_{\min} \to 0.20\,\tilde{r}_{\mathrm{vdW}}$) onto the trivial $O(1)$ centrifugal core wall ($-65\%$ below `LM2M2` at $N=10$, $O(N^{-5/6})\to 0$).
   - Strictly Ruelle-stable power-law repulsive cores (`HS_vdW`, `LJ24`–`LJ7`, $^4\mathrm{He}$) exhibit monotonically *growing* relative spreads with $N$ (`LJ7` vs `HS_vdW`: $+35.7\%$ at $N=3$ to $+51.1\%$ at $N=10$, $+56.3\%$ vs `LM2M2`; `LJ8` vs `LJ12`: $+13.9\% \to +21.3\%$). Approximate universality ($\pm 1\text{--}8\%$) survives only inside the narrow strongly pair-suppressed hard-core subclass ($\xi_{\mathrm{in}} \lesssim 0.015$).
4. **Non-Perturbative Threshold Scattering-Length Refutation (Theorem 4):** Proves rigorously for all $N \ge 4$ that `Soft6` satisfies $|a_N^{(0)-}|/\tilde{r}_{\mathrm{vdW}} \le 4.1884\,N^{-3/4}/(1 - 3.8385/N) \to 0$ (verified by DMC: $a_{10}^{(0)-} = -0.955(10)\,\tilde{r}_{\mathrm{vdW}}$ vs $-1.38(2)$ for `LM2M2`, a $-31\%$ shift; and $-18\%$ even between Ruelle-stable `LJ7` and `LM2M2` at $N = 5$).
5. **Excited Pentamers $5^{(1)}$ (`4+1` Halo):** Independent symmetrized ECG calculations ($N = 4, 5$; $v = 0, 1$) match DMC ground-state energies to $0.03\text{--}0.23\%$ and show that even excited pentamers violate universality by a factor of $>2$ in both energy ($-0.629$ vs $\approx -0.265\,\tilde{E}_{\mathrm{vdW}}$) and inner barrier radius ($1.82$ vs $3.68\,\tilde{r}_{\mathrm{vdW}}$).

## Files

- `proof.md` — Complete mathematical proofs (Theorems 1–4), methodology, benchmark tables (Tables 1–6), classification, and verified references.
- `dmc_nbody.cpp` — Self-contained C++17/OpenMP importance-sampled Diffusion Monte Carlo solver with exact Numerov pair-Jastrow cusp cancellation, forward walking, and `--calib2b` two-body calibration mode.
- `ecg_nbody.cpp` — Independent self-contained C++17 Symmetrized Explicitly Correlated Gaussian (ECG/SVM) solver for $N = 3, 4, 5$ ($v = 0, 1$) with exact analytic Dirichlet–Beta hyperradial densities and $U_N^{(v)}(R_N)$.
- `verify_all.py` — End-to-end verification script (Python 3 standard library + `g++`) running all 7 analytical and live C++17 nonadiabatic checks.
- `verification_output.txt` — Full recorded output of `python3 verify_all.py`.
- `log.md` — Chronological research and verification log.
- `trace/session_trajectory_redacted.jsonl` — Full redacted AI session trajectory.
- `SHA256SUMS` — SHA-256 integrity manifest for all files in this directory.

## Reproduction

```bash
python3 verify_all.py
```

Requires Python 3.8+ (standard library only) and a C++17 compiler (`g++` with OpenMP support). Compiles both C++17 solvers into a temporary directory, executes all 7 analytical and live DMC/ECG checks in parallel, and prints `ALL VERIFICATION CHECKS PASSED`.
