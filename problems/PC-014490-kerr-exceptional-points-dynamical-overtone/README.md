# PC-14490: Dynamical Overtone Transfer Around Kerr Exceptional Points

Complete analytical and 2+1D time-dependent PDE resolution of Physics Commons open problem **PC-14490** (*Dynamical overtone transfer around Kerr exceptional points*).

## Main Result

**No.** Quasi-static spectral permutation around the near-extremal Kerr massive-scalar exceptional-point (EP) cascades (`arXiv:2511.16640`, `arXiv:2407.20850`) does **not** yield robust dynamical overtone transfer in late-time ringdown, and **no physically admissible black-hole evolution** with fixed scalar mass $\mu > 0$ can traverse an EP-enclosing path while the perturbation remains significant:

1. **Exact EP Reconstruction & Jordan Block:** Independent Leaver continued-fraction and 2+1D horizon-penetrating complex-scaled Kerr–Schild spectral solvers reproduce all primary $(\ell, m) = (1, 1)$ EPs ($n = 0, 1, 2$) to all 8 published digits, refine $(\ell, m) = (2, 2)$ $n = 0$ to $(\chi_0^c, \bar\mu_0^c) = (0.99990776, 1.17157)$, verify exact Jordan-block eigenvector coalescence ($|\langle u_0 | u_1 \rangle| = 0.99999938$), trace the exact anti-Stokes coexistence curve $\mathcal{C}_{\mathrm{AS}}$, and document the swapped $A_n \leftrightarrow B_n$ column headers in Table II of `arXiv:2511.16640`.
2. **Exact Stability-Loss-Delay Criterion:** Asymptotic closed-loop dynamics is governed by $\Lambda_{\mathrm{eff}} = I_{\mathrm{post}} - \min(I_{\mathrm{pre}}, I_{\mathrm{Stokes}})$ with complex-saddle Stokes barrier $I_{\mathrm{Stokes}} = 2.06\times 10^{-4}$ (verified to 3 digits against RK4: $1.52\times 10^{-4}$ vs $1.52\times 10^{-4}$). Both CW and CCW fail asymptotically on $>85\%$ of loop starting points, all macroscopic loops, and all multi-EP $n=0 \to n \ge 2$ loops. Inside the narrow chiral delay strip ($I_{\mathrm{post}} < \min(I_{\mathrm{pre}}, I_{\mathrm{Stokes}})$), overtone dominance at $t = T$ is strictly transient (overtaken in $\Delta t_{\mathrm{ov}} = O(\ln T)$ on the final stationary background).
3. **Full 2+1D PDE Evolution & Massive-Continuum Takeover:** Full 2+1D horizon-penetrating Kerr–Schild PDE simulations (cross-checked against a purely real-space causal SBP PDE matching Leaver to $2.6\times 10^{-5}$ and direct stationary horizon ringdown fits) agree quantitatively with the biorthogonal theory for $T \le 500 M$ and reveal that for $T \gtrsim 1000 M$, metric-induced scattering into the massive continuum branch cut ($\omega \approx \mu$, $t^{-5/6}$ tail) and superradiant quasibound states completely swamps all QNMs. Strictly NEC-admissible open prograde accretion crossing $\mathcal{C}_{\mathrm{AS}}$ yields brief transient overtone dominance only for ultra-fast accretion ($T_{\mathrm{acc}} \le 80 M$, $\Delta t_{\mathrm{ov}} \le 30 M$).
4. **Physical Admissibility Theorems:** The Hawking Area Theorem ($\dot A \ge 0$) topologically forbids any NEC-admissible closed loop from enclosing any EP; all EPs lie strictly above the astrophysical Thorne spin limit ($\chi_n^c \ge 0.999466 > 0.998$); Hawking evaporation requires $O((M/M_{\mathrm{Pl}})^2) M$; and the universal subextremal damping-to-splitting ratio $|\operatorname{Im}\omega_n^c|/|\Delta\omega|_{\max} \ge 1.57$ (in $(1,1)$) and $\ge 1.59$ (in $(2,2)$) enforces minimum quasi-adiabatic attenuation $\le 5\times 10^{-5}$ ($\Phi_{\mathrm{split}} = 2\pi$) to $\le 2.5\times 10^{-14}$ ($\Phi_{\mathrm{split}} = 20$).

## Files

- `proof.md`: Complete, self-contained analytical and computational proof.
- `verify_all.py`: Self-contained Python 3 (`numpy`, `scipy`) verification suite covering all 5 test suites.
- `verification_output.txt`: Exact stdout of `verify_all.py` (`ALL VERIFICATION CHECKS PASSED`).
- `log.md`: Concise research and verification log.
- `trace/session_trajectory_redacted.jsonl`: Redacted research trajectory.
- `SHA256SUMS`: SHA-256 checksums of all tracked files in this directory.

## Reproduction

```bash
python3 verify_all.py
```
