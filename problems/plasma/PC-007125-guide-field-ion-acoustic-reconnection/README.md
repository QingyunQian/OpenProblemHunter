# PC-007125: Finite-Guide-Field Effects on Ion-Acoustic Instability During Cold-Ion Reconnection

Complete analytical and first-principles numerical resolution of Physics Commons problem **PC-007125** (posed in D. Li, Z. Liu & N. F. Loureiro, *J. Plasma Phys.* 2026, arXiv:2505.08983, §4.4.1 & Appendix E).

## Key Results

1. **In-Plane Instability (Theorem 1):** At strictly perpendicular propagation ($k_\parallel = 0$), continuous inverse electron Landau damping vanishes identically for any $B_g > 0$, producing a non-monotonic three-regime transition controlled by $\mathcal{M}_e = \Omega_{ce}/(\pi\gamma_{\mathrm{IA}}^{\max})$ and $k_1\lambda_{Di}$: weak-field cyclotron-overlap IAI $\to$ intermediate-field reactive **ECDI** (peaking up to $3.7\times\gamma_{\mathrm{IA}}$ in narrow Bernstein spikes while broadband filling collapses) $\to$ **reactive collapse into a sub-Debye $B_g^{-3}$ dissipative negative-energy Bernstein tail** at $k_1\lambda_{Di} \gtrsim 0.75$ (falling $>25\times$ below peak ECDI linearly and quenching completely in nonlinear PIC). Oblique propagation ($k_\parallel \neq 0$) restores MTSI/OMIA when $k_\parallel^{\mathrm{opt}}L_\parallel \gtrsim 2\pi$, with finite-$\beta_e$ $3\times 3$ electromagnetic screening suppressing small-obliquity MTSI ($k_\parallel/k_\perp \lesssim 0.1$) by $3\text{--}11\times$ and shifting electrostatic-dominated ($\ge 94\%$) growth to higher obliquity. In 2D reconnection ($k_z=0$), field-line tilt along flanks and separatrices explains persisting wave activity at $B_g \sim B_0$ while predicting $12\times$ (at $B_g/B_0=4$) to $34\times$ (at $B_g/B_0=6$) X-point collapse.
2. **Out-of-Plane Instability (Theorem 2):** Strictly parallel ($\mathbf{k}\parallel\mathbf{B}_g$) onset $U_{d,\mathrm{IAI}}(T_e/T_i, m_i/m_e)$ and peak growth rate are **identically $B_g$-invariant**. For $\Omega_{ce}/\omega_{pe} \gtrsim 0.5$, magnetization broadens and amplifies the oblique unstable wing ($\gamma(60^\circ)$ nearly doubles; solid-angle growth weight rises $+54\%$) and flips nonlinear ion heating from $T_{i,\parallel} > T_{i,\perp}$ to $T_{i,\perp} > T_{i,\parallel}$. In strong-guide-field sub-ion reconnection, parallel ion heating is bounded by $\Delta T_{i,\parallel}/T_{i0} \lesssim [(\lambda/\rho_i)(\delta B_\perp/B_g)]^2 \ll 1$, reversing the $B_g=0$ macro-reconnection $T_{i,zz}$ handicap.
3. **Sub-Ion-Scale Turbulent Eddies in a Strong Mean Field (Theorem 3 & Corollary 4):** Naive drift-vs-$c_s$ estimates (Appendix E Eqs. (E1)–(E5)) **fail as a sufficient criterion** and break down for the in-plane branch due to: (i) strong-guide-field electron-only outflow suppression $u_{\mathrm{out},\lambda}/v_{A,e,\perp\lambda} \sim \sqrt{\beta_e/(2+\beta_e)}$, (ii) exact mass/temperature-ratio threshold $\Phi_{\mathrm{IA}}$, (iii) electron magnetization $\mathcal{M}_e \gg 1$ and tilt-demagnetization criterion $\mathcal{P}_{\mathrm{tilt}} \gtrsim 0.5$, and (iv) a new convective / eddy-lifetime gain cutoff $\lambda \ge \lambda_{\mathrm{gain}} > d_e$ that leaves in-plane IAI gain-starved ($N_{e,\mathrm{in}} \approx 0\text{--}5 < 10$) across typical solar-wind, inner-heliosphere, coronal, and magnetosheath sub-ion eddies while allowing out-of-plane parallel IAI to dominate in the upper sub-ion window $\lambda_{\mathrm{gain}} < \lambda < \rho_i$ (or $\rho_s$).

## Verification & Files

- `proof.md` — Complete mathematical proofs, exact magnetized ES and $3\times 3$ EM kinetic tables, Appendix E re-derivation, and PIC analysis.
- `verify_all.py` — Self-contained 6-suite verification script (Python/NumPy/SciPy exact ES & $3\times 3$ EM Vlasov–Maxwell solvers + embedded compiled C++17 1D/2D spectral-Poisson magnetized-drift PIC & 2D3V electromagnetic Yee–Esirkepov sub-ion eddy PIC).
- `verification_output.txt` — Complete verbatim execution output (`ALL 6 VERIFICATION SUITES PASSED`).
- `log.md` — Chronological derivation and numerical verification log.
- `trace/session_trajectory_redacted.jsonl` — Full redacted session trajectory.
- `SHA256SUMS` — SHA-256 integrity manifest.

Run verification:
```bash
python3 verify_all.py
```
