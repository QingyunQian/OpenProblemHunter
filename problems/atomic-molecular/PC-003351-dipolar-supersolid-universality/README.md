# Universality Class of the Tubular Dipolar Superfluid-to-Supersolid Transition

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | https://github.com/QingyunQian | QingyunQian | solver

Problem: **PC-003351** (`PC-3351`) — full solution.

## Summary of Result

For zero-temperature $^{164}\mathrm{Dy}$ ($a_{\mathrm{dd}} = 130.8\,a_0$) in an axially infinite tube ($\omega_\perp = 2\pi \times 150\,\mathrm{Hz}$, transverse dipole polarization, $\bar{n} = 2500\,\mu\mathrm{m}^{-1}$) in the thermodynamic limit with $(1+1)\mathrm{D}$ quantum fluctuations included:

1. **Universality class:** **$(1+1)\mathrm{D}$ XY / Berezinskii–Kosterlitz–Thouless (BKT)** (transition from a one-component Tomonaga–Luttinger superfluid to a two-component Tomonaga–Luttinger supersolid with quasi-long-range crystalline order). Axial parity forbids a linear-in-$\partial_\tau$ Berry term (enforcing exact $z = 1$), the $1/|z|^3$ dipolar tail is short-range relevant at $k_r > 0$, the retarded acoustic density–amplitude coupling is strongly irrelevant ($y_{\mathrm{ac}} = -2$), and the marginal Galilean drag plus strain–density coupling preserves exact logarithmic vortex interactions with closed-form stiffness $K_{\mathrm{eff}} = \frac{B}{\hbar k_r^2 c_1 c_2}\frac{c_1 c_2 + c_s^2}{c_1 + c_2}$. Mechanical stability against a Bergman–Halperin first-order instability holds by a $>200\times$ margin ($\lambda_{\mathrm{ac}}\, u_n\chi_E^{\max} \approx 0.0046 \ll 1$).
2. **Asymptotic scaling of $\xi$ and $\tau$:** **BKT essential singularity** (not a power law; formally $\nu = \infty$) with **exact dynamical exponent $z = 1$**:
   $$\xi(a_s) \simeq \xi_0 \exp\!\left(\frac{b}{\sqrt{\delta}}\right), \qquad \tau(a_s) = \frac{\xi(a_s)}{c_r^{\mathrm{ren}}} \simeq \tau_0 \exp\!\left(\frac{b}{\sqrt{\delta}}\right) \qquad \left(\delta = \frac{a_s - a_s^{\mathrm{BKT}}}{a_s^{\mathrm{BKT}}} \to 0^+\right),$$
   and algebraic crystalline decay $g^{(2)}_{\mathrm{mod}}(z) \propto \cos(k_r z)|z|^{-\eta(a_s)}$ with $\eta(a_s) = 1/(2\pi K_{\mathrm{eff}}) \le 1/4$ for $a_s < a_s^{\mathrm{BKT}}$. Published finite-rate eGPE exponents ($\nu \approx 0.57, z \approx 1.05$) sit in the pre-asymptotic mean-field crossover outside the narrow quantum Ginzburg window ($\Delta a_s^{\mathrm{BKT,bare}} \approx 2.32 \times 10^{-3}\,a_0$, $G_i \approx 2.5 \times 10^{-5}$, $\tau_Q^{\mathrm{Gi}} \approx 173\,\mathrm{s}$ for an $8\,a_0$ ramp).
3. **Fate of the Bogoliubov compressibility step:** **Does not survive.** The equilibrium compressibility $\kappa(a_s) = \kappa_0 / [1 - \gamma^2\chi_0\chi_E^{\mathrm{incomp}}(r)]$ is strictly $C^\infty$ continuous across $a_s^{\mathrm{BKT}}$ (zero discontinuity, zero divergence). The $0.31\%$ Bogoliubov step ($n\Delta\kappa_{\mathrm{MF}} h \approx 0.0053\,\mathrm{kHz}^{-1}$) is smoothed over the Ginzburg window into a gentle $C^\infty$ crossover with a slight non-universal peak shifted by $\approx +4.0 \times 10^{-4}\,a_0$ onto the superfluid side of $a_s^{\mathrm{BKT}}$.

## Files

- [proof.md](proof.md): Complete analytical derivation, microscopic 3D parameter tables, RG stability analysis, and Monte Carlo verification summary.
- [verify_all.py](verify_all.py): Self-contained 4-suite verification script (3D/reduced-3D eGPE + eigenbasis BdG, EFT vortex-stiffness & dipolar-tail checks, C++17 Wolff+Fourier-Gibbs Monte Carlo driver & fits, Kosterlitz RG ODE & KZ crossover).
- [mc_2d_o2_acoustic.cpp](mc_2d_o2_acoustic.cpp): Standalone C++17 Wolff-cluster + exact Fourier-Gibbs coupled acoustic-mode lattice Monte Carlo code.
- [verification_output.txt](verification_output.txt): Recorded output of `python3 verify_all.py --full`.
- [log.md](log.md): Research and verification log.
- [trace/session_trajectory_redacted.jsonl](trace/session_trajectory_redacted.jsonl): Full redacted AI session trajectory.
- [SHA256SUMS](SHA256SUMS): File integrity checksums.

## Reproduce

```bash
python3 verify_all.py          # fast reproducible verification (~60 s)
python3 verify_all.py --full   # full L <= 128, Nrho = 64 benchmark
```

Requires Python 3 (`numpy`, `scipy`) and a C++17 compiler (`g++`).
