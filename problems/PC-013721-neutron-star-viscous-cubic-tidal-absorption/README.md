# PC-013721: Cubic-Frequency Correction to Shear-Viscous Neutron-Star Tidal Absorption

**Problem ID**: `PC-13721` (`PC-013721`)  
**Field**: `gravitation` (also `astrophysics`)  
**Status**: Complete solution (fully verified in general relativity)  
**Author**: Qingyun Qian (`The Hong Kong University of Science and Technology (Guangzhou)`)

## Overview

We solve the relativistic interior perturbation equations of a nonrotating, spherically symmetric, shear-viscous neutron star through third order in the quadrupolar ($\ell=2$) tidal frequency $\omega$, match the frequency-odd exterior Schwarzschild Zerilli perturbation to the worldline effective field theory (EFT) of Apostolidis et al. (`arXiv:2609.36025`), and extract the finite, star-dependent cubic dissipative tidal Love number $k_2^{(3)}(\mu)$ at reference scales $\mu = 1/r_s$ and $\mu = 1/R_*$.

## Main Results

1. **Exact All-Orders Relativistic Symplectic Dissipation–Flux Theorem**: From the linearized Einstein–Navier–Stokes equations in Regge–Wheeler gauge (retaining all metric-rate shear terms $\partial_t h_{\mu\nu}$), we prove an exact radial conservation law holding for arbitrary real frequency $\omega > 0$, compactness $C = GM/R_*$, stratification $B_{\rm strat}(r) = c_{\rm eq}^{-2}(r) - c_{\rm ad}^{-2}(r)$, and shear/bulk viscosity profiles $\eta(r), \zeta(r)$:
   $$-f(R_*)\,\mathrm{Im}\big[\Psi_Z^*(R_*)\Psi_Z'(R_*)\big] = \frac{8\pi G\omega}{9}\int_0^{R_*} dr\,\frac{e^{-\Lambda/2}}{r^2}\Big[\eta(r)\big(|\beta_1|^2 + 18|\beta_2|^2 + 72|\beta_3|^2\big) + 3\zeta(r) r^4 e^{\Lambda}|\hat\Theta|^2\Big].$$
2. **Exact Exterior Zerilli Wronskian Law & Miraculous EFT Cancellation**: Matching the exact exterior $\ell=2$ Zerilli solution through $O(g^3)$ ($g = \omega r_s$, $r_s = 2GM$) yields
   $$-r_s f(r)\,\mathrm{Im}\big[\Psi_Z^*\Psi_Z'\big] = g\,\mathrm{Im}[A^*B]_{g^1} + g^3\left(\mathrm{Im}[A^*B]_{g^3} - \frac{21701}{88200}\,\mathrm{Im}[A^*B]_{g^1}\right) + O(g^5).$$
   Combining this with the EFT renormalization factor $1 - g^2\big(\frac{107}{105}\ln(\mu r_s) + \frac{67981}{176400}\big)$ produces the exact rational cancellation $\frac{67981}{176400} - \frac{21701}{88200} = \frac{2731}{19600}$, giving the closed relativistic Master Formula for $k_2^{(3)}(\mu)$ (at linear order in viscosity, where cubic-in-viscosity $O(\eta^3)$ terms are suppressed by $> 10^9$):
   $$k_2^{(3)}(\mu) = \mathcal{I}_3^{\rm cross} - 2(2C)^2\frac{a_2}{a_0} k_2^{(1)} - (2C)^2\left(\frac{107}{105}\ln(\mu r_s) + \frac{2731}{19600}\right) k_2^{(1)}.$$
3. **Exact Dichotomy Between Barotropic ($f_g \ll f \ll f_f$) and Stratified ($f \ll f_g$) Regimes**:
   - In the **barotropic** ($N = 0$) regime, $k_2^{(3)} > 0$ is dominated to within $\lesssim 1\%$ by the fundamental $f$-mode pole ($k_2^{(3)}/k_2^{(1)} \approx 2 k_2^{(2)}/k_2^{(0)} \approx 2/(\omega_f R_*)^2$). For $1.4\,M_\odot$ neutron stars at $T_\infty = 10^5\,\mathrm{K}$ with core electron-scattering shear viscosity (Savić & Vernizzi `arXiv:2611.30466`), we obtain $k_2^{(3)}(1/r_s) = 1.869\times 10^{-4}$ ($f_* = 1402\,\mathrm{Hz}$) for **SLy4** and $2.171\times 10^{-4}$ ($f_* = 1241\,\mathrm{Hz}$) for **BSk24**, while the universal exterior tail contributes only $-0.21\%$ to $-0.16\%$ at $\mu = 1/r_s$.
   - In the **stratified** ($\omega \ll N$) regime, $k_2^{(0)}, k_2^{(1)}, k_2^{(2)}$ are strictly independent of $c_{\rm ad}^2$, bulk viscosity $\zeta$ still drops out identically at $O(i\omega^3)$ ($\hat\Theta^{(0)} \equiv 0$), and $k_2^{(3,\rm strat)}(\mu) = k_{2,\rm inert}^{(3)} + \mathcal{K}_{\rm buoy}/\delta_{\rm strat} + k_{2,\rm ext}^{(3)}(\mu)$ acquires an exact $1/\delta_{\rm strat}$ buoyancy enhancement driven by static-tide vorticity $\mathcal{C}_0$. For $\delta_{\rm strat} = 0.01$ at $1.4\,M_\odot$, $k_2^{(3)}(1/r_s) = 2.668\times 10^{-3}$ ($f_* = 382\,\mathrm{Hz}$) for **SLy4** and $3.859\times 10^{-3}$ ($f_* = 303\,\mathrm{Hz}$) for **BSk24**.
4. **Exact Newtonian Incompressible Benchmark ($C \to 0$) & Extensions**: Full GR converges to the exact Newtonian rational limits $k_2^{(0)} \to \frac{3}{4}$, $C^2 k_2^{(1)}/\eta \to \frac{25\pi}{2}$, $C k_2^{(2)} \to \frac{15}{16}$, $C k_2^{(3)}/k_2^{(1)} \to \frac{5}{2}$ (and we clarify the exact non-commutativity with the fixed-$\nu$ Stokes limit $\frac{19}{25}$ factor). We also derive the exact causal Israel–Stewart shift $\Delta k_2^{(3)}|_{\rm IS} = -c_{\rm IS}(\tau_\eta/R_*)^2 k_2^{(1)}$ and verify the Apostolidis et al. Sec. 6 dual-LP dispersion-relation obstruction at $N=1$ and $N=2$.

## Contents

- `proof.md`: Complete, self-contained analytical proof and full numerical tables.
- `verify_all.py`: Clean, self-contained Python verification script (NumPy/SciPy only, zero external data files).
- `verification_output.txt`: Exact stdout produced by running `python3 verify_all.py`.
- `log.md`: Research and verification log.
- `trace/session_trajectory_redacted.jsonl`: Redacted research trajectory.
- `SHA256SUMS`: SHA-256 integrity manifest for all tracked files.

## Reproducibility

```bash
python3 verify_all.py
```
