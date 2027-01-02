# PC-91739: Universal Two-Sided Scaling Law for Radiative Heat Transfer Between Two Optimized Bodies of Given Size and Gap

## Result Summary

We **prove** the conjectured universal two-sided scaling law of `PC-91739` across all dimensionless sizes $x = R k_B T / (\hbar c) > 0$ and gaps $s = g / R > 0$: there exist explicit absolute constants $0 < C_- \le C_+ < \infty$ (with constructive analytical witnesses $C_- = 10^{-14}$ and $C_+ = 10^8$; exact multi-multipole Mie checks in `verify_all.py` achieve $K_{[1,2]}/(K_0 \Phi) \in [0.047, 0.750]$ across all tested regimes) such that, with retuning allowed at each $(x, s)$,
$$C_-\, \Phi(x, s) \le \sup_{\mathcal{S}} \frac{K_{[1,2]}}{K_0} \le \sup_{\mathcal{D}} \frac{K}{K_0} \le C_+\, \Phi(x, s), \qquad \Phi(x, s) = \frac{s^{-1} + x + x^2}{(1 + s)^2}.$$

The three terms of $\Phi(x, s)$ correspond directly to the three physical transport mechanisms of full retarded fluctuational electrodynamics:
- $s^{-1}/(1+s)^2$: near-field evanescent transport ($s^{-1}$ surface modes across the curved gap for $s \ll 1$; $s^{-3} = (R/d)^3$ quasistatic hybridized dipole bandwidth for $s \gg 1, x s \ll 1$).
- $x/(1+s)^2$: super-Planckian subwavelength far-field dipole resonance ($x \ll 1, x s \gg 1$), where peak absorption cross section $\sim \lambda^2$ over radiation-damped bandwidth $\Delta\omega/\omega \sim x^3$ yields $\tau_{\text{peak}} (\Delta\omega/\omega) \sim (x s)^{-2} \cdot x^3 = x / s^2$.
- $x^2/(1+s)^2$: geometric-optics blackbody radiation ($x \gg 1$), with $\sim x^2$ propagating modes and view factor $\sim (1+s)^{-2}$.

## Overview of Proof Architecture

1. **Universal Upper Bound ($\sup_{\mathcal{D}} K/K_0 \le C_+ \Phi(x, s)$):**
   - *Exact imaginary-frequency Herglotz–PEC variational theorem* (Lemma 2.3): for every arbitrary shape $\Omega \subseteq B_1 \cup B_2$ and arbitrary local reciprocal multi-pole Lorentz/Drude susceptibility $\chi(\mathbf{r}, \omega)$, $\frac{2}{\pi}\int_0^\infty \frac{\omega}{\omega^2+\xi^2} \operatorname{Im}\mathbb{T}(\omega)\, d\omega = \mathbb{T}(i\xi) \preceq \mathbb{T}^{\mathrm{PEC}}_B(i\xi)$, bounded above by the Euclidean Maxwell energy functional $\int_{\mathbb{R}^3} (\kappa^{-2} |\nabla\times\mathbf{u}|^2 + |\mathbf{u}|^2)\, d^3\mathbf{r}$ for any $H(\operatorname{curl})$ extension $\mathbf{u}|_B = \mathbf{e}|_B$. This eliminates the solenoidal blow-up of static ($\xi = 0$) sum rules for unbounded oscillator strengths and handles arbitrary Drude poles ($\Omega_\nu = 0$).
   - *Close/moderate gaps ($s \le 40$)*: dyadic Weyl decomposition on the separating midplane into low/mid-$q$ ($|\mathbf{q}| \le 2 k_m$, handled by a 4-line Rank-$N$ + Trace-Norm Lemma with $N \le C(1 + z_m^2)$ plus super-exponential VSH tail) and deep evanescent ($|\mathbf{q}| > 2 k_m$, decoupled from $\omega$ via an exact Laguerre/power series with $\theta \le 1/6$ and bounded via an explicit paraboloid-reflection trial field and Tonelli–Gamma integration).
   - *Large separations ($s > 40$, $D > 42$)*: partitioned into $k d \le 2$ (exact 3-term imaginary-frequency Green's function split + exact modified-Bessel PEC Casimir operator bound $\|\mathcal{K}(\kappa)\|_1 \le C/D^3$), $k d > 2, z \le 1$ (rank-2 far-field plane-wave split + VSH-sandwiched multiple-scattering trace bound that eliminates logarithmic superdirectivity factors), and $z > 1$ (self-contained Sonine–Pólya Hankel + Parseval/Unsöld VSH translation Frobenius bound $\|\mathcal{U}_{LL}\|_F^2 \le C z^2/D^2$ combined with a Woodbury Rank-$3N$ + Contraction-$M_B$ decomposition for $D \le 10^4 e^{2 z_m}$ and a degree-1 Fraunhofer expansion for $D > 10^4 e^{2 z_m}$).
2. **Attaining Lower Bound ($\sup_{\mathcal{S}} K_{[1,2]}/K_0 \ge C_- \Phi(x, s)$):**
   Three explicit pairs of identical homogeneous single-pole Drude ($\Omega = 0$) spheres cover the entire $(x, s)$-plane:
   - *Design 3* (broadband weakly-lossy Drude sphere): exact Neumann-series contraction using a 6-line 3D Strong Huygens' Principle bound $\|\mathbb{G}^{\mathrm{vac}}_{BB}(\omega)\|_{\mathrm{op}} \le 4 + 16 z$ together with the exact identity $\operatorname{Tr}(|\mathbb{G}^{\mathrm{vac}}(\mathbf{r})|^2) = (2 k^4 + 2 k^2/r^2 + 6/r^4)/(16\pi^2 r^2)$.
   - *Design 2* (localized quadrupole-tiling Drude sphere for $x \ge 1, s < 0.0025/x^2$): exact uniform passivity bound $\|\mathbb{T}\|_{\mathrm{op}} \le \eta$ plus $\Theta(s^{-1})$ orthonormal double-ball quadrupole witnesses with closed-form Gauss mean-value-theorem electrostatic coupling $c_0 = 2389/300000$.
   - *Design 1* (critically-coupled resonant electric-dipole Drude sphere for $x < 0.05, s > 10$): exact multi-multipole VSH Schur complement proving higher multipoles perturb the dipole resonance by $< 10^{-3}$ relative error in both near-field ($x D \le 1$) and far-field ($x D > 1$) sub-regimes.

## Files

- `proof.md`: Complete, self-contained mathematical proof of Theorem 1 with all core lemmas and explicit constants.
- `verify_all.py`: Standalone Python verification script checking all analytical identities, special-function bounds, VSH translation Frobenius bounds, PEC Casimir trace norms, Herglotz sum rules, and exact multi-multipole Mie heat transfer for all three lower-bound designs.
- `verification_output.txt`: Verbatim output from running `verify_all.py` (ending with `ALL CHECKS PASSED`).
- `log.md`: Chronological research log documenting literature checks, intermediate obstacles, and resolution steps.

## Reproduction

```bash
python3 verify_all.py
```
