# PC-004495 — Proliferation, Dynamics, and Anisotropic Pairing of Quantized Vortices in a Two-Dimensional Strongly Dipolar Stripe Supersolid

This directory contains a complete analytical and two-dimensional extended Gross–Pitaevskii equation (2D eGPE) solution for Physics Commons problem **PC-004495** (*Proliferation, dynamics, and anisotropic pairing of quantized vortices in a two-dimensional strongly dipolar stripe supersolid*).

## Summary of Results

Using exact quasi-2D dipolar eGPE theory anchored to experimental $^{166}\mathrm{Er}$ parameters ($a_{\mathrm{dd}}/l_z = 0.01274$, $\bar{n} l_z^2 = 120$, tilt $\alpha = 60^\circ$, contrasting an unmodulated dipolar control $\mathcal{C} = 0$ against phase-coherent stripe supersolids at $\mathcal{C} \in \{0.610, 0.745, 0.873\}$ at identical density and tilt), we establish four theorems verified across 6 deterministic symbolic and 2D eGPE suites:

1. **Theorem 1 (Exact Superfluid Tensor & Scale-Invariant Pair Anisotropy):** Exact Leggett-bound saturation $f_s^\parallel = 1$, $f_s^\perp = [\langle n_0^{-1}\rangle\bar{n}]^{-1} < 1$ (verified via twisted-BC L-BFGS-B to $8\times 10^{-7}\text{–}2\times 10^{-6}$), giving a scale-invariant long-range angular pair anisotropy $\Delta E_{\mathrm{hydro}}^{\perp-\parallel} = -q_1 q_2 \frac{K(\mathcal{C})}{2}\ln(1/f_s^\perp)$ persisting at $R \gg d_s$, while trough vortex core energy drops $2.16\times$ and Peierls–Nabarro barrier $\Delta E_{\mathrm{PN}} = 2U_0$ rises from $0$ to $2.338\,K(\mathcal{C})$.
2. **Theorem 2 (Anisotropic Vortex Mobility & HVI–Adler Depinning):** Reduction of dissipative Hall–Vinen–Iordanskii dynamics to an exact Adler depinning threshold $F_y^{\mathrm{crit}}(\mathcal{C}) = k_s U_0(\mathcal{C})$, with a $33\times$ longitudinal channeling enhancement ($|v_x/v_y|: 0.13 \to 4.33$) under transverse superflow, $30\times$ sub-threshold pinning, and $6.5\times$ suppression of transverse drift under longitudinal superflow.
3. **Theorem 3 (Opposite-Circulation VA Pairs: Persistent Paired Motion, Retrograde Reversal, & Angle-Reversing Annihilation):** Exact universal saddle-node bifurcation $s\sin s = 1/\Lambda(\mathcal{C})$ at $\Lambda_c = (s_c\sin s_c)^{-1} \approx 0.549539$ ($D_c/d_s \approx 0.6458$). Above $\Lambda_c$, ridge-straddling pairs ($\theta_0 = \pi/2$) form a bound minimum enabling persistent paired translation—including anomalous retrograde motion ($\Delta X = +4.75$ vs prograde $-3.03$ at $\mathcal{C}=0$)—and **complete arrest of dissipative annihilation** ($\tau_{\mathrm{ann}} = \infty$ vs $37.00$ at $\mathcal{C}=0$). Oblique pairs ($\theta_0 = \pi/4$) convert into channeled persistent motion with bounded transverse excursion and $8.6\times$ enhanced longitudinal rocking. Conversely, same-trough pairs ($\theta_0 = 0$) suffer ridge-reflection squeezing that **accelerates annihilation by $3.4\times$** ($\tau_{\mathrm{ann}}: 5.12 \to 1.50$).
4. **Theorem 4 (Equal-Circulation VV Orbits & Moving-Obstacle Vortex Proliferation):** Exact closed-form VV contours with exponential aspect-ratio growth $\mathcal{A}_{\mathrm{VV}} = f_s^{\perp -1/2}e^{2\Lambda}$ (transitioning from compact co-rotation, aspect $1.30$, to ridge-locked anti-parallel channel sliding for $\theta_0=\pi/2$ and trough-confined stretching with aspect $11.30$ for $\theta_0=0$); and moving repulsive Gaussian obstacle sweeps confirming exact charge neutrality ($N_+ = N_-$), strong directional anisotropy ($v_c^\perp < 0.5$ vs $v_c^\parallel \approx 1.1$), up to $7\times$ enhanced proliferation for perpendicular sweeps, lowered parallel nucleation threshold, non-monotonic peaking at $\mathcal{C}\approx 0.61\text{–}0.74$, and 70–100% trough localization of surviving vortices.

## Contents

- `proof.md`: Complete self-contained analytical proofs (Theorems 1–4), 2D eGPE methodology, matched-control comparison tables, and 16 verified references.
- `verify_all.py`: Self-contained deterministic SymPy + 2D eGPE verification script (6 suites, zero warnings under `python3 -W error -B`).
- `verification_output.txt`: Verbatim stdout from an independent clean replay of `verify_all.py`.
- `log.md`: Research, derivation, and verification log.
- `trace/session_trajectory_redacted.jsonl`: Redacted AI solver trajectory.
- `SHA256SUMS`: Integrity checksums for all tracked artifacts.

## Reproducibility

```bash
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 \
  python3 -W error -B verify_all.py
```

Verify checksums:

```bash
shasum -a 256 -c SHA256SUMS
```
