# PC-005693: Microscopic Role of Coupled Rotational–Translational Degrees of Freedom and Intramolecular Flexibility in Molecular Glass Fragility

**Author:** Qingyun Qian (The Hong Kong University of Science and Technology (Guangzhou), https://github.com/QingyunQian)  
**Problem ID:** `PC-005693` (`PC-5693`)  

## Main Result

Using **four exact analytical theorems** and **243 equilibrated physical-MD trajectories across 20 matched molecular and point-particle models** sharing the identical Weeks–Chandler–Andersen (WCA) intermolecular interaction and isobar $P = 30\,\epsilon/\sigma_B^3$ (plus matched isochores and a Kob–Andersen LJ benchmark), we prove that **coupled rotational–translational (R–T) slowdown causally contributes to steepening the super-Arrhenius barrier curve**, acting alongside **isobaric dilatational contraction** and **multi-channel observable asymmetry**, while **intramolecular flexibility exhibits two opposite regimes** depending on whether internal modes are purely vibrational or conformationally slow:

1. **Causal R–T Interlocking Law Across Rigid Molecular Geometries (Theorem 4):** Across six matched rigid geometries at $P = 30$ (asymmetric dimers $d/\sigma \in \{0.40, 0.50, 0.65, 0.9609\}$, linear triatomic `lin_tri`, and RATTLE-rigid triangle `tri_rigid`), center-of-mass fragility $m_{2.5}^{\mathrm{cm}}$ correlates tightly with microscopic R–T correlation:
   $$\operatorname{Corr}(\rho_{\mathrm{RT}}^*, m_{2.5}^{\mathrm{cm}}) = +0.9413, \qquad \operatorname{Corr}(r_4^{\mathrm{RT}}, m_{2.5}^{\mathrm{cm}}) = +0.9128, \qquad \operatorname{Corr}(\rho_{\mathrm{RT}}^*, E_{\mathrm{app}}^{\mathrm{cm}}/E_\infty^{\mathrm{cm}}) = +0.8634.$$
   Dialing rigid dimer bond length $d = 0.40 \to 0.50 \to 0.65 \to 0.9609$ switches R–T coupling from decoupled ($\tau_2/\tau_{\mathrm{cm}} = 0.01 \to 0.12$, $\rho_{\mathrm{RT}}^* = 0.139 \to 0.226$) to tightly locked ($\tau_2/\tau_{\mathrm{cm}} = 1.46$, $\rho_{\mathrm{RT}}^* = 0.421$, $r_4^{\mathrm{RT}} = 0.958$) and increases $m_{2.5}^{\mathrm{cm}}$ monotonically by $+64\%$ ($3.54 \to 3.75 \to 4.35 \to 5.79$).
2. **Exact Multi-Channel Coupled-Arrest Amplification (Theorem 1):** The atomic and center-of-mass barrier curves obey $Y_{\mathrm{at}}(T) = (E_{\infty,\mathrm{cm}}/E_{\infty,\mathrm{at}})Y_{\mathrm{cm}}(T) - (T/E_{\infty,\mathrm{at}})\ln(R_{\mathrm{cm/at}}(T)/R_{\mathrm{cm/at}}^{(\infty)})$ (verified to $5.6 \times 10^{-16}$). Because unhindered high-$T$ rotation gives $E_{\infty,\mathrm{at}} < E_{\infty,\mathrm{cm}} < E_{\infty,2}$ while low-$T$ steric R–T locking closes the rotational shortcut, every strongly R–T coupled molecular liquid satisfies $m^{\mathrm{at}} > m^{\mathrm{cm}} > m^{(2)}$ and on $\tau_{\mathrm{at}}$ (the observable of Simon et al., `arXiv:2506.21290`) exceeds all point-particle baselines (`sbb_tri_P30` $m_{2.5}^{\mathrm{at}} = 8.59$, `tri_rigid_P30` $8.54$, `lin_tri_P30` $8.41$ vs isobaric `poly_wca_P30` $6.37$, `ka_wca_P30` $5.29$ and isochoric `ka_lj_V120` $5.05$, `poly_wca_V104` $4.37$).
3. **Isobaric Contraction & Enhanced Molecular Density-Scaling Exponent (Theorem 2):** Isobaric contraction amplifies barrier steepness by $(1 + \gamma_{\mathrm{dyn}}\alpha_P T_o)^2$, matching observations to $3\text{–}6\%$ (`sbb_tri`: $\gamma_{\mathrm{dyn}} = 6.57$ on $\tau_{\mathrm{at}}$ [$5.62$ on $\tau_{\mathrm{cm}}$], $2.27\times$ observed vs $2.41\times$ predicted; `poly_wca`: $\gamma_{\mathrm{dyn}} = 3.08$, $1.63\times$ observed vs $1.58\times$ predicted). The doubled molecular $\gamma_{\mathrm{dyn}}$ echoes the $2.7\times$ stronger dilatational coupling of molecular plastic modes reported by Ramdin & Lerner (`arXiv:2608.20049`).
4. **Dual Intramolecular Flexibility Regimes & Internal-Mode Relaxation (Theorem 3):**
   - **Vibrational bond-stretch compliance (Series A1, $k_b \in \{100, 300, 1000, \infty\}$):** Internal modes stay fast ($\tau_{\mathrm{int}}^{\mathrm{slow}}/\tau_{\mathrm{cm}} \le 0.06$); softening increases nonaffine internal deformation $f_D$ ($0.00\% \to 15.63\%$), weakens R–T locking ($\tau_2/\tau_{\mathrm{cm}}: 0.99 \to 0.47$), and monotonically *reduces* fragility ($m_{2.5}^{\mathrm{at}}: 8.54 \to 5.78$; $m_{2.5}^{\mathrm{cm}}: 4.98 \to 4.64$).
   - **Conformational hinge flexibility (Series A2, open bent triatomic $k_\theta \in \{0, 5, 15, 150\}$ at $<1\%$ matched density):** Removing the closing bond unlocks a slow bending coordinate $\theta(t)$ whose relaxation locks onto structural arrest as $k_\theta \to 0$ ($\tau_{\mathrm{int}}^{\mathrm{slow}}/\tau_{\mathrm{cm}}: 0.04 \to 0.18 \to 0.30 \to 0.91$, raw $\tau_{\mathrm{int}}^{\mathrm{raw}}$ slowing $1460\times$ at $k_\theta = 0$). Cooperative conformational arrest counteracts elastic compliance, peaking fragility at $k_\theta = 15$ ($m_{2.5}^{\mathrm{cm}} = 5.67, m_{2.5}^{\mathrm{at}} = 8.63$) and keeping $Y_{\mathrm{at}}(1.5) = 1.737$ elevated above `tri_rigid` ($1.531$) at $k_\theta = 0$.

## Files

- `proof.md`: Complete analytical derivations (Theorems 1–4), matched model specifications, master tables across all 20 models, equilibration/finite-size/robustness audits, and verified references.
- `molglass_sim.cpp`: Unified C++17 molecular & point-particle MD engine with exact molecular virial barostat, Nosé–Hoover NVT/NVE physical dynamics, RATTLE holonomic constraints, generalized bisector-flip & swap MC equilibration, multi-channel correlation & 4-point susceptibility analysis, and FIRE inherent-structure moduli + Kabsch nonaffine decomposition.
- `data/all_simulations.csv`: Archival dataset of all 243 equilibrated MD trajectories across all 20 matched models.
- `verify_all.py`: Standalone zero-dependency verification suite (Python 3 stdlib + C++17 compiler) running live NVE/virial checks, live physical-MD spot replays, full 243-trajectory audits, and quantitative verification of Theorems 1–4.
- `verification_output.txt`: Exact captured output of `python3 verify_all.py` (7/7 suites passed).
- `log.md`: Research, debugging, and verification log.
- `trace/session_trajectory_redacted.jsonl`: Full redacted AI session trajectory.
- `SHA256SUMS`: SHA-256 checksums for all committed files.

## Quick Verification

```bash
python3 verify_all.py
```
Requires Python 3 (standard library only) and a C++17 compiler (`g++` or `clang++`).
