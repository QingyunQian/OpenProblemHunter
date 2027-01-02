# PC-5054 · Joint experimental bounds on colored or dissipative gravitational collapse dynamics

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-005054/)

**Full solution.** Working strictly in the normalization of Figurato et al. (`arXiv:2406.18494`, $\Delta E = 4\pi G \iint \delta\mu(\mathbf{r})\delta\mu(\mathbf{r}')/|\mathbf{r}-\mathbf{r}'|\,d^3r\,d^3r' = 8\pi\,\Delta E_{\text{Diósi}}$), we compute all four experimental channels (keV–MeV spontaneous radiation with atomic correlations, cold-copper bulk heating, force noise and damping of seven mechanical resonators, and macromolecular/atomic interferometry) jointly with the 246 μm single-layer square graphene plate 10 ms localization benchmark ($R_0^{\max} = 1.292\times 10^{-4}\text{ m}$, $\tau_{\text{plat}} = 2.678\text{ ms}$) for colored DP, linear-friction dissipative DP, and collisional Bahrami–Smirne–Bassi (BSB) dissipative DP.

## Summary of Verdicts and Allowed Regions

| Extension | Non-empty? | Below $1.318\times 10^{-9}\text{ m}$? | Reaches Penrose $5\times 10^{-12}\text{ m}$? | Key Boundary Summary |
| :--- | :---: | :---: | :---: | :--- |
| **Colored DP** (exponential $t_c$) | **YES** | **YES** (to $1.55\times 10^{-13}\text{ m}$) | **YES** (11.0 decades in $t_c$) | $R_0 \in [1.55\times 10^{-13},\; 1.292\times 10^{-4}]\text{ m}$; at $R_0 = 5\text{ pm}$, $t_c \in [1.54\times 10^{-13},\; 1.52\times 10^{-2}]\text{ s}$ (bounded below by Cu heating, above by graphene 10 ms; LPF vertical wall unsuppressed) |
| **Linear-friction dDP** | **YES** | **NO** ($\forall\,T_\beta > 0$) | **NO** | $R_0 \in (1.318\times 10^{-9},\; 1.292\times 10^{-4}]\text{ m}$; exact Lindblad radiation multiplier satisfies $\inf_{T_\beta>0} M_{\text{rad}}^{\text{LF}} \ge 0.999995$ at $1.318\text{ nm}$ ($T_{\text{Xe}}=165\text{ K}$) and diverges as $T_\beta^{-2}$ at low $T_\beta$ |
| **Collisional BSB dDP — Radial** (`1408.6460` Eq. 30) | **YES** | **NO** | **NO** | High-$T$ weak-dissipation branch ($R_0 > 1.318\text{ nm}$) only; sub-1.32 nm ruled out by $1/R_0'$ nuclear/proton Fermi radiation ($\ge 69\times$ XENONnT in `rad_ma`, $\ge 164\times$ Gran Sasso + $\ge 1.9\times 10^5$ MeV flips/t/yr in `rad_m0`) |
| **Collisional BSB dDP — Isotropic** (`1808.01143`, `2401.04665` Table I), **bath rest frame ($v_{\text{CM}}=0$)** | **YES** | **YES** ($\chi\gg 1$ strip) | **YES** (re-smeared to $R_0' \in [26\text{ nm},\; 129\,\mu\text{m}]$) | Exact $\chi\gg 1$ scaling invariance in $R_0' = R_0(1+\chi)$; at $R_0 = 5\text{ pm}$, $T \in [9.38\times 10^{-5},\; 0.467]\text{ K}$ (`iso_m0` canon), $[9.38\times 10^{-5},\; 3.50\times 10^{-3}]\text{ K}$ (min-QED), $[7.81\times 10^{-6},\; 1.85\times 10^{-3}]\text{ K}$ (`iso_ma`) |
| **Collisional BSB dDP — Isotropic**, **CMB rest frame ($v_{\text{CMB}}=370\text{ km/s}$)** | **YES** | **NO** | **NO** | Moving-frame Gaussian factor $\exp[-(2 m_0 v R_0'/\hbar)^2] = 0$ ($U_{\text{CM}} \ge 3.0\times 10^5$) completely closes the $\chi\gg 1$ strip, leaving only $R_0 > 1.318\text{ nm}$ |

[Full Proof](proof.md) · [Verification Script](verify_all.py) · [Verification Output](verification_output.txt) · [Research Log](log.md) · [Redacted Trajectory](trace/session_trajectory_redacted.jsonl)

## Reproduction

```bash
python3 -B verify_all.py
```

Requires Python 3 with `numpy` and `scipy`. All assertions verify dimensional and limiting identities ($t_c\to 0$, $T\to\infty$), 3D quadrature cross-checks ($<10^{-13}$ for LF-dDP, $<1.5\times 10^{-5}$ for BSB-iso), all experimental baselines, and all parameter-space boundaries, terminating with `ALL CHECKS PASSED`. See [verification_output.txt](verification_output.txt).

Text and data CC BY 4.0. Code Apache-2.0.
