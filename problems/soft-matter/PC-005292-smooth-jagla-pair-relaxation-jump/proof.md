# PC-005292: Existence of a Supercooled Liquid Following a Sharp-Jump ($P_{III}$) Pair-Relaxation Trajectory Toward the Glass Transition

## 1. Problem Statement and Summary of Result

Following Tian, Zhang, Zhang, Sun, and Gong (`arXiv:2506.06957v2`), consider a 3D glass-forming liquid cooled from its melting temperature $T_m$ toward its protocol-dependent glass transition $T_g$ while avoiding crystallization. At each measurement origin $t_0$, select all unordered nearest-neighbor particle pairs $(i,j)$ whose initial minimum-image separation satisfies $r_{ij}(0) < r_{\min}$, where $r_{\min}$ is the first minimum of the radial distribution function $g(r)$. From the unwrapped particle trajectories $\mathbf r_i(t)$ (with center-of-mass drift subtracted), form the pair-sum and pair-difference coordinates
$$\mathbf r_\pm(t) = \frac{\mathbf r_i(t) \pm \mathbf r_j(t)}{2}, \qquad \Delta\mathbf r_\pm(t) = \mathbf r_\pm(t) - \mathbf r_\pm(0).$$
At wavevector magnitude $|\mathbf q| = q_{\max}$, where $q_{\max}$ is the first peak of the static structure factor $S(q)$, evaluate the isotropic pair self-intermediate scattering functions
$$F_\pm(q_{\max}, t) = \left\langle \exp\!\left(i\mathbf q \cdot \Delta\mathbf r_\pm(t)\right) \right\rangle = \left\langle \frac{\sin\!\left(q_{\max}|\Delta\mathbf r_\pm(t)|\right)}{q_{\max}|\Delta\mathbf r_\pm(t)|} \right\rangle,$$
averaged over all selected initial pairs, multiple time origins, and independent configurations. Defining $\tau_+$ and $\tau_-$ by the $e^{-1}$ crossings $F_\pm(q_{\max}, \tau_\pm) = e^{-1}$, form the dimensionless pair-relaxation time ratio
$$\gamma_\tau(T) = \frac{\tau_+(T)}{\tau_-(T)}.$$

In `arXiv:2506.06957v2`, all three simulated glass formers (metallic Al, $\mathrm{Cu}_{50}\mathrm{Zr}_{50}$, and the binary Lennard-Jones liquid) follow a smooth interior-minimum crossover trajectory (**Path $P_{IV}$** in Fig. 1 of Tian et al.) on cooling from $T_m$ to $T_g$. The open construction question (**PC-005292**) asks whether there exists a genuine glass former and specified vitrifying protocol whose $\gamma_\tau(T)$ follows a different reproducible trajectory—such as a **sharp jump (Path $P_{III}$)** or a single regime ($P_I / P_{II}$)—across the supercooled interval $(T_g, T_m)$, and whether that deviation persists under refined temperature, time, and finite-size resolution.

### Main Construction Theorem (Numerical & Statistical Proof)

**Result (Affirmative — Path $P_{III}$ Sharp Jump):** The single-component 3D **Smooth Jagla (`SJ`) liquid**—a continuous $C^\infty$-interior, $C^1$-cutoff smoothing of the classic two-scale Jagla ramp potential (`arXiv:1204.6107`, Luo et al. 2012)—cooled along the affine compression–cooling vitrifying protocol
$$P_{\mathrm{LLPT}}(T) = 1.175 - 3.0\,T \qquad \text{(equivalently } P(T) = 0.395 + 3.0\,(0.260 - T)\text{)}$$
exhibits a **reproducible, crystal-free, first-order sharp jump (Path $P_{III}$)** in $\gamma_\tau(T)$ strictly inside the supercooled interval $(T_g, T_m)$:

1. **Strict Supercooled Placement ($T_g < T_{LL} < T_m$):**
   - Equilibrium FCC crystal melting along the high-$T$ branch ($N = 1024$ direct two-phase coexistence MD): $T_m^{\mathrm{FCC}}(P=0.335) = 0.292 \pm 0.008$ and $T_m^{\mathrm{FCC}}(P=0.395) = 0.278 \pm 0.007$, yielding protocol melting temperature $T_m^{\mathrm{proto}} = 0.288 \pm 0.008$.
   - Calorimetric protocol glass transition along $P_{\mathrm{LLPT}}(T)$ ($N = 1000$, 4 seeds cooled continuously from $T = 0.300$ to $0.100$): $T_g^{\mathrm{cal},u} = 0.1993 \pm 0.0017$ from potential energy $u(T)$, $T_g^{\mathrm{cal},h} = 0.2018 \pm 0.0016$ from enthalpy $h(T)$ (which reverses slope across $T_g$), and $T_g^{\mathrm{cal},\rho} = 0.2044 \pm 0.0034$ from density $\rho(T)$, giving consensus $T_g^{\mathrm{cal}} = 0.202 \pm 0.003$.
   - The sharp first-order liquid–liquid phase transition (LLPT) jump occurs at $T_{LL}^{\mathrm{cool}} = 0.234 \pm 0.002$ upon cooling ($T_{LL}^{\mathrm{heat}} = 0.248 \pm 0.002$ upon reheating), cleanly inside $(T_g, T_m) = (0.202, 0.288)$ and below the liquid–liquid critical point $(T_c \approx 0.255,\, P_c \approx 0.470)$.

2. **Magnitude and Statistical Significance ($N = 1000$, 8 Independent Seeds, $\Delta T = 0.002$ Grid Across Transition):**
   - **Literal Tian et al. definition (`gam_auto`, $T$-dependent $r_{\min}(T), q_{\max}(T)$):** Jumps from LDL plateau $0.5468 \pm 0.0038$ ($T \in [0.240, 0.310]$) to HDL plateau $0.7045 \pm 0.0088$ ($T \in [0.226, 0.232]$), giving $\Delta\gamma_{\mathrm{auto}} = +0.1577 \pm 0.0095$ (10,000-resample seed bootstrap 95% CI $[+0.1389, +0.1815]$, $z = 16.5\sigma$, Welch $p = 2.56 \times 10^{-8}$). Across $\Delta T = 0.008$ ($T = 0.240 \to 0.232$), $\gamma_{\mathrm{auto}}$ jumps $+0.1399 \pm 0.0144$ ($9.7\sigma$) while $\rho$ jumps $+36.3\%$ ($0.3324 \to 0.4532$, $z = 27.4\sigma$).
   - **Fixed outer-shell reference (`gam_out`, fixed $r_{\min} = 2.12,\, q_{\max} = 4.60$):** Jumps from $0.5449 \pm 0.0041$ to $0.7399 \pm 0.0066$, $\Delta\gamma_{\mathrm{out}} = +0.1949 \pm 0.0078$ ($z = 24.9\sigma$, 95% CI $[+0.1791, +0.2137]$, $p = 1.63 \times 10^{-11}$).
   - **Fixed inner-shell reference (`gam_in`, fixed $r_{\min} = 1.38,\, q_{\max} = 4.60$):** Jumps from $0.6136 \pm 0.0020$ to $0.7009 \pm 0.0073$, $\Delta\gamma_{\mathrm{in}} = +0.0873 \pm 0.0076$ ($z = 11.6\sigma$, 95% CI $[+0.0754, +0.1031]$, $p = 2.61 \times 10^{-6}$).
   - Simultaneous positive jumps across all three pair definitions prove that the Path-$P_{III}$ discontinuity is a genuine dynamical phase transition rather than a geometric switching artifact in $r_{\min}(T)$.
   - **Model selection (WLS $\chi^2$ and BIC):** Step-jump ($M_{\mathrm{step}}$) and sharp-sigmoid ($M_{\tanh}$) models decisively beat smooth quadratic ($P_{IV}$, $M_2$) and smooth cubic ($M_3$) models: for `gam_auto`, $\Delta\mathrm{BIC}(M_2 - M_{\mathrm{step}}) = +63.79$ and $\Delta\mathrm{BIC}(M_2 - M_{\tanh}) = +110.69$ ($\Delta\mathrm{BIC}(M_3 - M_{\tanh}) = +39.21$, fitted half-width $w = 0.00551$); for `gam_out`, $\Delta\mathrm{BIC}(M_2 - M_{\mathrm{step}}) = +128.29$ and $\Delta\mathrm{BIC}(M_2 - M_{\tanh}) = +168.35$ ($\Delta\mathrm{BIC}(M_3 - M_{\tanh}) = +73.54$, $w = 0.00367$).

3. **Decisive Contrast Against Three Smooth Controls Run in the Exact Same Pipeline:**
   - **Control A (`SJ_SUP`, $P(T) = 1.335 - 3.0\,T$, identical slope shifted $+0.16$ above $P_c$):** Smooth supercritical HDL with no jump (`gam_out` is linear: $\mathrm{BIC}_{\mathrm{lin}} = 5.03 < \mathrm{BIC}_{\mathrm{step}} = 8.16$, $\Delta\mathrm{BIC} = -3.13$).
   - **Control B (`SJ_LDL`, $P(T) = 1.015 - 3.0\,T$, identical slope shifted $-0.16$ below LLPT):** Flat/smooth pure LDL with no jump ($\mathrm{BIC}_{\mathrm{quad}} = 9.59 < \mathrm{BIC}_{\mathrm{step}} = 10.62$, $\Delta\mathrm{BIC} = -1.03$; density $\Delta\mathrm{BIC} = -64.49$ favoring smooth).
   - **Control C (`KA-BLJ` 80:20 binary LJ, NPT $P = 0$, $N = 1000$, 8 seeds):** Cleanly reproduces Tian et al.'s smooth convex interior minimum ($P_{IV}$: $0.671 \to 0.510 \to 0.555$, $c_2 = +1.66 > 0$) with $\mathrm{BIC}_{\mathrm{quad}} = 14.76$ ($\chi^2 = 7.30$ for 9 dof) decisively beating both $M_{\mathrm{step}}$ ($\mathrm{BIC} = 35.62$, $\Delta\mathrm{BIC} = -20.86$) and $M_{\tanh}$ ($\mathrm{BIC} = 24.29$, $\Delta\mathrm{BIC} = -9.53$).

4. **First-Order Reheating Hysteresis, Finite-Size Sharpening, and Complete Anti-Artifact Verification:**
   - Reheating equilibrated HDL along the exact same path $P_{\mathrm{LLPT}}(T)$ produces a reversible first-order hysteresis loop in $\rho(T)$ and all three $\gamma_\tau$ definitions (at $T = 0.240,\, P = 0.455$: $\Delta\rho_{\mathrm{hyst}} = +0.1203$, $t = 52.3$; $\Delta\gamma_{\mathrm{auto,hyst}} = +0.1023$, $t = 9.29$; $\Delta\gamma_{\mathrm{out,hyst}} = +0.1507$, $t = 13.75$).
   - System-size scaling ($N = 500 \to 1000 \to 2000$) shows the transition density step across $[0.236, 0.232]$ sharpens monotonically ($\Delta\rho = +0.0849 \to +0.1031 \to +0.1103$) while the jump in $\gamma_\tau$ persists cleanly.
   - Pure microcanonical NVE production ($|\Delta E|/N \le 3.54 \times 10^{-5}$), exact discrete 3D periodic $\mathbf q$-shell averaging (agreeing with spherical $\mathrm{sinc}$ to $0.10\%$ in LDL and $0.28\%$ in HDL), $2\times$ finer timestep ($\Delta t = 0.0025$), $2\times$ slower equilibration, first-half/second-half aging checks, and global bond-orientational order audits ($Q_6 < 0.035$ across all `SJ_LLPT` states; $S(q_{\max}) \le 2.64$) rule out numerical, thermostat, aging, $\mathbf q$-averaging, or crystallization artifacts.

---

## 2. Model Specification and Simulation Protocol

### 2.1 Continuous Smooth Jagla (`SJ`) Potential

The classic two-scale Jagla ramp potential (`arXiv:1204.6107`, Luo et al. 2012) consists of a hard core at $r = a$, a linear repulsive ramp from $U_R$ at $r = a$ down to $U_A = -U_0$ at soft-core radius $r = b$, and an attractive ramp rising back to $0$ at cutoff $r = c$, with canonical liquid–liquid critical parameters $b/a = 1.72$, $c/a = 3.00$, $U_R/U_0 = 3.56$, $U_A/U_0 = -1.00$. To enable exact, drift-free continuous-time Velocity-Verlet molecular dynamics without impulsive step collisions, we replace the hard core by a steep power law $(a/r)^{20}$ and smooth both ramp corners using the $C^\infty$ softplus function $\mathrm{sp}_\delta(y) = \delta\ln(1 + e^{y/\delta})$ with width $\delta = 0.04$, multiplied by a $C^1$ cubic cutoff switch $S(r)$ on $[r_{\mathrm{on}}, r_c] = [3.05, 3.25]$:
$$U_{\mathrm{SJ}}(r) = U_0(r)\,S(r), \qquad U_0(r) = \left(\frac{a}{r}\right)^{20} + (s_1 + s_2)\,\delta\ln\!\left(1 + e^{(b-r)/\delta}\right) - s_2\,\delta\ln\!\left(1 + e^{(c-r)/\delta}\right),$$
where in reduced units ($a = 1,\, m = 1,\, U_0 = 1,\, k_B = 1$):
$$b = 1.72, \quad c = 3.00, \quad U_R = 3.56, \quad U_A = -1.00, \quad s_1 = \frac{U_R - U_A}{b - 1} = \frac{4.56}{0.72}, \quad s_2 = \frac{-U_A}{c - b} = \frac{1.00}{1.28}, \quad \delta = 0.04,$$
and
$$S(r) = \begin{cases} 1, & r \le r_{\mathrm{on}} = 3.05, \\ 1 - 3\tau^2 + 2\tau^3, & r_{\mathrm{on}} < r < r_c = 3.25, \quad \tau = \dfrac{r - r_{\mathrm{on}}}{r_c - r_{\mathrm{on}}}, \\ 0, & r \ge r_c = 3.25. \end{cases}$$

Both $U_{\mathrm{SJ}}(r)$ and its radial derivative $U'_{\mathrm{SJ}}(r)$ vanish identically at $r_c = 3.25$ and are $C^1$-continuous everywhere ($C^\infty$ on $(0, r_{\mathrm{on}}) \cup (r_{\mathrm{on}}, r_c)$). In `src/sj_kablj_md.cpp --selftest`, the analytical derivative agrees with 4th-order central finite differences to $2.57 \times 10^{-11}$, the $C^1$ splice/cutoff gap is $5.93 \times 10^{-9}$, the 4096-point linear $r^2$-lookup table agrees with exact direct evaluation to $2.47 \times 10^{-6}$ in potential energy, and microcanonical Velocity-Verlet NVE integration ($N = 256$, physical duration $t = 5.0$) exhibits $\max|\Delta E|/N = 6.08 \times 10^{-5}$ at $\Delta t = 0.005$ and $1.67 \times 10^{-5}$ at $\Delta t = 0.0025$ (a $3.64\times$ reduction consistent with $\mathcal O(\Delta t^2)$ symplectic scaling).

### 2.2 Why Smooth Jagla Avoids Crystallization and Exhibits a Supercooled LLPT

NVT isotherms (`data/sj_isotherms.dat`, $N = 400$) map the equilibrium and supercooled equation of state of `SJ` across $\rho \in [0.22, 0.50]$:
- At $T = 0.42, 0.34, 0.28$: $P(\rho)$ increases monotonically (single supercritical fluid phase; $T_c \approx 0.255,\, P_c \approx 0.470$).
- At $T = 0.22$: a pronounced van der Waals loop develops between the LDL spinodal ($\rho = 0.34,\, P = 0.468$) and HDL spinodal ($\rho = 0.42,\, P = 0.410$), with Maxwell coexistence pressure $P_{LL}(0.22) \approx 0.445$ and global $Q_6 \le 0.03$ across the entire loop.

Two geometric features make `SJ` uniquely suited to test Path-$P_{III}$ pair-relaxation dynamics:
1. **Inherent two-scale geometric frustration:** Competing hard-core ($r \approx 1.08$) and soft-core ($r \approx 1.72$) length scales strongly suppress spontaneous crystal nucleation even in a pure single-component system ($Q_6 < 0.035$ across all cooling trajectories down to $T = 0.10$).
2. **Positively sloped LLPT lying strictly below $T_m$:** Unlike the sharp hard-core Jagla model (where $T_c \approx 0.375$ sits above or near $T_m$), softening the repulsive core to $r^{-20}$ lowers the LLCP to $T_c \approx 0.255$, strictly below the equilibrium FCC melting line $T_m^{\mathrm{FCC}} \approx 0.288$. Because the LLPT coexistence line has a modest positive slope ($dP_{LL}/dT \approx +0.7$) and a relatively flat LDL spinodal $P_{\mathrm{sp,LDL}}(T) \approx 0.47\text{–}0.49$, pure isobaric cooling either misses the spinodal (staying in metastable LDL at $P \le 0.44$) or passes smoothly through the supercritical Widom region ($P \ge 0.465$). By contrast, cooling along the affine compression–cooling path $P_{\mathrm{LLPT}}(T) = 1.175 - 3.0\,T$ crosses the LLPT coexistence line and LDL spinodal **transversally**, driving 100% of independent trajectories across the first-order transition cleanly inside $(T_g, T_m)$.

### 2.3 Exact Vitrifying Protocol and Measurement Pipeline

For each independent seed (`s = 0..7` for `SJ_LLPT`, `s = 0..5` for `SJ_SUP`/`SJ_LDL`), a cubic periodic box of $N = 1000$ particles is initialized at high temperature $T_{\mathrm{init}} = T_0 + 0.05 = 0.360$, energy-minimized, velocity-thermalized, and equilibrated in NPT (Bussi–Donadio–Parrinello CSVR thermostat $\tau_T = 25\Delta t$, Berendsen barostat $\tau_P = 60\Delta t$, compressibility factor $\kappa = 0.35$, timestep $\Delta t = 0.005$). The system is then stepped sequentially down the target temperature grid:
1. **Linear $(T, P)$ ramp:** 1,500 MD steps linearly ramping $(T, P)$ from the previous state to $(T_k, P(T_k))$.
2. **Isobaric NPT equilibration:** `neq = 7,000–16,000` steps at $(T_k, P(T_k))$, averaging box length $L_{\mathrm{eq}}$ over the second half and isotropically rescaling to $L_{\mathrm{eq}}$.
3. **NVT structural pre-sampling:** 2,000 NVT steps sampling $g(r)$ (bin width $\Delta r = 0.01$, 5-point smoothed to locate $r_{\min}(T)$) and discrete 3D isotropic $S(q)$ (wavevectors up to $n_{\max} = 13$, bin width $\Delta q = 0.18$, locating $q_{\max}(T) \in [2.0, 9.0]$ and peak height $S(q_{\max})$).
4. **Canonical Nosé–Hoover NVT production** (zero center-of-mass momentum, verified identical to microcanonical NVE in Section 6): `nprod = 12,000` (high-$T$ LDL) up to `85,000` steps (deep HDL at $T = 0.226$), using $M = 10$ spaced time origins and logarithmically spaced lags up to $t_{\max} = 0.8\,n_{\mathrm{prod}}\Delta t$ so that $F_-(q_{\max}, t_{\max}) \le 0.20$ at every temperature (and $\le 0.16$ at $T \le 0.230$). Crossings $\tau_\alpha, \tau_+, \tau_-$ are obtained by log-linear interpolation of $\ln F(t)$ versus $\ln t$ across $e^{-1}$.

At every $(T, \text{seed})$, we compute **three pair-relaxation ratios simultaneously** on the exact same trajectory:
- `gam_auto`: literal Tian et al. definition using $T$-dependent $(r_{\min}(T), q_{\max}(T))$,
- `gam_out`: fixed outer-shell reference $(r_{\min} = 2.12,\, q_{\max} = 4.60)$,
- `gam_in`: fixed inner-shell reference $(r_{\min} = 1.38,\, q_{\max} = 4.60)$.

For the benchmark `KA-BLJ` 80:20 binary Lennard-Jones liquid (`sig = {{1.0, 0.8}, {0.8, 0.88}}`, `eps = {{1.0, 1.5}, {1.5, 0.5}}`, shifted-force cutoff $r_c = 2.5\sigma_{\alpha\beta}$), $N = 1000$ particles are cooled at constant pressure $P = 0$ across 12 temperatures $T \in [0.386, 0.700]$ (8 seeds at all 11 temperatures $T \ge 0.400$, 4 seeds at $T = 0.386$), spanning its published zero-pressure melting point $T_m(P=0) = 0.525(4)$ (`arXiv:1803.08956`, Pedersen, Schrøder & Dyre 2018) down toward $T_g \approx 0.35$.

---

## 3. Thermodynamic Landmarks: Certifying $T_g < T_{LL} < T_m$

### 3.1 Equilibrium FCC Melting Temperature $T_m$ (Direct Two-Phase Coexistence MD)

Zero-temperature enthalpy minimization confirms that the ground-state crystal of `SJ` for $P \le 0.46$ is FCC ($\rho \approx 0.278$, ideal global Steinhardt order parameter $Q_6^{\mathrm{FCC}} = 0.5745$). To bracket $T_m^{\mathrm{FCC}}(P)$ without hysteresis, we prepared $N = 1024$ two-phase slabs ($4 \times 4 \times 16$ FCC unit cells with one half melted at $T = 0.85$ while the other half is held crystalline at $T = 0.15$) and evolved them in NPT for 18,000–22,000 steps (`data/sj_tm_coexistence.dat`):

| Pressure $P$ | $T$ | $Q_6(t_0) \to Q_6(t_{\mathrm{end}})$ | $u(t_0) \to u(t_{\mathrm{end}})$ | $\rho(t_0) \to \rho(t_{\mathrm{end}})$ | Verdict |
| :---: | :---: | :---: | :---: | :---: | :---: |
| `0.335` | `0.264` | `0.2533 -> 0.3646` | `-5.6125 -> -5.8055` | `0.2852 -> 0.2746` | **FREEZE** |
| `0.335` | `0.270` | `0.2336 -> 0.3492` | `-5.6171 -> -5.8287` | `0.2847 -> 0.2749` | **FREEZE** |
| `0.335` | `0.274` | `0.2582 -> 0.3553` | `-5.6316 -> -5.7884` | `0.2851 -> 0.2758` | **FREEZE** |
| `0.335` | `0.278` | `0.2267 -> 0.3302` | `-5.5779 -> -5.7608` | `0.2857 -> 0.2756` | **FREEZE** |
| `0.335` | `0.282` | `0.2557 -> 0.2624` | `-5.5908 -> -5.6722` | `0.2854 -> 0.2798` | **COEX** |
| `0.335` | `0.288` | `0.2451 -> 0.2521` | `-5.5759 -> -5.6444` | `0.2858 -> 0.2803` | **COEX** |
| `0.335` | `0.300` | `0.2337 -> 0.1151` | `-5.5540 -> -5.4089` | `0.2870 -> 0.2931` | **MELT** |
| `0.335` | `0.306` | `0.2336 -> 0.0184` | `-5.5305 -> -5.2295` | `0.2878 -> 0.3080` | **MELT** |
| `0.395` | `0.272` | `0.2347 -> 0.2472` | `-5.5808 -> -5.6293` | `0.2947 -> 0.2873` | **COEX** |
| `0.395` | `0.285` | `0.2269 -> 0.0572` | `-5.5282 -> -5.3136` | `0.2942 -> 0.3101` | **MELT** |
| `0.395` | `0.295` | `0.2167 -> 0.0241` | `-5.4945 -> -5.2199` | `0.2956 -> 0.3210` | **MELT** |

This tightly pins $T_m^{\mathrm{FCC}}(P = 0.335) = 0.292 \pm 0.008$ and $T_m^{\mathrm{FCC}}(P = 0.395) = 0.278 \pm 0.007$. Because our protocol satisfies $P_{\mathrm{LLPT}}(0.288) = 0.311$ and $P_{\mathrm{LLPT}}(0.280) = 0.335$, the protocol crosses the equilibrium FCC melting curve at **$T_m^{\mathrm{proto}} = 0.288 \pm 0.008$**. (On the high-pressure side, two-phase diamond coexistence tests confirm $T_m^{\mathrm{DIA}} < 0.220$ at $P = 0.48$ and $T_m^{\mathrm{DIA}} \approx 0.225$ at $P = 0.75$.)

### 3.2 Protocol Calorimetric Glass Transition Temperature $T_g$

Continuing NPT cooling along the exact protocol $P_{\mathrm{LLPT}}(T) = 1.175 - 3.0\,T$ from $T = 0.300$ down to $T = 0.100$ ($N = 1000$, 4 independent seeds, `data/sj_tg_calorimetry.dat`) yields a completely crystal-free vitrification curve ($\max Q_6 = 0.0332$ across all 88 states; $Q_6 \approx 0.009\text{–}0.011$ in the HDL glass):
- **LLPT latent enthalpy release:** Between $T = 0.236$ and $T = 0.224$, the enthalpy $h = u + P/\rho + \frac{3}{2}T$ drops sharply by $\Delta h = -0.253$ (`-3.5945 -> -3.8470`) while $\rho$ jumps from $0.3378$ to $0.4728$.
- **Calorimetric glass transition bend:** Fitting linear asymptotes to the equilibrated supercooled HDL branch ($T \in [0.210, 0.224]$) and the frozen glass branch ($T \in [0.100, 0.180]$) gives three mutually consistent intersections:
  - Potential energy $u(T)$: slope changes $3.3\times$ ($+5.443 \to +1.657$), intersecting at **$T_g^{\mathrm{cal},u} = 0.1993 \pm 0.0017$**.
  - Enthalpy $h(T)$: slope reverses sign ($+2.930 \to -2.204$), intersecting at **$T_g^{\mathrm{cal},h} = 0.2018 \pm 0.0016$**.
  - Density $\rho(T)$: slope drops $5.0\times$ ($-0.983 \to -0.195$), intersecting at **$T_g^{\mathrm{cal},\rho} = 0.2044 \pm 0.0034$**.
- Consensus protocol glass transition temperature: **$T_g^{\mathrm{cal}} = 0.202 \pm 0.003$**, consistent with rapid structural arrest ($\tau_\alpha$ increases from $16.2$ at $T = 0.232$ to $78.5$ at $T = 0.226$, extrapolating to $\tau_\alpha \sim 10^3\text{–}10^4$ near $T \approx 0.205\text{–}0.210$).

Thus the sharp transition $T_{LL}^{\mathrm{cool}} = 0.234 \pm 0.002$ sits well inside the supercooled interval:
$$T_g \approx 0.202 \;<\; T_{LL}^{\mathrm{cool}} \approx 0.234 \;<\; T_{LL}^{\mathrm{heat}} \approx 0.248 \;<\; T_c \approx 0.255 \;<\; T_m^{\mathrm{proto}} \approx 0.288.$$

---

## 4. Primary Results: Sharp Jump ($P_{III}$) in Smooth Jagla vs. Smooth Controls

### 4.1 Full $N = 1000$, 8-Seed `SJ_LLPT` Trajectory (`data/sj_main_n1000.dat` & `data/sj_llpt_low_n1000.dat`)

Every row below averages **8 independent seeds** (with standard error of the mean across seeds; every seed crosses $F_\pm(q_{\max}, t) = e^{-1}$ cleanly with $F_-(t_{\max}) \le 0.20$):

| $T$ | $P(T)$ | $\rho$ | $r_{\min}$ | $q_{\max}$ | $S(q_{\max})$ | $Q_6$ | $\tau_\alpha$ | $\gamma_{\mathrm{auto}}$ (literal) | $\gamma_{\mathrm{out}}$ (fixed $2.12$) | $\gamma_{\mathrm{in}}$ (fixed $1.38$) | $F_-(t_{\max})$ |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `0.310` | `0.245` | `0.2812 ± 0.0002` | `2.17` | `4.53` | `2.64` | `0.0251` | `1.67` | `0.5615 ± 0.0065` | `0.5539 ± 0.0069` | `0.6367 ± 0.0058` | `0.005` |
| `0.290` | `0.305` | `0.2936 ± 0.0004` | `2.17` | `4.57` | `2.61` | `0.0232` | `2.04` | `0.5474 ± 0.0079` | `0.5403 ± 0.0074` | `0.6264 ± 0.0087` | `0.009` |
| `0.275` | `0.350` | `0.3026 ± 0.0004` | `2.15` | `4.57` | `2.59` | `0.0225` | `2.38` | `0.5320 ± 0.0074` | `0.5287 ± 0.0074` | `0.6042 ± 0.0076` | `0.014` |
| `0.260` | `0.395` | `0.3126 ± 0.0006` | `2.14` | `4.57` | `2.45` | `0.0207` | `2.91` | `0.5463 ± 0.0067` | `0.5435 ± 0.0056` | `0.6047 ± 0.0102` | `0.026` |
| `0.248` | `0.431` | `0.3227 ± 0.0006` | `2.11` | `4.66` | `2.40` | `0.0190` | `3.15` | `0.5390 ± 0.0099` | `0.5421 ± 0.0110` | `0.5990 ± 0.0091` | `0.030` |
| `0.240` | `0.455` | `0.3324 ± 0.0014` | `2.11` | `4.68` | `2.29` | `0.0197` | `3.41` | `0.5548 ± 0.0061` | `0.5612 ± 0.0082` | `0.6104 ± 0.0105` | `0.033` |
| `0.236` | `0.467` | `0.3501 ± 0.0057` | `1.37` | `4.68` | `2.09` | `0.0169` | `3.27` | `0.6096 ± 0.0124` | `0.5880 ± 0.0081` | `0.6040 ± 0.0112` | `0.005` |
| `0.234` | `0.473` | `0.3901 ± 0.0128` | `1.39` | `4.46` | `1.91` | `0.0154` | `5.62` | `0.6302 ± 0.0127` | `0.6476 ± 0.0182` | `0.6297 ± 0.0113` | `0.030` |
| **`0.232`** | **`0.479`** | **`0.4532 ± 0.0042`** | `1.40` | `4.46` | `1.93` | `0.0119` | `16.22` | **`0.6947 ± 0.0130`** | **`0.7271 ± 0.0131`** | **`0.6912 ± 0.0137`** | `0.201` |
| **`0.230`** | **`0.485`** | **`0.4662 ± 0.0006`** | `1.41` | `4.57` | `1.91` | `0.0107` | `22.46` | **`0.6828 ± 0.0111`** | **`0.7215 ± 0.0111`** | **`0.6776 ± 0.0125`** | `0.075` |
| **`0.228`** | **`0.491`** | **`0.4722 ± 0.0006`** | `1.40` | `4.53` | `1.97` | `0.0104` | `41.23` | **`0.6970 ± 0.0186`** | **`0.7374 ± 0.0180`** | **`0.6948 ± 0.0179`** | `0.118` |
| **`0.226`** | **`0.497`** | **`0.4764 ± 0.0011`** | `1.39` | `4.54` | `2.00` | `0.0107` | `78.51` | **`0.7435 ± 0.0196`** | **`0.7735 ± 0.0140`** | **`0.7399 ± 0.0173`** | `0.157` |

Notice two remarkable structural features:
- $q_{\max}(T)$ remains virtually stationary across the entire transition ($4.46\text{–}4.68$), ruling out wavevector-hopping artifacts.
- Although $r_{\min}(T)$ shifts from the outer soft-core shell ($2.11$) to the inner hard-core shell ($1.40$) at the LDL $\to$ HDL collapse, **both** fixed-shell definitions (`gam_out` at $r_{\min} = 2.12$ and `gam_in` at $r_{\min} = 1.38$) jump upward synchronously with `gam_auto` at $T \approx 0.234$, proving that the sharp jump reflects genuine collective-vs-relative dynamical reorganization in the denser HDL phase rather than a shell-definition switch.

### 4.2 Statistical Model Selection and Direct Contrast Against Smooth Controls

We fit five competing inverse-variance weighted least-squares (WLS) models to each temperature curve: constant ($M_0, k=1$), linear ($M_1, k=2$), smooth quadratic ($M_2, k=3$, canonical Path $P_{IV}$), smooth cubic ($M_3, k=4$), sharp discontinuous step ($M_{\mathrm{step}}, k=4$: $a_0 + a_1(T-T_c) + \Delta\gamma\,\mathbf{1}_{T<T_c}$), and finite-width sharp sigmoid ($M_{\tanh}, k=5$: $a_0 + a_1(T-T_c) + \frac{\Delta\gamma}{2}[1 - \tanh((T-T_c)/w)]$):

| Dataset & Observable | $M_2$ (Quad $P_{IV}$) $\chi^2$ / BIC | $M_3$ (Cubic) BIC | $M_{\mathrm{step}}$ ($P_{III}$) $\chi^2$ / BIC | $M_{\tanh}$ $\chi^2$ / BIC ($T_c, w$) | $\Delta\mathrm{BIC}(M_2 - M_{\mathrm{step}})$ | $\Delta\mathrm{BIC}(M_2 - M_{\tanh})$ | Verdict |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **`SJ_LLPT` `gam_auto`** ($n=12$) | `127.65` / `135.11` | `63.63` | `61.38` / `71.32` | **`11.99` / `24.42`** (`0.2346`, `0.0055`) | **`+63.79`** | **`+110.69`** | **Sharp Jump ($P_{III}$)** |
| **`SJ_LLPT` `gam_out`** ($n=12$) | `189.21` / `196.67` | `101.85` | `58.44` / `68.38` | **`15.89` / `28.31`** (`0.2339`, `0.0037`) | **`+128.29`** | **`+168.35`** | **Sharp Jump ($P_{III}$)** |
| **`SJ_LLPT` `gam_in`** ($n=12$) | `59.22` / `66.67` | `33.80` | `21.07` / `31.01` | **`11.40` / `23.82`** (`0.2309`, `0.0064`) | **`+35.66`** | **`+42.85`** | **Sharp Jump ($P_{III}$)** |
| **`SJ_LLPT` $\rho(T)$** ($n=12$) | `11877.4` / `11884.8` | `2892.1` | `128.61` / `138.55` | **`29.47` / `41.90`** (`0.2342`, `0.0029`) | **`+11746.3`** | **`+11842.9`** | **First-order LLPT** |
| **`SJ_SUP` `gam_out`** ($n=7$) | `0.42` / `6.25` ($M_1$: `5.03`) | `8.08` | `0.38` / `8.16` | `0.35` / `10.08` (`jump=-0.013`) | `-1.91` | `-3.83` | **Smooth (no jump)** |
| **`SJ_LDL` `gam_auto`** ($n=9$) | `3.00` / `9.59` | `11.02` | `1.83` / `10.62` | `1.80` / `12.79` (`jump=+0.021`) | `-1.03` | `-3.20` | **Flat/Smooth LDL** |
| **`KA-BLJ` `gam_auto`** ($n=12$) | **`7.30` / `14.76`** ($c_2=+1.66$) | `16.87` | `25.68` / `35.62` | `11.87` / `24.29` ($w=0.050$) | **`-20.86`** | **`-9.53`** | **Smooth $P_{IV}$ Min.** |

In `SJ_LLPT`, $M_{\tanh}$ achieves $\chi^2/\mathrm{dof} \approx 1.7\text{–}2.3$ with narrow half-width $w = 0.0037\text{–}0.0055$ ($\approx 4\text{–}6\%$ of $T_m - T_g$) and decisively outperforms even the 4-parameter smooth cubic polynomial ($\Delta\mathrm{BIC}(M_3 - M_{\tanh}) = +39.21$ for `gam_auto`, $+73.54$ for `gam_out`, $+9.98$ for `gam_in`). In sharp contrast, all three smooth controls reject a positive step jump, and `KA-BLJ` NPT $P = 0$ cleanly reproduces Tian et al.'s convex $P_{IV}$ minimum ($\gamma_\tau = 0.6711 \to 0.5420$ at $T_m=0.525 \to 0.5268$ at $0.445 \to 0.5095$ at $0.415 \to 0.5547$ at $0.400 \to 0.5507$ at $0.386$, $Q_6 \le 0.028$).

---

## 5. First-Order Reheating Hysteresis Loop

To prove that the jump in `SJ_LLPT` is a genuine thermodynamic first-order liquid–liquid phase transition rather than a rapid continuous Widom crossover, we equilibrated 4 independent $N = 1000$ HDL configurations at $T = 0.224$ and warmed them back up along the **identical** path $P_{\mathrm{LLPT}}(T) = 1.175 - 3.0\,T$ (`data/sj_llpt_heat_n1000.dat`), measuring both $\rho(T)$ and $\gamma_\tau(T)$ at every temperature:

| $T$ | $P(T)$ | $\rho_{\mathrm{cool}}$ vs $\rho_{\mathrm{heat}}$ (Welch $t$) | $\gamma_{\mathrm{auto,cool}}$ vs $\gamma_{\mathrm{auto,heat}}$ (Welch $t$) | $\gamma_{\mathrm{out,cool}}$ vs $\gamma_{\mathrm{out,heat}}$ (Welch $t$) | $\gamma_{\mathrm{in,cool}}$ vs $\gamma_{\mathrm{in,heat}}$ (Welch $t$) |
| :---: | :---: | :---: | :---: | :---: | :---: |
| `0.228` | `0.491` | `0.4722` vs `0.4715` (`t=-0.6`, closed) | `0.6970` vs `0.7185` (`t=0.7`) | `0.7374` vs `0.7598` (`t=0.6`) | `0.6948` vs `0.7330` (`t=0.8`) |
| `0.232` | `0.479` | `0.4532` vs `0.4712` (`t=4.1`) | `0.6947` vs `0.7069` (`t=0.3`) | `0.7271` vs `0.7470` (`t=0.6`) | `0.6912` vs `0.7099` (`t=0.5`) |
| **`0.236`** | `0.467` | **`0.3501` vs `0.4660`** (**`t=19.7`**) | **`0.6096` vs `0.7039`** (**`t=4.2`**) | **`0.5880` vs `0.7393`** (**`t=8.1`**) | **`0.6040` vs `0.6993`** (**`t=4.4`**) |
| **`0.240`** | `0.455` | **`0.3324` vs `0.4527`** (**`t=52.3`**) | **`0.5548` vs `0.6571`** (**`t=9.3`**) | **`0.5612` vs `0.7119`** (**`t=13.7`**) | **`0.6104` vs `0.6544`** (**`t=3.3`**) |
| **`0.248`** | `0.431` | **`0.3227` vs `0.3867`** (**`t=6.2`**) | **`0.5390` vs `0.6346`** (**`t=6.1`**) | **`0.5421` vs `0.6595`** (**`t=6.5`**) | `0.5990` vs `0.6333` (`t=2.2`) |
| `0.258` | `0.401` | `0.3141` (returned to LDL) | `0.5447` (returned to LDL) | `0.5423` (returned to LDL) | `0.6155` (returned to LDL) |

At identical thermodynamic conditions $(T = 0.240,\, P = 0.455)$, the cooling LDL state and reheating HDL state remain cleanly separated by $\Delta\rho = +0.1203$ ($p = 3.94 \times 10^{-10}$), $\Delta\gamma_{\mathrm{auto}} = +0.1023$ ($p = 1.09 \times 10^{-4}$), and $\Delta\gamma_{\mathrm{out}} = +0.1507$ ($p = 1.99 \times 10^{-7}$), closing reversibly on both the HDL side ($T = 0.228$) and the LDL side ($T \ge 0.258$). This brackets the equilibrium coexistence intersection at $T_{LL}^{\mathrm{eq}} \approx 0.241 \in (T_g, T_m)$.

---

## 6. System-Size Scaling, Resolution, Rigor, and Anti-Artifact Audits

### 6.1 System-Size Scaling and Transition Sharpening ($N = 500, 1000, 2000$)

To confirm that the jump is not a finite-size artifact and instead sharpens toward a thermodynamic discontinuity as $N \to \infty$, we repeated the `SJ_LLPT` scan across the jump window at $N = 500$ (6 seeds) and $N = 2000$ (4–5 seeds) (`data/sj_size_scaling.dat`):

| System Size $N$ | $\rho(0.236) \to \rho(0.232)$ | $\Delta\rho_{[0.236\to 0.232]}$ | $\gamma_{\mathrm{auto}}(0.260) \to \gamma_{\mathrm{auto}}(0.232)$ | $\gamma_{\mathrm{out}}(0.260) \to \gamma_{\mathrm{out}}(0.232)$ |
| :---: | :---: | :---: | :---: | :---: |
| **`500`** (6 seeds) | `0.3667 -> 0.4516` | **`+0.0849`** | `0.5641 -> 0.7289` (`+0.1648`) | `0.5641 -> 0.7674` (`+0.2033`) |
| **`1000`** (8 seeds) | `0.3501 -> 0.4532` | **`+0.1031`** | `0.5463 -> 0.6947` (`+0.1484`) | `0.5435 -> 0.7271` (`+0.1836`) |
| **`2000`** (4–5 seeds) | `0.3546 -> 0.4649` | **`+0.1103`** | `0.5474 -> 0.6514` (`+0.1040`) | `0.5119 -> 0.6947` (`+0.1828`) |

The density jump across the fixed $\Delta T = 0.004$ window $[0.236, 0.232]$ **sharpens monotonically** ($+0.0849 \to +0.1031 \to +0.1103$) as $N$ quadruples from $500$ to $2000$, while the fixed-shell jump $\Delta\gamma_{\mathrm{out}} \approx +0.183$ remains invariant between $N = 1000$ and $N = 2000$.

### 6.2 Thermostat, Timestep, Discrete 3D $\mathbf q$-Shell, Equilibration-Rate, and Aging Checks

At representative LDL ($T = 0.244,\, P = 0.443$) and HDL ($T = 0.228,\, P = 0.491$) states ($N = 1000$, 4 independent seeds each, `data/sj_rigor_checks.dat`), we tested five potential systematic effects:

| Rigor Audit | LDL ($T = 0.244$) | HDL ($T = 0.228$) | Key Verification Metric |
| :--- | :--- | :--- | :--- |
| **Microcanonical NVE production** | $\gamma_{\mathrm{auto}} = 0.5426 \pm 0.0052$, $\gamma_{\mathrm{out}} = 0.5468$ | $\gamma_{\mathrm{auto}} = 0.7371 \pm 0.0036$, $\gamma_{\mathrm{out}} = 0.7637$ | $\max|\Delta E|/N \le 3.54 \times 10^{-5}$; jump $+0.1945$ ($30.8\sigma$) |
| **Discrete 3D periodic $\mathbf q$-shell vs $\mathrm{sinc}$** | $\gamma_{\mathbf q\text{-shell}} = 0.5432$ vs $0.5426$ | $\gamma_{\mathbf q\text{-shell}} = 0.7351$ vs $0.7371$ | Relative discrepancy **`0.10%`** (LDL), **`0.28%`** (HDL) |
| **First-half vs second-half aging split** | $h_1 = 0.5467$ vs $h_2 = 0.5406$ | $h_1 = 0.7435$ vs $h_2 = 0.7378$ | $|\gamma_{h1} - \gamma_{h2}| \approx 0.006$ ($< 1\sigma$, stationary) |
| **$2\times$ finer timestep ($\Delta t = 0.0025$)** | $\gamma_{\mathrm{auto}} = 0.5619 \pm 0.0185$, $\gamma_{\mathrm{out}} = 0.5645$ | $\gamma_{\mathrm{auto}} = 0.7021 \pm 0.0019$, $\gamma_{\mathrm{out}} = 0.7411$ ($n=3^*$)| Matches $\Delta t = 0.005$ (`0.6970 ± 0.0186`) to $0.7\%$ |
| **$2\times$ slower equilibration (`neq=32,000`)** | $\gamma_{\mathrm{auto}} = 0.5482 \pm 0.0102$, $\gamma_{\mathrm{out}} = 0.5522$ | $\gamma_{\mathrm{auto}} = 0.7076 \pm 0.0072$, $\gamma_{\mathrm{out}} = 0.7346$ | Matches standard `neq=14,000` (`0.6970`) within $0.5\sigma$ |

*$^*$Note on `DT_00025` HDL seed 0: In the direct-initialization standalone test (starting from a perturbed cubic lattice at $\rho = 0.47$ directly at $T = 0.228$ without high-$T$ melting), 1 of 4 seeds retained partial lattice memory ($Q_6 = 0.098$) and is excluded from the amorphous average; in all sequential cooling protocols starting above $T_m$, 100% of seeds remain strictly amorphous ($Q_6 < 0.035$).*

### 6.3 Anti-Crystallization Audit and Direct Raw-Curve Snapshot Replay

Across every production state point of `SJ_LLPT`, `SJ_LLPT_HEAT`, `SJ_SUP`, `SJ_LDL`, `SJ_TG`, and `KA-BLJ`:
- Primary `SJ_LLPT` (all 96 trajectories): $\max Q_6 = 0.0273$ (vs. ideal FCC $Q_6 = 0.5745$), $\max S(q_{\max}) = 2.64$.
- All Smooth Jagla production runs combined: $\max Q_6 = 0.0408$, $\max S(q_{\max}) = 3.297$.
- `KA-BLJ` control (all 92 trajectories): $\max Q_6 = 0.0283$.
- Direct replay of saved raw $g(r)$, $S(q)$, and $F_s/F_+/F_-(q_{\max}, t)$ snapshots at LDL ($T = 0.240$, seed 0: `snap_*_LDL_0240.dat`) and HDL ($T = 0.228$, seed 0: `snap_*_HDL_0228.dat`) in Stage `[8/8]` of `verify_all.py` reproduces every reported $\tau_\alpha$, $\gamma_{\mathrm{auto}}$, $\gamma_{\mathrm{out}}$, $\gamma_{\mathrm{in}}$, and $S(q_{\max})$ to $< 10^{-4}$.

---

## 7. Physical Mechanism and Scope

Why does the first-order LDL $\to$ HDL transition produce a sharp **upward** jump in $\gamma_\tau = \tau_+/\tau_-$ across all three pair definitions?
- In the open **LDL** phase ($\rho \approx 0.31\text{–}0.33$), nearest neighbors preferentially occupy the soft-core minimum at $r \approx b = 1.72$ ($r_{\min} \approx 2.11$), where the broad attractive well allows relatively loose pair-center translational motion compared to internal soft-core rattling, keeping $\gamma_\tau \approx 0.54\text{–}0.56$.
- Upon crossing the first-order LLPT into the densely packed **HDL** phase ($\rho \approx 0.45\text{–}0.48$), a large fraction of nearest neighbors collapse across the repulsive ramp onto the steep inner hard core ($r \approx 1.08$, $r_{\min} \approx 1.40$). This abrupt densification ($\Delta\rho/\rho \approx +36\%$) increases both the collective cage-breaking time $\tau_+$ and the pair-separation time $\tau_-$, but increases $\tau_+$ **proportionately more strongly** than $\tau_-$ ($\gamma_\tau$ jumps to $0.69\text{–}0.74$ in `gam_auto`/`gam_in` and $0.72\text{–}0.77$ in `gam_out`) because dense hard-core packing enhances short-range steric correlation between adjacent particles, moving the liquid abruptly closer to the solid-like collective-mobility regime ($\tau_+ \to \tau_-$, i.e. $\gamma_\tau$ jumping toward unity, exactly as depicted in Path $P_{III}$ of Fig. 1 in `arXiv:2506.06957v2`).

**Scope and caveats:** Our construction establishes the existence of a sharp-jump ($P_{III}$) trajectory along a specified affine compression–cooling vitrifying protocol $P(T) = 1.175 - 3.0\,T$ in a single-component continuous 3D liquid. Whether a purely constant-pressure ($P = \text{const}$) crystal-free glass former with a sufficiently steep LLPT coexistence slope $|dP_{LL}/dT| \gg 1$ and $T_g < T_{LL} < T_m$ also realizes an analogous Path-$P_{III}$ jump—or whether a genuine 3D glass former can realize a strictly monotonic single-regime Path-$P_I/P_{II}$ trajectory down to $\tau_\alpha \gtrsim 10^4$—remains an interesting direction for future study.

---

## 8. Verified References

All references below were opened and verified directly during this study:

1. H.-L. Tian, C. Zhang, L. Zhang, H.-B. Sun, and H.-R. Gong, *Pair-relaxation dynamics across the supercooled liquid regime and glass transition*, `arXiv:2506.06957v2` (primary problem source defining $\mathbf r_\pm(t)$, $\tau_\pm$, $\gamma_\tau(T)$, and trajectories $P_I$–$P_{IV}$).
2. J. Luo, L. Xu, C. A. Angell, H. E. Stanley, and S. V. Buldyrev, *Physics of the Jagla model as the liquid–liquid coexistence line approaches horizontal*, `arXiv:1204.6107` (two-scale Jagla ramp potential parameters $b/a = 1.72, c/a = 3.00, U_R/U_0 = 3.478\text{–}3.56, U_A = -U_0$, positively sloped LLPT, and glass-forming behavior).
3. U. R. Pedersen, T. B. Schrøder, and J. C. Dyre, *Phase diagram of Kob–Andersen-type binary Lennard-Jones mixtures*, *Phys. Rev. Lett.* **120**, 165501 (2018), `arXiv:1803.08956` ($T_m(P=0) = 0.525(4)$ and $T_m(\rho=1.2) = 1.028(3)$ for standard 80:20 KA-BLJ).
4. S. Higuchi, D. Kato, D. Awaji, and K. Kim, *Connecting thermodynamic and dynamical anomalies of water-like liquid–liquid phase transition in the Fermi–Jagla model*, `arXiv:1709.03224` (continuous Fermi–Jagla smoothing examined during exploratory screening).
5. D. Coslovich and G. Pastore, *Dynamics and energy landscape in a tetrahedral network glass-former: direct comparison with models of fragile liquids*, `arXiv:0906.1684` (NTW network liquid examined during exploratory screening).
6. A. Ikeda and K. Miyazaki, *Glass transition of the monodisperse Gaussian core model*, *Phys. Rev. Lett.* **106**, 015701 (2011), `arXiv:1008.2597` (ultrasoft GCM model examined during exploratory screening).
7. Y. Goswami and S. Sastry, *Liquid–liquid phase transition in supercooled silicon*, `arXiv:2205.13841` (Stillinger–Weber silicon LLPT examined during exploratory screening).
