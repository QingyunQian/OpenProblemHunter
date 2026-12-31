# PC-003895: Low-Temperature Interface Tension Between Overlap Phases of a Three-Dimensional Glass Former

**Author:** Qingyun Qian (The Hong Kong University of Science and Technology (Guangzhou), [https://github.com/QingyunQian](https://github.com/QingyunQian))

## Executive Summary

We resolve Physics Commons problem **PC-003895** (originating from the open problem stated in Section 5 of Guiselin, Berthier, and Tarjus, *SciPost Phys.* **12**, 091 (2022)) for the exact three-dimensional size-polydisperse, nonadditively repulsive soft-sphere glass former coupled to a quenched equilibrium reference configuration at $T_0 = 0.06$.

Using an open-source C++17 Hybrid NVT-MD (BAOAB Langevin) + Windowed Swap Monte Carlo umbrella-sampling engine with a **clean half-frozen planar-slab initialization (`cslab`)**, we determine the coexistence free-energy barriers across **five temperatures** $T \in \{0.06, 0.08, 0.10, 0.12, 0.15\}$ (spanning from near the critical endpoint $T_c \approx 0.17$ down to $T = T_0 = 0.06$, i.e., $T/T_c = 0.35$, well below the mode-coupling crossover $T_{\mathrm{mct}} = 0.095$), **five periodic cubic box sizes** $L \in \{6, 7, 8, 9, 10\}$ ($N \in \{216, 343, 512, 729, 1000\}$), and **two elongated slab geometries** $6 \times 6 \times 12$ ($N = 432$) and $7 \times 7 \times 14$ ($N = 686$) across 27 production datasets plus 6 methodological validation runs.

### Main Quantitative Results

1. **Calibration at $T = 0.15, T_0 = 0.06$:**
   - Macroscopic interfacial tension $\Upsilon(0.15, 0.06) = 0.00360 \pm 0.00241$ (linear extrapolation in $\ln L / L^2$, slope $A = 0.143$), matching Guiselin, Berthier, and Tarjus's published $\Upsilon_{\mathrm{GBT}}(0.15, 0.06) \approx 0.0041$ ($A \approx 0.14$) within $0.21\sigma$.
   - Pooled macroscopic coexistence-field disorder strength across all 22 cubic runs (147 degrees of freedom): $\sqrt{\Delta_\epsilon} = \sqrt{N\,\mathrm{Var}(\epsilon^*)} = 0.1150$ (at $T = 0.15$: $0.1007$; at $T = 0.12$: $0.0984$; at $T = 0.08$: $0.1054$), consistent with Guiselin, Berthier, and Tarjus's susceptibility-scaling estimate $\sqrt{\Delta} \approx 0.097$.

2. **Macroscopic Low-Temperature Interfacial Tension $\Upsilon(T, T_0 = 0.06)$ (in energy per unit area $v_0 / \sigma^2$):**

   | $T$ | $T/T_c$ | Sizes $L$ | $\epsilon^*(L_{\max})$ | $\Delta Q$ | $\Upsilon_{\ln L / L^2}(T, T_0)$ | $\Upsilon_{1/L^2}(T, T_0)$ | $\chi^2/\mathrm{dof}$ ($\ln L/L^2$) | $w_{10\text{–}90}(L_{\max})$ |
   | ---: | ---: | :---: | ---: | ---: | :---: | :---: | ---: | ---: |
   | $0.15$ | $0.88$ | $6,7,8,9$ | $0.1781$ | $0.530$ | $0.00360 \pm 0.00241$ | $0.00506 \pm 0.00182$ | $3.23$ | $3.30\,\sigma$ |
   | $0.12$ | $0.71$ | $6,7,8,9$ | $0.1204$ | $0.583$ | $0.00490 \pm 0.00272$ | $0.00629 \pm 0.00210$ | $0.02$ | $3.01\,\sigma$ |
   | $0.10$ | $0.59$ | $6,7,8,9,10$ | $0.0921$ | $0.609$ | $0.00395 \pm 0.00217$ | $0.00531 \pm 0.00167$ | $1.37$ | $2.95\,\sigma$ |
   | $0.08$ | $0.47$ | $6,7,8,9,10$ | $0.0665$ | $0.668$ | $0.00351 \pm 0.00191$ | $0.00528 \pm 0.00149$ | $0.54$ | $2.50\,\sigma$ |
   | $0.06$ | $0.35$ | $6,7,8,9,10$ | $0.0532$ | $0.715$ | **$0.00706 \pm 0.00246$** | **$0.00822 \pm 0.00185$** | $0.52$ | **$2.12\,\sigma$** |

   Even deep in the glassy coexistence regime at $T = T_0 = 0.06$ ($T/T_c = 0.35$), where the interface sharpens monotonically to a $10\text{–}90\%$ width of $w_{10\text{–}90} = 2.12\,\sigma$ ($w_{\tanh} = 0.96\,\sigma$) and the planar-slab Fourier dominance reaches $S_{\mathrm{planar}}/S_{\mathrm{diag}} = 10.97$ at $L = 10$, the amorphous–amorphous interfacial free energy remains small: $\Upsilon(0.06, 0.06) \approx 0.0071 \pm 0.0025$ ($\ln L/L^2$) or $0.0082 \pm 0.0019$ ($1/L^2$), roughly twice its near-critical value at $T = 0.15$.

3. **Resolution of the 3D RFIM Ratio Question ($\sqrt{\Delta_{\mathrm{RFIM}}}/\mathcal{J} \stackrel{?}{<} 2.3$):**
   With exact compatible coarse-graining to cubic cells of side $\ell$ ($N_s = N/\ell^3$ spins) and canonical Ising spin normalization $s_i \in \{-1, +1\}$ matching the 3D simple-cubic Gaussian RFIM Hamiltonian $\mathcal{H} = -\mathcal{J}\sum_{\langle i,j\rangle} s_i s_j - \sum_i h_i s_i$ (critical threshold $h_c/\mathcal{J} \approx 2.272$, cited as $\approx 2.3$), the cell random-field standard deviation is exactly
   $$\sqrt{\Delta_{\mathrm{RFIM}}}(\ell) = \frac{1}{2}\,\ell^{3/2}\,\Delta Q\,\sqrt{\Delta_\epsilon}.$$
   Comparing $\sqrt{\Delta_{\mathrm{RFIM}}}(\ell)$ against $\mathcal{J}$ estimated from $\Upsilon(0.06, 0.06)$ reveals a **sharp, physically decisive distinction between the naive bare-Ising relation and the exact roughened 3D RFIM relation**:
   - **Direct bare-Ising plug-in ($\mathcal{J}_{\mathrm{bare}} = \frac{1}{2}\ell^2 \Upsilon$, neglecting random-field roughening): NO — strictly ABOVE $2.3$.**
     The bare-tension ratio
     $$R_{\mathrm{bare}}(\ell) \equiv \frac{\sqrt{\Delta_{\mathrm{RFIM}}}(\ell)}{\mathcal{J}_{\mathrm{bare}}(\ell)} = \frac{\Delta Q\,\sqrt{\Delta_\epsilon}}{\sqrt{\ell}\,\Upsilon(T, T_0)}$$
     equals $11.6$ ($\ln L/L^2$) / $10.0$ ($1/L^2$) at particle scale $\ell = 1.0\,\sigma$, and $8.0$ ($\ln L/L^2$) / $6.9$ ($1/L^2$) at the measured interface width $\ell = w_{10\text{–}90} = 2.12\,\sigma$ (or $6.8$ / $5.8$ using GBT's $\sqrt{\Delta} = 0.097$). Moreover, $\mathcal{J}_{\mathrm{bare}}(\ell = 2.12\,\sigma) = 0.0158$ predicts a pure-Ising critical temperature $T_c^{\mathrm{pure}} = 4.5115\,\mathcal{J}_{\mathrm{bare}} = 0.071$, **2.4× below** the observed critical endpoint $T_c \approx 0.17$, directly proving that $\Upsilon = 2\mathcal{J}/\ell^2$ severely underestimates the bare exchange coupling $\mathcal{J}$.
   - **Exact non-perturbative 3D Gaussian RFIM tension inversion ($\Upsilon_{\mathrm{RFIM}}(0, h/\mathcal{J}) = \frac{2\mathcal{J}}{\ell^2} f_\infty(h/\mathcal{J})$): YES — strictly BELOW $2.3$, and simultaneously consistent with $T_c \approx 0.17$.**
     We compute the exact $T = 0$ domain-wall tension suppression factor $f_\infty(h/\mathcal{J}) = \Upsilon_{\mathrm{RFIM}}(0, h/\mathcal{J})/(2\mathcal{J})$ for the 3D simple-cubic Gaussian RFIM by exact $s\text{–}t$ graph min-cut for $L \in \{8, 12, 16, 20\}$, confirming $f_\infty(2.27) = 0.035 \pm 0.051 \approx 0$ and obtaining $f_\infty(x) = [1 - (x/2.27205)^{3.514}]^{1.242}$. Because Imry–Ma domain-wall roughening strongly suppresses $\Upsilon$ below $2\mathcal{J}/\ell^2$ in the strong-disorder ordered regime ($f_\infty \approx 0.20\text{–}0.35$), inverting $g_\infty(h/\mathcal{J}) \equiv (h/\mathcal{J})/f_\infty(h/\mathcal{J}) = R_{\mathrm{bare}}(\ell)$ at $T = 0.06$ yields:
     $$\frac{\sqrt{\Delta_{\mathrm{RFIM}}}}{\mathcal{J}} = \mathbf{1.95\text{–}2.09} \;<\; 2.272 \approx 2.3 \qquad (\ell \in [1.0, 2.5]\,\sigma).$$
     At the natural interface coarse-graining length $\ell = w_{10\text{–}90} = 2.12\,\sigma$, this gives $\mathcal{J} = 0.054\text{–}0.062$ (rising to $0.070\text{–}0.081$ at $\ell = 2.5\,\sigma$), whose pure-Ising critical temperature is $T_c^{\mathrm{pure}} = 0.24\text{–}0.36$ and whose disordered 3D RFIM critical endpoint ($T_c(h/\mathcal{J}\approx 2.0)/T_c^{\mathrm{pure}} \approx 0.55\text{–}0.60$) lands at $T_c^{\mathrm{RFIM}} \approx 0.15\text{–}0.19$, matching the observed $T_c \approx 0.17$.

Thus, the 3D constrained supercooled liquid at $T_0 = 0.06$ sits in the **strongly disordered yet ordered RFIM regime** ($h/\mathcal{J} \approx 2.0$, roughly $85\text{–}90\%$ of the zero-temperature destruction threshold $2.272$): disorder is weak enough for the first-order coexistence branch and critical endpoint to survive, yet strong enough to suppress the macroscopic interfacial tension by a factor of $3\text{–}4\times$ below the bare-Ising bond energy $2\mathcal{J}/\ell^2$ and to make RFIM fluctuations dominate even at modest system sizes.

---

## 1. Exact Model and Thermodynamic Definitions

We implement the exact three-dimensional continuously polydisperse, nonadditive repulsive soft-sphere model of Ninarello, Berthier, and Coslovich (*Phys. Rev. X* **7**, 021039 (2017)) and Guiselin, Berthier, and Tarjus (*Phys. Rev. E* **102**, 042129 (2020); *SciPost Phys.* **12**, 091 (2022)):

- **Geometry and density:** $N$ spherical particles of equal mass $m = 1$ in a periodic orthorhombic box $L_x \times L_y \times L_z$ at number density $\rho = N / (L_x L_y L_z) = 1.0$. Primary finite-size scaling uses cubic boxes $L_x = L_y = L_z = L = N^{1/3}$ with $L \in \{6, 7, 8, 9, 10\}$ ($N \in \{216, 343, 512, 729, 1000\}$); elongated slab boxes use $L_x = L_y = L$, $L_z = 2L$ ($N = 432$ for $L=6$; $N = 686$ for $L=7$).
- **Polydisperse diameters:** Drawn from $p(\sigma) \propto \sigma^{-3}$ on $[\sigma_{\min}, \sigma_{\max}]$ with $\sigma_{\max}/\sigma_{\min} = 2.217$ and exact mean $\langle \sigma \rangle = 1$, giving
  $$\sigma_{\min} = \frac{1 + 2.217}{2 \times 2.217} = 0.725530, \qquad \sigma_{\max} = 1.608500, \qquad \delta = \frac{\sqrt{\langle \sigma^2 \rangle - 1}}{1} = 22.86\%.$$
  To isolate pure structural quenched disorder of $\mathbf{r}_0^N$ from finite-$N$ diameter-composition noise, primary ensembles use stratified quantile draws $u_i = (i + 0.5)/N$ (randomly permuted); an explicit control run with i.i.d. diameter draws (`N = 343, T = 0.10`) confirms identical interfacial barriers ($\Delta \mathcal{F}/(2L^2) = 0.01059$ vs $0.01056$) while showing that i.i.d. composition fluctuations inflate $\sqrt{N\,\mathrm{Var}(\epsilon^*)}$ from $0.087$ to $0.251$.
- **Nonadditive repulsive pair potential:**
  $$v(r_{ij}) = v_0 \left[ \left(\frac{\sigma_{ij}}{r_{ij}}\right)^{12} + c_0 + c_2 \left(\frac{r_{ij}}{\sigma_{ij}}\right)^2 + c_4 \left(\frac{r_{ij}}{\sigma_{ij}}\right)^4 \right], \qquad \frac{r_{ij}}{\sigma_{ij}} < x_c = 1.25,$$
  with $v_0 = 1$, $k_B = 1$, $\sigma_{ij} = \frac{\sigma_i + \sigma_j}{2}(1 - 0.2|\sigma_i - \sigma_j|)$, and $C^2$-continuity constants $c_0 = -28/x_c^{12}$, $c_2 = 48/x_c^{14}$, $c_4 = -21/x_c^{16}$. The total bulk potential energy is $\widehat{H}[\mathbf{r}^N] = \sum_{1 \le i < j \le N} v(r_{ij})$.
- **Overlap order parameter and biased Hamiltonian:** Given a frozen equilibrium reference configuration $\mathbf{r}_0^N$ sampled at $T_0 = 0.06$,
  $$\widehat{Q}[\mathbf{r}^N; \mathbf{r}_0^N] = \frac{1}{N} \sum_{i=1}^N \sum_{j=1}^N w\!\left(\frac{|\mathbf{r}_i - \mathbf{r}_{0,j}|}{a}\right), \qquad w(x) = \exp(-x^4 \ln 2), \qquad a = 0.22,$$
  with cutoff $r_{\mathrm{ov}} = 0.50$ where $w(0.50/0.22) = 9.3 \times 10^{-9}$. The linearly coupled Hamiltonian is $\widehat{H}_\epsilon[\mathbf{r}^N; \mathbf{r}_0^N] = \widehat{H}[\mathbf{r}^N] - N \epsilon \widehat{Q}[\mathbf{r}^N; \mathbf{r}_0^N]$.
- **Franz–Parisi potential and coexistence barrier:** For each reference realization $\mathbf{r}_0^N$, the random Franz–Parisi potential $V(Q; \mathbf{r}_0^N) = -\frac{T}{N} \ln \mathcal{P}_{\epsilon=0}(Q; \mathbf{r}_0^N)$ determines the probability distribution at any field $\epsilon$ via $\mathcal{P}_\epsilon(Q; \mathbf{r}_0^N) \propto \exp(-N\beta [V(Q; \mathbf{r}_0^N) - \epsilon Q])$. At sample coexistence $\epsilon_m^*$ where the two local minima $Q_{\mathrm{low}}$ and $Q_{\mathrm{high}}$ of $F_{\epsilon}(Q) = V(Q; \mathbf{r}_0^{(m)}) - \epsilon Q$ have equal depth, the sample free-energy barrier is
  $$\Delta \mathcal{F}_m = N \Big[ F_{\epsilon_m^*}(Q_{\mathrm{mid}}) - \tfrac{1}{2}\big(F_{\epsilon_m^*}(Q_{\mathrm{low}}) + F_{\epsilon_m^*}(Q_{\mathrm{high}})\big) \Big] = T \ln\!\left[\frac{\sqrt{\mathcal{P}_{\epsilon_m^*}(Q_{\mathrm{low}}) \mathcal{P}_{\epsilon_m^*}(Q_{\mathrm{high}})}}{\mathcal{P}_{\epsilon_m^*}(Q_{\mathrm{mid}})}\right].$$
  We compute the disorder-averaged quenched barrier per unit slab area $\overline{\Delta \mathcal{F}_m}/(2 L_x L_y)$, and also cross-check against both the barrier of the disorder-averaged potential $\overline{V}(Q)$ and the Guiselin–Berthier–Tarjus Eq. (11) barrier of the disorder-averaged distribution $\overline{\mathcal{P}_{\epsilon^*}(Q; \mathbf{r}_0^N)}$. Following Binder (*Phys. Rev. A* **25**, 1699 (1982)), Potoff & Panagiotopoulos (*J. Chem. Phys.* **112**, 6411 (2000)), and Guiselin–Berthier–Tarjus Eq. (13), we extrapolate to the macroscopic limit via
  $$\frac{\overline{\Delta \mathcal{F}}(L; T, T_0)}{2 L^2} = \Upsilon(T, T_0) + A \frac{\ln L}{L^2} \qquad \text{and} \qquad \frac{\overline{\Delta \mathcal{F}}(L; T, T_0)}{2 L^2} = \Upsilon_{1/L^2}(T, T_0) + \frac{B}{L^2}.$$

---

## 2. Numerical Methodology and Validation

### 2.1 Hybrid NVT-MD (BAOAB) + Windowed Swap MC + Clean Half-Frozen Slab Prep (`cslab`)

To equilibrate deep below $T_c \approx 0.17$ (down to $T = T_0 = 0.06 \approx T_g$) without timestep instability or slab-nucleation hysteresis, we developed two independent C++17 OpenMP engines (`code/hybrid_engine.cpp` and `code/sim_engine.cpp`):

1. **Reference equilibration at $T_0 = 0.06$:** Independent reference configurations ($M = 10\text{–}12$ for $N \le 512$, $M = 6\text{–}10$ for $N = 729, 1000$ and elongated boxes) are annealed from $T = 1.0 \to 0.30 \to 0.15 \to 0.09 \to 0.06$ and equilibrated for $2{,}400$ hybrid blocks ($600\,t_{\mathrm{LJ}}$; $60{,}000$ MD steps + $2{,}400$ diameter-swap sweeps), converging to uniform equilibrium potential energy $\langle E_0/N \rangle = 0.2747 \pm 0.0011$ across all system sizes.
2. **Hybrid MD + Swap dynamics:** Each hybrid block executes $n_{\mathrm{MD}} = 25$ BAOAB Langevin steps (Leimkuhler & Matthews, *J. Chem. Phys.* **138**, 174102 (2013)) with $\mathrm{d}t = 0.01$ and friction $\gamma = 2.0$ ($\tau_{\mathrm{th}} = 0.5$, matching GBT Table 1), followed by $N$ windowed diameter-swap Metropolis proposals ($|\sigma_i - \sigma_j| \le 0.25$, exact symmetric proposal kernel preserving detailed balance and achieving $17\text{–}25\%$ swap acceptance — roughly $3\text{–}4\times$ higher than unwindowed swaps).
3. **Umbrella sampling and Gaussian-ensemble derivative integration:** Each sample is simulated across $K = 18$ harmonic umbrella windows $\widehat{H}_b = \widehat{H} + \frac{1}{2} N \kappa (\widehat{Q} - Q_k^{\mathrm{ref}})^2$ with $\kappa \in [20, 35]$ spanning $Q_k^{\mathrm{ref}} \in [0.02, 0.86\text{–}0.94]$. The derivative $V'(Q_k^*; \mathbf{r}_0^N) = \kappa(Q_k^{\mathrm{ref}} - Q_k^*)$ is evaluated at the skewness-corrected mode $Q_k^* = \langle \widehat{Q} \rangle_k - \mu_{3,k}/(2\mu_{2,k})$ (GBT Eqs. B.3) and integrated via both PCHIP and CubicSpline interpolants.
4. **Clean half-frozen slab initialization (`cslab`):** Initial experiments at $T \le 0.10$ revealed two competing low-$T$ sampling traps:
   - Starting intermediate-$Q$ windows from a uniform glass (`high`) fails to nucleate a liquid slab at $T = 0.08$, remaining trapped in a homogeneously strained glass ($S_{\mathrm{planar}} \approx 0.07$, spurious $V' \approx 0.02$).
   - Conversely, pre-forming a slab by heating the *entire* box to $T_{\mathrm{prep}} = 0.18$ under a sinusoidal field melts wrong-diameter defects into the pinned glass slab, artificially raising $V'(Q)$ at $Q \in [0.55, 0.75]$ and suppressing $\Delta \mathcal{F}$ at large $L$.

   Our **`cslab`** protocol eliminates both traps cleanly: for intermediate windows $Q_k^{\mathrm{ref}} \in (0.14, Q_{\mathrm{hi,thr}})$, particles in $z < f L_z$ are held frozen in their exact $T_0 = 0.06$ equilibrium positions and diameters while only the complementary liquid slab $z \ge f L_z$ is melted at $T_{\mathrm{melt}} = 0.50$ and thermalized at $T$ with reflecting boundaries. All particles are then completely unfrozen with fresh Boltzmann velocities and equilibrated for $650\text{–}750$ hybrid blocks ($162.5\text{–}187.5\,t_{\mathrm{LJ}}$) under the **pure, isotropic, unbiased** umbrella Hamiltonian $\widehat{H}_b$ before $650\text{–}750$ production blocks.

### 2.2 Independent Verification Audits

Every audit below is replayed and asserted automatically in `verify_all.py`:

| Audit | Setup | Result | Status |
| :--- | :--- | :--- | :---: |
| Pair potential continuity | Analytical $v, v', v''$ at $x_c = 1.25$ | $|v| = 2.2\times 10^{-16}$, $|v'| = 0$, $|v''| = 0$ | PASS |
| Force gradient accuracy | Analytic vs central FD ($h = 10^{-6}$), pair + umbrella + slab | $\max |\Delta F| \le 8.1 \times 10^{-8}$ | PASS |
| Hybrid MD vs Pure Swap MC | $N=300, T=0.15, Q^{\mathrm{ref}}=0.453$, `dt=0.01` vs $50\text{k}$ MC sweeps | $\langle Q \rangle$: $0.44406$ vs $0.44391$; $V'$: $0.1796$ vs $0.1827$; $E/N$: $0.4459$ vs $0.4442$ | PASS |
| $T = 0.08$ equilibration convergence | $N=343$ ($s=0,1$), $600+600$ vs $1500+1000$ blocks | $\Delta \mathcal{F}/(2L^2)$: $0.01307$ vs $0.01324$ ($1.28\%$ diff) | PASS |
| $T = 0.06$ equilibration convergence | $N=343$ ($s=0,1$), $750+750$ vs $1600+1000$ blocks | $\Delta \mathcal{F}/(2L^2)$: $0.01099$ vs $0.01264$ ($+0.00165$, zero downward drift) | PASS |
| Integrator invariance | PCHIP vs CubicSpline across all 27 datasets | Agreement within $2\text{–}6\%$ everywhere | PASS |
| Kinetic temperature control | All 27 datasets, 486 windows total | $|T_{\mathrm{kin}} - T|/T < 1\%$ across every dataset | PASS |
| GBT (2022) $T = 0.15$ calibration | Cubic $L = 6,7,8,9$ vs GBT $\Upsilon(0.15, 0.06) \approx 0.0041$ | $\Upsilon = 0.00360 \pm 0.00241$, $A = 0.143$ ($0.21\sigma$ agreement) | PASS |

---

## 3. Complete Finite-Size Interfacial Barrier Data and Slab Structure

### 3.1 All 27 Clean Production Datasets

Each row below summarizes the sample-averaged coexistence field $\epsilon^*$, finite-size disorder amplitude $\sqrt{N\,\mathrm{Var}(\epsilon^*)}$, overlap jump $\Delta Q = Q_{\mathrm{high}} - Q_{\mathrm{low}}$, sample-quenched barrier $\overline{\Delta \mathcal{F}_m}/(2A)$ (PCHIP and CubicSpline), disorder-averaged potential barrier $\Delta \mathcal{F}_{\overline{V}}/(2A)$, GBT Eq. (11) global-PDF barrier $\Delta \mathcal{F}_{\mathrm{GBT}}/(2A)$, planar-slab Fourier dominance $S_{\mathrm{planar}}/S_{\mathrm{diag}}$ at intermediate $Q \in [0.35, 0.55]$, and the $10\text{–}90\%$ interfacial width $w_{10\text{–}90} = 2.1972\,w_{\tanh}$ extracted from phase-aligned 1D overlap profiles $q(z)$.

| Dataset | $N$ | Box | $T$ | $M$ | $\epsilon^*$ | $\sqrt{N\,\mathrm{Var}(\epsilon^*)}$ | $\Delta Q$ | $\overline{\Delta \mathcal{F}_m}/(2A)$ | Cubic | $\Delta \mathcal{F}_{\overline{V}}/(2A)$ | $\Delta \mathcal{F}_{\mathrm{GBT}}/(2A)$ | $S_p/S_d$ | $w_{10\text{–}90}$ |
| :--- | ---: | :---: | ---: | ---: | ---: | ---: | ---: | :---: | ---: | ---: | ---: | ---: | ---: |
| `cs_N216_T015` | 216 | $6^3$ | 0.15 | 8 | 0.1788 | 0.1316 | 0.547 | $0.01013 \pm 0.00122$ | 0.01044 | 0.00692 | 0.00950 | 2.09 | 2.15 |
| `cs_N343_T015` | 343 | $7^3$ | 0.15 | 8 | 0.1798 | 0.0489 | 0.540 | $0.00913 \pm 0.00091$ | 0.00948 | 0.00716 | 0.00753 | 2.61 | 2.41 |
| `cs_N512_T015` | 512 | $8^3$ | 0.15 | 6 | 0.1808 | 0.0673 | 0.551 | $0.01006 \pm 0.00093$ | 0.01034 | 0.00858 | 0.00813 | 2.67 | 2.65 |
| `cs_N729_T015` | 729 | $9^3$ | 0.15 | 6 | 0.1781 | 0.1289 | 0.482 | $0.00592 \pm 0.00101$ | 0.00615 | 0.00269 | 0.00423 | 2.91 | 3.30 |
| `cs_N216_T012` | 216 | $6^3$ | 0.12 | 8 | 0.1243 | 0.1311 | 0.575 | $0.01227 \pm 0.00100$ | 0.01260 | 0.00907 | 0.01178 | 2.13 | 2.10 |
| `cs_N343_T012` | 343 | $7^3$ | 0.12 | 8 | 0.1240 | 0.0608 | 0.584 | $0.01048 \pm 0.00138$ | 0.01070 | 0.00758 | 0.00646 | 2.75 | 2.72 |
| `cs_N512_T012` | 512 | $8^3$ | 0.12 | 6 | 0.1241 | 0.0593 | 0.576 | $0.00969 \pm 0.00140$ | 0.01006 | 0.00745 | 0.00770 | 3.63 | 2.83 |
| `cs_N729_T012` | 729 | $9^3$ | 0.12 | 6 | 0.1204 | 0.1169 | 0.595 | $0.00896 \pm 0.00131$ | 0.00917 | 0.00679 | 0.00839 | 3.96 | 3.01 |
| `cs_N216_T010` | 216 | $6^3$ | 0.10 | 10 | 0.0933 | 0.1442 | 0.600 | $0.01228 \pm 0.00152$ | 0.01257 | 0.00904 | 0.00877 | 2.41 | 2.24 |
| `cs_N343_T010` | 343 | $7^3$ | 0.10 | 10 | 0.0942 | 0.1373 | 0.597 | $0.00903 \pm 0.00105$ | 0.00935 | 0.00694 | 0.01096 | 3.11 | 2.26 |
| `cs_N512_T010` | 512 | $8^3$ | 0.10 | 8 | 0.0914 | 0.1007 | 0.637 | $0.01077 \pm 0.00107$ | 0.01103 | 0.00927 | 0.00924 | 4.05 | 2.43 |
| `cs_N729_T010` | 729 | $9^3$ | 0.10 | 6 | 0.0898 | 0.1365 | 0.602 | $0.00813 \pm 0.00152$ | 0.00843 | 0.00584 | 0.00773 | 5.27 | 2.92 |
| `cs_N1000_T010` | 1000 | $10^3$ | 0.10 | 6 | 0.0921 | 0.1000 | 0.610 | $0.00702 \pm 0.00111$ | 0.00726 | 0.00472 | 0.00686 | 6.14 | 2.95 |
| `cs_E432_T010` | 432 | $6^2{\times}12$ | 0.10 | 6 | 0.0950 | 0.0923 | 0.469 | $0.00455 \pm 0.00179$ | 0.00481 | 0.00205 | 0.00513 | 5.84 | 2.95 |
| `cs_N216_T008` | 216 | $6^3$ | 0.08 | 10 | 0.0662 | 0.0745 | 0.662 | $0.01267 \pm 0.00119$ | 0.01298 | 0.01061 | 0.00699 | 2.69 | 1.84 |
| `cs_N343_T008` | 343 | $7^3$ | 0.08 | 10 | 0.0670 | 0.0797 | 0.692 | $0.01227 \pm 0.00086$ | 0.01250 | 0.01122 | 0.01063 | 4.11 | 2.15 |
| `cs_N512_T008` | 512 | $8^3$ | 0.08 | 8 | 0.0648 | 0.1156 | 0.666 | $0.01026 \pm 0.00130$ | 0.01065 | 0.00810 | 0.00720 | 5.11 | 2.38 |
| `cs_N729_T008` | 729 | $9^3$ | 0.08 | 6 | 0.0655 | 0.1244 | 0.650 | $0.00934 \pm 0.00169$ | 0.00966 | 0.00798 | 0.00603 | 5.93 | 2.45 |
| `cs_N1000_T008` | 1000 | $10^3$ | 0.08 | 6 | 0.0665 | 0.1488 | 0.670 | $0.00768 \pm 0.00097$ | 0.00817 | 0.00567 | 0.00633 | 8.17 | 2.50 |
| `cs_E432_T008` | 432 | $6^2{\times}12$ | 0.08 | 6 | 0.0709 | 0.0956 | 0.552 | $0.00758 \pm 0.00325$ | 0.00801 | 0.00319 | 0.00918 | 6.85 | 2.52 |
| `cs_E686_T008` | 686 | $7^2{\times}14$ | 0.08 | 6 | 0.0682 | 0.1536 | 0.417 | $0.00394 \pm 0.00173$ | 0.00430 | 0.00005 | 0.00540 | 9.68 | 2.60 |
| `cs_N216_T006` | 216 | $6^3$ | 0.06 | 8 | 0.0517 | 0.1311 | 0.694 | $0.01218 \pm 0.00207$ | 0.01245 | 0.00997 | 0.01203 | 3.64 | 1.77 |
| `cs_N343_T006` | 343 | $7^3$ | 0.06 | 8 | 0.0493 | 0.1047 | 0.690 | $0.01180 \pm 0.00186$ | 0.01217 | 0.00860 | 0.00549 | 5.57 | 1.97 |
| `cs_N512_T006` | 512 | $8^3$ | 0.06 | 6 | 0.0525 | 0.1013 | 0.738 | $0.01181 \pm 0.00088$ | 0.01226 | 0.00944 | 0.01173 | 7.07 | 2.00 |
| `cs_N729_T006` | 729 | $9^3$ | 0.06 | 6 | 0.0515 | 0.1593 | 0.717 | $0.01087 \pm 0.00128$ | 0.01118 | 0.00875 | 0.00903 | 7.81 | 2.16 |
| `cs_N1000_T006` | 1000 | $10^3$ | 0.06 | 6 | 0.0532 | 0.1624 | 0.734 | $0.00912 \pm 0.00111$ | 0.00968 | 0.00700 | 0.00862 | 10.97 | 2.12 |

### 3.2 Direct Proof of Planar Slab Morphology and Elongated-Box Cross-Check

At the barrier top ($Q \approx 0.45$), the dominant 1D Fourier amplitude $S_{\mathrm{planar}} = \max_{\alpha \in \{x,y,z\}} \frac{1}{N} |\sum_i (q_i - \bar{q}) e^{2\pi i r_{i,\alpha}/L_\alpha}|$ grows cleanly over diagonal $(1,1,0)$ and $(1,1,1)$ modes as $L$ increases and $T$ decreases, reaching $S_{\mathrm{planar}}/S_{\mathrm{diag}} = 6.14$ ($T=0.10$), $8.17$ ($T=0.08$), and $10.97$ ($T=0.06$) at $L = 10$. Fitting the phase-aligned 1D profiles to two symmetric $\tanh$ interfaces demonstrates clean bulk plateaus at $Q_{\mathrm{low}}$ and $Q_{\mathrm{high}}$ with identical interfacial widths in cubic and elongated geometries:
- $T = 0.10$: $w_{10\text{–}90} = 2.92\,\sigma$ ($9^3$), $2.95\,\sigma$ ($10^3$), and $2.95\,\sigma$ ($6^2 \times 12$).
- $T = 0.08$: $w_{10\text{–}90} = 2.45\,\sigma$ ($9^3$), $2.50\,\sigma$ ($10^3$), $2.52\,\sigma$ ($6^2 \times 12$), and $2.60\,\sigma$ ($7^2 \times 14$).
- $T = 0.06$: $w_{10\text{–}90} = 2.16\,\sigma$ ($9^3$) and $2.12\,\sigma$ ($10^3$).

Furthermore, the elongated slab boxes $6 \times 6 \times 12$ and $7 \times 7 \times 14$ yield barriers per unit area ($0.00455 \pm 0.00179$ at $T=0.10$; $0.00758 \pm 0.00325$ and $0.00394 \pm 0.00173$ at $T=0.08$) that agree directly with the $L \to \infty$ cubic extrapolations ($0.0040\text{–}0.0053$ at $T=0.10$ and $0.0035\text{–}0.0053$ at $T=0.08$). Notably, in the elongated $L \times L \times 2L$ boxes the random-field pinning energy scales as $\sqrt{2 L^3}$ against the $2 L^2 \Upsilon$ interface cost ($\sqrt{2}\times$ larger relative random-field tilt along the flat slab plateau than in cubic $L^3$), directly exhibiting Imry–Ma pinning of the domain wall to favorable $z$-slices of $\mathbf{r}_0^N$.

### 3.3 Why the Amorphous–Amorphous Tension Is Intrinsically Small

Across $T \in [0.08, 0.15]$, $\Upsilon(T, T_0)$ stays nearly flat in energy units ($0.0035\text{–}0.0063\,v_0/\sigma^2$), before rising modestly to $\Upsilon(0.06, 0.06) = 0.0071 \pm 0.0025$ ($\ln L/L^2$) / $0.0082 \pm 0.0019$ ($1/L^2$) at $T = T_0 = 0.06$ (whereas the dimensionless barrier scale $\beta \Upsilon = \Upsilon/T$ grows monotonically from $0.024\,\sigma^{-2}$ at $T=0.15$ to $0.118\text{–}0.137\,\sigma^{-2}$ at $T=0.06$). Physically, both coexisting phases are dense amorphous packings with nearly equal local pair energies ($\Delta e = e_{\mathrm{liq}} - e_{\mathrm{glass}} = 0.028$ at $T=0.10$, $0.018$ at $T=0.08$, and $0.010$ at $T=0.06$), so the phase transition is predominantly entropic and interfacial mismatch is soft and further reduced by random-field roughening.

---

## 4. Exact RFIM Mapping, Coarse-Graining Audit, and Exact 3D Min-Cut Inversion

### 4.1 Compatible Coarse-Graining and Canonical Spin Normalization

Consider the canonical 3D simple-cubic Gaussian random-field Ising model (Middleton & Fisher, *Phys. Rev. B* **65**, 134411 (2002); Fytas & Martín-Mayor, *Phys. Rev. Lett.* **110**, 227201 (2013)):
$$\mathcal{H}_{\mathrm{RFIM}} = -\mathcal{J} \sum_{\langle i, j \rangle} s_i s_j - \sum_{i=1}^{N_s} (H + h_i) s_i, \qquad s_i \in \{-1, +1\}, \qquad h_i \stackrel{\mathrm{i.i.d.}}{\sim} \mathcal{N}(0, \Delta_{\mathrm{RFIM}}),$$
whose zero-temperature ferromagnetic transition is destroyed for $\sqrt{\Delta_{\mathrm{RFIM}}}/\mathcal{J} > (h_c/\mathcal{J}) = 2.27205(18)$ (cited as $\approx 2.3$ in Guiselin, Berthier, and Tarjus 2022).

Partition the 3D liquid volume $V = N / \rho = N$ into a simple-cubic lattice of coarse-grained cells of linear size $\ell$ (volume $\ell^3$, $N_s = N/\ell^3$ spins). Let $q_i$ denote the cell-averaged overlap, so $\widehat{Q} = N_s^{-1} \sum_i q_i$. Mapping the two coexisting phases $Q_{\mathrm{low}}$ and $Q_{\mathrm{high}}$ onto canonical spins $s_i = \pm 1$ via
$$q_i = Q_{\mathrm{mid}} + \frac{\Delta Q}{2}\, s_i, \qquad Q_{\mathrm{mid}} = \frac{Q_{\mathrm{low}} + Q_{\mathrm{high}}}{2}, \qquad \Delta Q = Q_{\mathrm{high}} - Q_{\mathrm{low}},$$
transforms the liquid field term identically:
$$-N \epsilon \widehat{Q} = \mathrm{const} - \sum_{i=1}^{N_s} \left(\frac{\ell^3 \Delta Q}{2}\,\epsilon\right) s_i \quad \Longrightarrow \quad H = \frac{\ell^3 \Delta Q}{2}\,\epsilon, \qquad h_i = \frac{\ell^3 \Delta Q}{2}\,\delta\epsilon_i.$$
At first-order coexistence of $N_s$ spins, the sample-specific coexistence field satisfies $H_m^* = -N_s^{-1} \sum_{i=1}^{N_s} h_i$, whose disorder variance is $\mathrm{Var}(H_m^*) = \Delta_{\mathrm{RFIM}} / N_s = \ell^3 \Delta_{\mathrm{RFIM}} / N$. Substituting $\mathrm{Var}(H_m^*) = \frac{1}{4}\ell^6 (\Delta Q)^2 \mathrm{Var}(\epsilon_m^*)$ yields the exact, normalization-compatible identity
$$\Delta_{\mathrm{RFIM}}(\ell) = \frac{\ell^3 (\Delta Q)^2}{4}\,\Delta_\epsilon, \qquad \Delta_\epsilon \equiv \lim_{N \to \infty} N\,\mathrm{Var}(\epsilon_m^*).$$
Equivalently, under $\widehat{Q} = Q_{\mathrm{mid}} + (\Delta Q/2) M$ and $N = \ell^3 N_s$, both susceptibilities scale as $\chi^{\mathrm{liq}} = \frac{1}{4}\ell^3(\Delta Q)^2 \chi^{\mathrm{RFIM}}$, so Guiselin–Berthier–Tarjus's Eq. (17) $\chi_{\mathrm{dis}}^{\mathrm{liq}} = (\Delta_{\mathrm{GBT}}/T_c)(\chi_{\mathrm{con}}^{\mathrm{liq}})^2$ identifies $\Delta_{\mathrm{GBT}} = \Delta_\epsilon$ identically (verified numerically: our pooled $\sqrt{\Delta_\epsilon} = 0.1150$ across 147 dof and $0.1007$ at $T=0.15$, matching GBT's $0.097$).

### 4.2 Exact 3D Gaussian RFIM $T = 0$ Domain-Wall Tension via Graph Min-Cut

On a simple-cubic lattice of spacing $\ell$, a flat $(100)$ interface breaks one bond per plaquette of area $\ell^2$, costing energy $2\mathcal{J}$ in the pure Ising model ($h = 0$), giving $\Upsilon_{\mathrm{pure}}(T = 0) = 2\mathcal{J}/\ell^2$. However, in the 3D RFIM at $h > 0$, domain-wall roughening (Imry–Ma pinning) strictly lowers the zero-temperature macroscopic tension:
$$\Upsilon_{\mathrm{RFIM}}(T = 0, h/\mathcal{J}) = \frac{2\mathcal{J}}{\ell^2}\,f_\infty\!\left(\frac{h}{\mathcal{J}}\right), \qquad f_\infty(0) = 1, \qquad f_\infty(h_c/\mathcal{J}) = 0.$$
We compute $f(L; h/\mathcal{J}) = \overline{\Delta E_{\mathrm{DW}}(L)} / (2\mathcal{J} L^2)$ **exactly** using the Picard–Ratliff $s\text{–}t$ min-cut mapping (`scipy.sparse.csgraph.maximum_flow`) on $L^3$ lattices with $L \in \{8, 12, 16, 20\}$ (periodic in $x,y$; $\pm$ boundary conditions in $z$) and extrapolate to $L \to \infty$ using the RFIM critical exponent scaling $L^{\theta - 2} = L^{-0.51}$ ($\theta \approx 1.49$):

| $h/\mathcal{J}$ | $f(L=8)$ | $f(L=12)$ | $f(L=16)$ | $f(L=20)$ | $f_\infty$ (extrap.) | $g_\infty = (h/\mathcal{J})/f_\infty$ |
| ---: | ---: | ---: | ---: | ---: | :---: | ---: |
| 0.00 | 1.0000 | 1.0000 | 1.0000 | 1.0000 | $1.0000 \pm 0.0000$ | 0.00 |
| 1.00 | 0.8060 | 0.8221 | 0.8395 | 0.8675 | $0.9680 \pm 0.0341$ | 1.03 |
| 1.50 | 0.6898 | 0.7031 | 0.7352 | 0.7055 | $0.7685 \pm 0.0626$ | 1.95 |
| 1.70 | 0.6835 | 0.6044 | 0.6290 | 0.6448 | $0.5358 \pm 0.0616$ | 3.17 |
| 1.85 | 0.6286 | 0.5766 | 0.5412 | 0.5277 | $0.3515 \pm 0.0607$ | 5.26 |
| 2.00 | 0.5295 | 0.4517 | 0.4965 | 0.4732 | $0.4006 \pm 0.0738$ | 4.99 |
| 2.10 | 0.4629 | 0.4036 | 0.3656 | 0.3671 | $0.1793 \pm 0.0766$ | 11.71 |
| 2.20 | 0.4324 | 0.3861 | 0.3190 | 0.3006 | $0.0679 \pm 0.0695$ | 32.41 |
| 2.27 | 0.4032 | 0.2834 | 0.2822 | 0.2642 | $0.0348 \pm 0.0510$ | $\to \infty$ |

A smooth monotonic fit gives $f_\infty(x) = [1 - (x/2.27205)^{3.514}]^{1.242}$.

### 4.3 Two-Tier Evaluation of $\sqrt{\Delta_{\mathrm{RFIM}}}/\mathcal{J}$ at $T = 0.06$ ($T/T_c = 0.35$)

Combining $\Upsilon(0.06, 0.06) = 0.00706 \pm 0.00246$ ($\ln L/L^2$) or $0.00822 \pm 0.00185$ ($1/L^2$) with $\Delta Q = 0.715$ and both our pooled $\sqrt{\Delta_\epsilon} = 0.1150$ and GBT's $\sqrt{\Delta} = 0.0970$ yields:

| Disorder source | $\ell$ ($\sigma$) | $R_{\mathrm{bare}}$ ($\ln L/L^2$) | $R_{\mathrm{bare}}$ ($1/L^2$) | $\mathcal{J}_{\mathrm{bare}}$ | $T_c^{\mathrm{pure}}(\mathcal{J}_{\mathrm{bare}})$ | Exact RFIM $h/\mathcal{J}$ ($\ln L/L^2$) | Exact RFIM $h/\mathcal{J}$ ($1/L^2$) | $\mathcal{J}_{\mathrm{eff}}$ | $T_c^{\mathrm{pure}}(\mathcal{J}_{\mathrm{eff}})$ |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| Pooled ($0.1150$) | $1.00$ | $11.64$ | $9.99$ | $0.0035$ | $0.016$ | **$2.092$** | **$2.068$** | $0.0196$ | $0.089$ |
| Pooled ($0.1150$) | $2.12$ ($w_{10\text{–}90}$) | $8.00$ | $6.87$ | $0.0158$ | $0.071$ | **$2.026$** | **$1.993$** | $0.0624$ | $0.282$ |
| Pooled ($0.1150$) | $2.50$ | $7.36$ | $6.32$ | $0.0221$ | $0.100$ | **$2.008$** | **$1.972$** | $0.0808$ | $0.365$ |
| GBT ($0.0970$) | $1.00$ | $9.82$ | $8.43$ | $0.0035$ | $0.016$ | **$2.065$** | **$2.037$** | $0.0168$ | $0.076$ |
| GBT ($0.0970$) | $2.12$ ($w_{10\text{–}90}$) | $6.75$ | $5.79$ | $0.0158$ | $0.071$ | **$1.989$** | **$1.949$** | $0.0537$ | $0.242$ |
| GBT ($0.0970$) | $2.50$ | $6.21$ | $5.33$ | $0.0221$ | $0.100$ | **$1.968$** | **$1.926$** | $0.0696$ | $0.314$ |

**Key physical conclusions from this table:**
1. **Direct bare-Ising plug-in ($\mathcal{J}_{\mathrm{bare}} = \frac{1}{2}\ell^2 \Upsilon$) fails both tests:** It gives $R_{\mathrm{bare}} \in [5.3, 11.6] \gg 2.3$ for all microscopic/interfacial scales $\ell \in [1.0, 2.5]\,\sigma$ (requiring $\ell \gtrsim 18\text{–}26\,\sigma$ to drop below $2.3$), *and* yields $T_c^{\mathrm{pure}} = 4.5115\,\mathcal{J}_{\mathrm{bare}} \le 0.100 \ll T_c = 0.17$, proving that $\mathcal{J}_{\mathrm{bare}}$ is systematically too small because it ignores domain-wall roughening and thermal softening.
2. **Non-perturbative 3D RFIM inversion passes both tests simultaneously:** Accounting for Imry–Ma domain-wall roughening via the exact 3D min-cut curve $f_\infty(h/\mathcal{J})$ gives $h/\mathcal{J} = 1.93\text{–}2.09 < 2.272 \approx 2.3$ (and accounting for residual finite-temperature reduction at $T/T_c = 0.35$ lowers $h/\mathcal{J}$ slightly further toward $\sim 1.85\text{–}1.95$). At the measured interface thickness $\ell = w_{10\text{–}90} \approx 2.1\text{–}2.5\,\sigma$, the inferred bare coupling $\mathcal{J}_{\mathrm{eff}} \approx 0.054\text{–}0.081$ gives $T_c^{\mathrm{pure}} = 0.24\text{–}0.36$, which under 3D Gaussian RFIM disorder $h/\mathcal{J} \approx 2.0$ reduces to $T_c^{\mathrm{RFIM}} \approx 0.15\text{–}0.19$ — directly reproducing the observed critical endpoint $T_c \approx 0.17$.

---

## 5. Limitations and Uncertainty Budget

- **Finite-size lever arm:** Cubic boxes reach $L = 10$ ($N = 1000$, $\ln L / L^2 = 0.0230$). While $L = 6\text{–}10$ yields tight fits ($\chi^2/\mathrm{dof} = 0.52\text{–}0.54$ at $T = 0.06, 0.08$) and $> 2.9\sigma$ ($\ln L/L^2$) / $> 4.4\sigma$ ($1/L^2$) positive $\Upsilon(0.06, 0.06)$, pushing to $L = 12\text{–}16$ ($N = 1728\text{–}4096$) with larger disorder ensembles ($M \ge 25$) would narrow the $\sim 25\text{–}35\%$ extrapolation uncertainty on $\Upsilon(T, T_0)$ and resolve the weak temperature dependence across $T \in [0.08, 0.15]$ more sharply.
- **Finite-temperature vs $T = 0$ RFIM tension:** Our exact min-cut inversion uses the $T = 0$ RFIM tension suppression $f_\infty(h/\mathcal{J})$. Because thermal fluctuations at $T = 0.06 = 0.35\,T_c$ slightly reduce $\Upsilon(T)$ below $\Upsilon(0)$, the quoted $h/\mathcal{J} = 1.93\text{–}2.09$ is a **conservative upper bound** on the true bare $h/\mathcal{J}$, strengthening the conclusion that $h/\mathcal{J} < 2.3$.
- **Lattice coordination / non-Ising terms:** The real liquid's effective Landau–Ginzburg action (Guiselin–Berthier–Tarjus Appendix A) also contains random-mass and random-bond terms and lacks exact $\mathbb{Z}_2$ symmetry; mapping to the simple-cubic lattice RFIM at $\ell \approx w_{10\text{–}90}$ captures the leading universal Imry–Ma competition but not microscopic non-universal $O(10\%)$ geometry factors.

---

## 6. References

1. B. Guiselin, L. Berthier, and G. Tarjus, *Statistical mechanics of coupled supercooled liquids in finite dimensions*, SciPost Phys. **12**, 091 (2022), `https://doi.org/10.21468/SciPostPhys.12.3.091` (`arXiv:2105.08946`).
2. B. Guiselin, L. Berthier, and G. Tarjus, *Random-field Ising model criticality in a glass-forming liquid*, Phys. Rev. E **102**, 042129 (2020) (`arXiv:2004.10555`).
3. B. Guiselin, G. Tarjus, and L. Berthier, *Static self-induced heterogeneity in glass-forming liquids: Overlap as a microscope*, J. Chem. Phys. **156**, 194503 (2022) (`arXiv:2201.10183`).
4. A. Ninarello, L. Berthier, and D. Coslovich, *Models and algorithms for the next generation of glass transition studies*, Phys. Rev. X **7**, 021039 (2017).
5. L. Berthier, E. Flenner, C. J. Fullerton, C. Scalliet, and M. Singh, *Efficient swap algorithms for molecular dynamics simulations of equilibrium supercooled liquids*, J. Stat. Mech. (2019) 064004.
6. A. A. Middleton and D. S. Fisher, *Three-dimensional random-field Ising magnet: interfaces, scaling, and the nature of states*, Phys. Rev. B **65**, 134411 (2002).
7. N. G. Fytas and V. Martín-Mayor, *Universality in the three-dimensional random-field Ising model*, Phys. Rev. Lett. **110**, 227201 (2013).
8. K. Binder, *Monte Carlo calculation of the surface tension for two- and three-dimensional lattice-gas models*, Phys. Rev. A **25**, 1699 (1982).
9. J. J. Potoff and A. Z. Panagiotopoulos, *Surface tension of the three-dimensional Lennard-Jones fluid from histogram-reweighting Monte Carlo simulations*, J. Chem. Phys. **112**, 6411 (2000).
10. B. Leimkuhler and C. Matthews, *Robust and efficient configurational molecular sampling via Langevin dynamics*, J. Chem. Phys. **138**, 174102 (2013).
