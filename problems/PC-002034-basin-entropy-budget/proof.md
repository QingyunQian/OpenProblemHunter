# A basin response identity and a sharp kinetic tolerance

Use entropy units with $k_B=1$, at fixed pressure and composition. Fix the metastable ensemble and the basin partition **before** differentiating. For example use inherent-structure labels with a fixed quench rule and a consistent convention for interchangeable particles. Assume temperature-independent integration regions, finite differentiable restricted Gibbs integrals and a single crystal reference. The result applies to any liquid meeting these conditions in the comparison interval. Temperature-dependent reclustering needs moving-boundary terms.

## What changes the ratio

Let $g_i,h_i,s_i,c_i$ be restricted Gibbs free energy, mean enthalpy, entropy and isobaric heat capacity, $w_i\propto e^{-g_i/T}$. Use total quantities throughout or divide the resulting extensive functions by particle number before employing a per-particle Adam–Gibbs constant. Write $A=-\sum w_i\log w_i$, $V=\langle s\rangle-s_x$ for the mean basin entropy relative to crystal, $X=A+V$, and $r=A/X$. Require $A,X>0$. Then $X$ is precisely calorimetric excess entropy with an absolute reference. Define heat responses per unit log temperature
$$D=\mathrm{Var}(h)/T^2,\qquad M=\mathrm{Cov}(h,s)/T,\qquad B=\langle c\rangle-c_x.$$
Since $dw_i/d\log T=w_i(h_i-\langle h\rangle)/T$ and $-\log w_i=h_i/T-s_i+\mathrm{const}$,
$$\dot A=D-M,\quad \dot V=B+M,\quad \dot X=D+B,\qquad
\dot r=\frac{(1-r)D-M-rB}{X}.$$
Dots denote log-temperature derivatives. These formulas include the change of which basins are occupied. Even perfectly harmonic basins with identical heat capacities can have different spectra and hence a nonzero sorting term $M$. Excess heat capacity alone misses this term. Conversely a large $V$ is harmless if $B+M=(V/A)(D-M)$ throughout the window. This is necessary and sufficient for constant ratio.

At fixed volume $V_{\mathrm{box}}$ (canonical NVT ensemble), the exact same formulas hold with restricted Helmholtz free energy $f_i$, mean internal energy $e_i$, entropy $s_i$, and isochoric heat capacity $c_i$ replacing $g_i,h_i,s_i,c_i$ (and crystal isochoric heat capacity $c_x$ replacing $c_{P,x}$):
$$D=\mathrm{Var}(e)/T^2,\qquad M=\mathrm{Cov}(e,s)/T,\qquad B=\langle c\rangle-c_x,$$
and $\dot r=[(1-r)D-M-rB]/X$ holds identically.

A soluble contrast uses independent cells with two basins. In each cell set $h_1-h_0=E$, $s_1-s_0=b$ constant, and $s_0-s_x=v$ constant. The upper probability is $p=(1+\exp(E/T-b))^{-1}$, $A$ is binary entropy, $V=v+bp$. Choose $v=-bp(T_*)$. Then $r(T_*)=1$ but $\dot r(T_*)=-b(E/T_*)p(1-p)/A$. Either sign is possible. A small vibrational fraction measured near one temperature, as motivated by neutron and calorimetric work on metallic glasses, alone gives no window guarantee. If the fraction is independently bounded throughout the window it does constrain the error.

## Sharp pass or fail test in decades

Assume the proposed Adam–Gibbs law with constant $C>0$ and known prefactor. Write $y=\log_{10}(\tau/\tau_0)=C/(\ln(10) T A)$. Substituting $X$ with recalibrated constant $C/k$ gives $y_X=y r/k$. Let $u=y r$. To achieve error at most $\delta$ decades at every temperature, the positive fit coefficient $z=1/k$ must lie in every interval
$$[(y-\delta)/u,(y+\delta)/u].$$
Equivalently, on a compact interval with continuous positive data the least possible worst error is
$$\delta_*=\max_{i,j}\frac{|y_i u_j-y_j u_i|}{u_i+u_j}.$$
Here indices range over temperatures. This follows by comparing every lower endpoint to every upper endpoint. Positivity is feasible since upper endpoints are positive. Two temperatures witness any failure. With a free log prefactor, eliminate its offset by requiring the range of $y_i-zu_i$ to be at most $2\delta$, again a set of scalar linear inequalities in $z$. Report the fitting convention.

For calibration at a single temperature $T_*$ use $k=r_*$. A sufficient bound on the error is
$$\frac{\max y}{r_*}\max_T\left|\int_{\log T_*}^{\log T}
\frac{(1-r)D-M-rB}{X}\,d\log T'\right|.$$
One can bound the integrand by envelopes between sample points. For example at $y=15$ a two percent relative drift from the calibration ratio already costs .30 decades. For uncertain inputs take the intersection over the allowed input set as well to certify a robust fit.

Measure $X$ by anchoring to the fusion entropy and integrating the heat-capacity difference. At matched temperatures measure mean intrastate entropy relative to the crystal including residual and anharmonic contributions, or estimate restricted entropies by basin thermodynamic integration. Then use $A=X-V$. The covariance prediction is independently testable by recording enthalpy and entropy **in the same basins** with equilibrium weights. Validate the configurational relaxation law on held-out temperatures before attributing a failed substitution to the ratio. These tests quantify applicability for a specified decomposition; they cannot extract that decomposition from calorimetry alone.

## Material-specific analysis: 3D Kob–Andersen 80:20 binary Lennard-Jones

To answer why the substitution succeeds in a concrete glass former where the Adam–Gibbs relation is widely tested, I apply the canonical (constant-volume) identity to the standard 3D Kob–Andersen 80:20 binary Lennard-Jones mixture (`KA80:20`: $\epsilon_{AA}=1.0$, $\epsilon_{AB}=1.5$, $\epsilon_{BB}=0.5$, $\sigma_{AA}=1.0$, $\sigma_{AB}=0.8$, $\sigma_{BB}=0.88$, $m_A=m_B=1.0$, density $\rho=1.2$, $N=250$ with $N_A=200$, $N_B=50$, box half-length $L/2=2.964>r_{c,AA}=2.5$) with a smooth shifted-force cutoff at $r_{c,\alpha\beta}=2.5\sigma_{\alpha\beta}$ so forces and Hessians are continuous at $r_c$. All energies and entropies below are per particle ($k_B=1$, $\hbar=1$).

### Protocol and crystal reference

1. **Thermodynamic integration.** Following Sciortino, Kob, and Tartaglia (1999), the absolute liquid entropy is anchored to the ideal gas (including mixing entropy $s_{\mathrm{mix}}=-(0.8\ln 0.8+0.2\ln 0.2)=0.50040$) via a 16-density isotherm at $T=5.0$ ($\rho\in[0.005,1.2]$; natural cubic spline giving $\beta f_{\mathrm{ex}}=2.45037$ and $s_{\mathrm{liq}}(5.0)=-0.14733$), then integrated in $\beta=1/T$ down the $\rho=1.2$ isochore across $T\in[0.50,5.00]$ using NVT molecular dynamics (Velocity Verlet with Bussi stochastic velocity rescaling thermostat, zeroed center-of-mass momentum). Force and energy agreement between the compiled Verlet-list C engine and NumPy was verified to $<10^{-12}$, and Verlet-list vs. brute-force pair evaluation gave zero difference.
2. **Inherent structures and Hessian spectra.** At each supercooled temperature $T\in\{0.50,0.52,0.55,0.60,0.65,0.70,0.80,0.90,1.00\}$, six independent replicas annealed from $T=5.0$ produced 8 quenched inherent structures each (FIRE minimization to $|F|_{\max}<10^{-8}$; $9\times 6\times 8=432$ configurations total). All 432 exact analytic $750\times 750$ Hessians yielded exactly three translational zero modes and $3N-3$ strictly positive eigenvalues $\lambda_\alpha$, defining the harmonic basin entropy $s_{0,k}=\frac{1}{N}\sum_{\alpha=1}^{3N-3}(1-\frac{1}{2}\ln\lambda_{k,\alpha})$ and $s_{\mathrm{vib},k}^{\mathrm{harm}}(T)=s_{0,k}+\frac{3N-3}{N}\ln T$. Two additional lower-$T$ runs ($T=0.45$, $\mathrm{MSD}=0.26$; $T=0.47$, $\mathrm{MSD}=0.34$) were insufficiently diffusive and are excluded from equilibrium fits. On the nine retained temperatures, $\mathrm{MSD}$ spans $0.73$ ($T=0.50$) to $20.02$ ($T=1.00$).
3. **Coexisting crystal reference.** Pedersen, Schrøder, and Dyre (2018) established that `KA80:20` at $\rho=1.2$ crystallizes by phase separation into pure FCC-A ($60\%$) and equimolar CsCl-AB ($40\%$) with melting temperature $T_m=1.028(3)$. I simulated FCC-A ($N=256$) across $\rho\in[0.9984,1.24]$ and CsCl-AB ($N=250$) across $\rho\in[1.68,1.88]$ over $T\in[0.05,1.00]$ (fitting $e_{\mathrm{anh},x}(T)=a_2 T^2+a_3 T^3$ at each density). Matching both crystal pressures to the liquid pressure at the midpoint $P_{\mathrm{liq}}(0.60)=6.185$ gives fixed reference densities $\rho_{\mathrm{FCC}}=1.06991$ and $\rho_{\mathrm{CsCl}}=1.72148$ (composite harmonic intercept $s_{0,x}=-5.57205$), so differentiating at fixed volume strictly respects the canonical identity. As a sensitivity check, I also evaluate a temperature-dependent pressure-matched crystal with $P_{\mathrm{FCC}}(T)=P_{\mathrm{CsCl}}(T)=P_{\mathrm{liq}}(T)$.
4. **Anharmonicity.** Following Berthier, Ozawa, and Scalliet (2019), the liquid anharmonic energy $e_{\mathrm{anh}}(T)=\langle e_{\mathrm{pot}}\rangle-\langle e_{\mathrm{IS}}\rangle-\frac{3N-3}{2N}T$ is fitted primarily by $a_2 T^2+a_3 T^3$, giving $e_{\mathrm{anh}}^{\mathrm{liq}}=-0.10652\,T^2+0.14718\,T^3$ (max residual $0.01410$), $s_{\mathrm{anh}}^{\mathrm{liq}}(T)=2a_2 T+\frac{3}{2}a_3 T^2$ (negative at $T=0.50$: $-0.0513$, matching the sign and order of magnitude $S_{\mathrm{anh}}/N\approx -0.1$ reported by Berthier et al. 2019), and $c_{\mathrm{anh}}^{\mathrm{liq}}(T)=2a_2 T+3a_3 T^2$. A cubic-plus-quartic fit $e_{\mathrm{anh}}^{\mathrm{liq}}=-0.52819\,T^2+1.26276\,T^3-0.70550\,T^4$ (max residual $0.00365$) is reported as a sensitivity check.

### Direct estimates of $D$, $M$, $B$, and the cancellation mechanism

From the 432 equilibrated inherent structures, the per-particle harmonic covariance $M_h=N\,\mathrm{Cov}(e_{\mathrm{IS}},s_0)/T$ and variance $D_{\mathrm{IS}}=N\,\mathrm{Var}(e_{\mathrm{IS}})/T^2$ are computed directly at each $T$ with replica-clustered bootstrap standard errors (1000 resamples). The pooled within-temperature basin slope is
$$\alpha_s=\frac{\sum_T\mathrm{Cov}_T(e_{\mathrm{IS}},s_0)}{\sum_T\mathrm{Var}_T(e_{\mathrm{IS}})}=-0.3084\pm 0.0376,$$
strictly negative ($>8\sigma$) as expected at constant density where higher-energy basins are stiffer. This agrees in sign and order of magnitude with Sastry's (2001) constant-density `KA80:20` fit ($\rho=1.2$, shifted-potential cutoff): $\delta S=-0.500$, $\phi_0=-6.683$, $\sigma=0.489$. Fitting the Gaussian-PEL scaling forms $\langle e_{\mathrm{IS}}\rangle(T)=\phi_{0,\mathrm{eff}}-a/T$ and $\langle s_0\rangle(T)=s_\infty-b/T$ across $T\in[0.50,1.00]$ gives
$$\langle e_{\mathrm{IS}}\rangle=-6.6201-0.0891/T\quad(\sigma/\sqrt{N}=0.4222),\qquad \langle s_0\rangle=-5.2891+0.0585/T,$$
with slope ratio $b/a=-0.6567$. Directly measured $N\,\mathrm{Var}(e_{\mathrm{IS}})=0.1037\pm 0.0116$ matches the thermodynamic coefficient $a=0.0891$ within $1.3\sigma$. Directly measured $N\,\mathrm{Cov}(e_{\mathrm{IS}},s_0)=-0.0320\pm 0.0056$ is strictly negative ($5.7\sigma$) and captures roughly half of $b=-0.0585$, with the remainder consistent with basin-dependent anharmonic energy–frequency coupling $\mathrm{Cov}(e_{\mathrm{anh},i},s_0)/T$ entering the full covariance $M$.

| $T$ | MSD | $D_{\mathrm{IS}}\pm\mathrm{SE}$ | $M_h\pm\mathrm{SE}$ | $B_a$ | $S_{c,h}$ | $S_{\mathrm{ex},h}$ | $r_h$ | $S_{c,a}$ | $S_{\mathrm{ex},a}$ | $r_a$ | $(1-r_a)D_{\mathrm{IS}}$ | $-M_h$ | $-r_a B_a$ | $\dot r_{\mathrm{id}}$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 0.50 | 0.73 | 0.386 ± 0.089 | −0.076 ± 0.028 | +0.168 | 0.494 | 0.896 | 0.552 | 0.546 | 1.087 | 0.502 | +0.192 | +0.076 | −0.084 | +0.169 |
| 0.52 | 1.51 | 0.352 ± 0.091 | −0.064 ± 0.028 | +0.177 | 0.539 | 0.935 | 0.576 | 0.590 | 1.132 | 0.521 | +0.169 | +0.064 | −0.092 | +0.125 |
| 0.55 | 1.51 | 0.197 ± 0.044 | −0.056 ± 0.023 | +0.191 | 0.565 | 0.955 | 0.592 | 0.616 | 1.161 | 0.530 | +0.092 | +0.056 | −0.101 | +0.041 |
| 0.60 | 2.93 | 0.398 ± 0.077 | −0.049 ± 0.023 | +0.215 | 0.611 | 0.991 | 0.617 | 0.660 | 1.214 | 0.543 | +0.182 | +0.049 | −0.117 | +0.094 |
| 0.65 | 4.94 | 0.273 ± 0.064 | −0.054 ± 0.012 | +0.241 | 0.644 | 1.018 | 0.633 | 0.689 | 1.255 | 0.549 | +0.123 | +0.054 | −0.132 | +0.036 |
| 0.70 | 5.50 | 0.156 ± 0.026 | −0.009 ± 0.007 | +0.267 | 0.679 | 1.043 | 0.651 | 0.720 | 1.295 | 0.556 | +0.069 | +0.009 | −0.148 | −0.054 |
| 0.80 | 10.43 | 0.108 ± 0.018 | −0.010 ± 0.010 | +0.323 | 0.734 | 1.088 | 0.675 | 0.763 | 1.368 | 0.558 | +0.048 | +0.010 | −0.180 | −0.090 |
| 0.90 | 15.11 | 0.139 ± 0.016 | −0.066 ± 0.009 | +0.384 | 0.763 | 1.110 | 0.687 | 0.776 | 1.415 | 0.548 | +0.063 | +0.066 | −0.211 | −0.058 |
| 1.00 | 20.02 | 0.166 ± 0.020 | −0.047 ± 0.019 | +0.450 | 0.770 | 1.115 | 0.690 | 0.762 | 1.443 | 0.528 | +0.078 | +0.047 | −0.237 | −0.078 |

Three physical conclusions follow directly from the identity $\dot r=[(1-r)D-M-rB]/X$:

1. **The vibrational fraction is large, not small.** Across $T\in[0.50,1.00]$, $r_a\in[0.502,0.558]$ (and $r_h\in[0.552,0.690]$), so $V/X\approx 0.44\text{–}0.50$ (comparable to the $\sim 0.30$ excess-vibrational fraction inferred experimentally for ortho-terphenyl, salol, and glycerol by Corezzi, Comez, and Fioretto, `arXiv:cond-mat/0211379`). Near-constancy cannot be attributed to $V\ll A$.
2. **At constant density, $-M$ reinforces $(1-r)D$ rather than cancelling it.** Because $\alpha_s<0$, $M_h<0$ and therefore $-M_h>0$ adds to $(1-r_a)D_{\mathrm{IS}}>0$. In the purely harmonic budget ($B=0$), the two terms reinforce across the whole window, driving $r_h$ monotonically upward by $\Delta r_h=+0.1387$ ($22.01\%$ relative spread).
3. **Anharmonic intrabasin heat-capacity contrast $B_a>0$ cancels $(1-r_a)D-M$ and stabilizes the ratio.** Both dense constant-volume crystal phases exhibit negative quartic anharmonic heat capacity ($c_{\mathrm{anh},x}<0$), while the supercooled liquid gains positive anharmonic heat capacity with increasing $T$. Thus $B_a=c_{\mathrm{anh}}^{\mathrm{liq}}-c_{\mathrm{anh},x}$ grows from $+0.168$ ($T=0.50$) to $+0.450$ ($T=1.00$). The negative term $-r_a B_a$ (from $-0.084$ to $-0.237$) cancels $(1-r_a)D_{\mathrm{IS}}-M_h>0$, changing $\dot r_{\mathrm{id}}$ from positive below $T\approx 0.65$ to slightly negative above $T\approx 0.70$, producing a broad plateau $r_a\approx 0.53\text{–}0.56$. Integrating the identity using the Gaussian-PEL fits ($D=0.0891/T^2$, $M=-0.0585/T$) gives $\int_{\ln 0.50}^{\ln 1.00}\dot r_{\mathrm{PEL}}\,d\ln T=+0.0144$, agreeing with the observed net drift $\Delta r_a=+0.0260$ (versus $+0.1387$ when $B$ is omitted).

By contrast, as noted by Sastry (2001), **constant-pressure** liquids expand upon heating so that higher-energy basins are softer ($\alpha_s>0$, hence $M>0$). In that experimental regime $-M<0$ already opposes $(1-r)D>0$ even in the harmonic limit. The same identity therefore unifies both regimes: near-constancy occurs because the competing terms in $(1-r)D-M-rB$ cancel—via $B>0$ in constant-density `KA80:20`, and with help from $M>0$ in expanding isobaric glass formers.

### Minimax error in decades

| Decomposition | Window | $r$ range | Spread | $k_{\mathrm{opt}}$ | $\delta_*(C/\ln 10=1)$ | $\delta_*(y_{\max}=15)$ |
|---|---|---:|---:|---:|---:|---:|
| Harmonic ($B=0$) | $[0.50,1.00]$ | $[0.5516,0.6904]$ | 22.01% | 0.5881 | 0.25080 | 0.930 dec |
| Harmonic ($B=0$) | $[0.55,1.00]$ | $[0.5923,0.6904]$ | 15.10% | 0.6219 | 0.15272 | 0.712 dec |
| Harmonic ($B=0$) | $[0.50,0.80]$ | $[0.5516,0.6747]$ | 20.06% | 0.5881 | 0.25080 | 0.930 dec |
| Anharmonic `deg2` (primary) | $[0.50,1.00]$ | $[0.5020,0.5581]$ | 10.43% | 0.5210 | 0.13349 | 0.546 dec |
| Anharmonic `deg2` (primary) | $[0.55,1.00]$ | $[0.5280,0.5581]$ | 5.52% | 0.5406 | 0.05680 | 0.289 dec |
| Anharmonic `deg2` (primary) | $[0.50,0.80]$ | $[0.5020,0.5581]$ | 10.44% | 0.5210 | 0.13349 | 0.546 dec |
| Anharmonic `deg3` (sensitivity) | $[0.50,1.00]$ | $[0.6047,0.6313]$ | 4.28% | 0.6208 | 0.03662 | 0.183 dec |
| Anharmonic `deg3` (sensitivity) | $[0.55,1.00]$ | $[0.6047,0.6313]$ | 4.28% | 0.6221 | 0.03211 | 0.193 dec |
| Anharmonic `deg3` (sensitivity) | $[0.50,0.80]$ | $[0.6132,0.6313]$ | 2.89% | 0.6208 | 0.03662 | 0.183 dec |
| Pressure-matched `deg2` (sens.) | $[0.50,1.00]$ | $[0.5053,0.5451]$ | 7.48% | 0.5288 | 0.06921 | 0.283 dec |
| Pressure-matched `deg2` (sens.) | $[0.55,1.00]$ | $[0.5053,0.5451]$ | 7.46% | 0.5303 | 0.06194 | 0.315 dec |
| Pressure-matched `deg2` (sens.) | $[0.50,0.80]$ | $[0.5188,0.5451]$ | 4.89% | 0.5288 | 0.06921 | 0.283 dec |

Omitting $B$ leaves a $0.930$-decade minimax error when rescaled to $y_{\max}=15$ decades; including $B$ cuts the spread by more than half across $[0.50,1.00]$ ($0.546$ dec primary `deg2`, $0.283$ dec pressure-matched `deg2`, $0.183$ dec `deg3`), and to $0.289$ dec ($5.52\%$ spread) on the diffusive supercooled window $[0.55,1.00]$.

### Scope and caveats

The simulation uses a shifted-force cutoff ($r_c=2.5\sigma_{\alpha\beta}$), $N=250$, and equilibrium liquid temperatures $T\in[0.50,1.00]$ above the mode-coupling crossover; quantitative values shift slightly with cutoff choice, system size, and the functional form used to extrapolate $e_{\mathrm{anh}}^{\mathrm{liq}}(T)$ to $T=0$ (`deg2` vs. `deg3`, which shifts the level of $r$ between $\sim 0.53$ and $\sim 0.62$ without changing the cancellation mechanism). The qualitative mechanism is robust across all three sensitivity checks.
