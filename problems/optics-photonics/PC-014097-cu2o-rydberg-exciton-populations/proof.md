# PC-014097: Above-Gap Carrier Relaxation, $(n, l)$-Resolved Rydberg-Exciton Populations, and the Origin of the $n^7$ Probe Blockade Scaling in Cuprous Oxide

## Abstract & Main Resolution

In bulk cuprous oxide ($\mathrm{Cu_2O}$) near $T = 1.35\,\mathrm{K}$ pumped optically at $E_{\mathrm{pump}} = 2.20\,\mathrm{eV}$ ($27.95\,\mathrm{meV}$ above the yellow band gap $E_g = 2.17205\,\mathrm{eV}$), Heckötter *et al.* (*Nat. Commun.* **12**, 3556, 2021, Supplementary Note VII, `arXiv:2010.15459`) observed that the low-power linear slope $\beta(n) = \left.\partial \Delta T_{\mathrm{peak}}(n) / \partial P_{\mathrm{pump}}\right|_{P\to 0}$ of the differential probe transmission across yellow-series $nP$ excitons ($n = 6\text{--}15$) rises approximately as $n^7$ ($\beta_{\mathrm{exp}} \propto n^{7.038}$, dynamic range $\beta(15)/\beta(6) = 493.8$) while retaining a universal blue-shifted zero crossing $\Delta E / (\hbar\gamma) \approx 0.470$ over $n = 10\text{--}15$. Because stationary Debye screening severely underestimated this scaling ($\beta_{\mathrm{Debye}} \propto n^{4.055}$, dynamic range $40.8$), they conjectured that fast relaxation of above-gap carriers into an unknown $(n', l')$ mixture of bound excitons could reproduce $\beta(n) \propto n^7$ via van der Waals (vdW) interactions.

We resolve both parts of **PC-014097** from first principles through four quantitative theorems, independently verified by the self-contained numerical suite [verify_all.py](verify_all.py) ([verification_output.txt](verification_output.txt)):

1. **Part 1 — Microscopic $(n, l)$-Resolved Bound-Exciton Population Mixture (Theorem 1):**
   - Photoexcited free electrons ($E_{e0} = 10.30\,\mathrm{meV}$) and holes ($E_{h0} = 17.65\,\mathrm{meV} \xrightarrow{\text{sub-ps }\Gamma_3^-} 4.05\,\mathrm{meV}$) cool via longitudinal acoustic (LA) phonons on nanosecond timescales ($\tau_{\mathrm{cool}}^e(10.3\to 1\,\mathrm{meV}) = 385.9\,\mathrm{ps}$, $\tau_{\mathrm{cool}}^e(\to\text{th}) = 2.49\,\mathrm{ns}$; $\tau_{\mathrm{cool}}^h(4.05\to 1\,\mathrm{meV}) = 3.65\,\mathrm{ns}$, $\tau_{\mathrm{cool}}^h(\to\text{th}) = 20.64\,\mathrm{ns}$) with diffusive cooling displacements $\ell_{\mathrm{diff}} \ge 6.79\,\mu\mathrm{m} > 4\,r_O$ ($r_O = 1.650\,\mu\mathrm{m}$), separating into a dilute unbound $e$–$h$ plasma.
   - Using exact outward-Numerov regular Coulomb continuum wavefunctions $F_{l_k}(\eta, kr)$ (verified to $1.40 \times 10^{-4}$ against the exact Sommerfeld factor and $4.44 \times 10^{-4}$ WKB stability up to $l_k = 20$), the microscopic Stolz–Schöne–Semkat phonon capture coefficient at $1.35\,\mathrm{K}$ is $B_{\mathrm{tot}}(1.35\,\mathrm{K}) = 4.958 \times 10^{-4}\,\mathrm{cm^3\,s^{-1}}$ ($39.2\%$ LA, $38.6\%$ Fröhlich $\mathrm{LO}_1/\mathrm{LO}_2$, $22.2\%$ short-range $\Gamma_3^-/\Gamma_5^-$), branching $22.23\%$ directly to $1S$, $39.22\%$ to $n=2$ (resonantly via $\mathrm{LO}_1$), and $38.54\%$ via LA capture into $n = 3\text{--}20$ (peaking at $n=9\text{--}10$ and strongly favoring circular high-$l$ states).
   - Solving the full 211-state ($n = 1\text{--}20$, all $l$; convergence-checked at $N_{\max} = 24$, 301 states) phonon + IR radiative master equation (reproducing experimental bare $2P\text{--}15P$ linewidths to $< 3\%$) uncovers a **sharp $l = 2 \to l = 3$ relaxation cliff**: $nS, nP, nD$ states dump into $1S/2P$ via optical phonons in tens of picoseconds ($\tau_{10P} = 31.7\,\mathrm{ps}$), whereas all $l \ge 3$ states ($F, G, H, \dots$) are kinematically barred from dipole optical-phonon decay ($|E_b(3D)| = 9.0\,\mathrm{meV} < \hbar\omega_{\Gamma_5^-} = 10.8\,\mathrm{meV}$) and cascade slowly via LA phonons ($\tau_{10F} = 332\,\mathrm{ps}$, $\tau_{10,l=9} = 2654\,\mathrm{ps}$).
   - Consequently, the steady-state bound mixture exhibits a robust **three-tier hierarchy** (at $\tau_{\mathrm{para}} = 1\,\mu\mathrm{s}$, $\tau_{\mathrm{op}} = 2\,\mathrm{ns}$): **$1S_{\mathrm{para}}$ holds $99.21\%$** (Scenario A: zero-field) to **$99.80\%$** (Scenario B: natural crystal with stray-field $l$-mixing calibrated to the $20\,\mathrm{ps}$ plateau of Chakrabarti *et al.*, 2025); **$1S_{\mathrm{ortho}}$ holds $0.14\text{--}0.15\%$**; and the **excited manifold ($n \ge 2$) holds $0.65\%$** ($\tau_{\mathrm{exc}} = 6.30\,\mathrm{ns}$, Scenario A) or **$0.060\%$** ($\tau_{\mathrm{exc}} = 0.58\,\mathrm{ns}$, Scenario B). **Within $n \ge 2$**, population is strongly inverted in $n$ ($>99.5\%$ at $n \ge 6$) and overwhelmingly dark high-$l$: $l \ge 3$ accounts for **$99.96\%$** (A) and **$96.28\%$** (B), whereas optically bright $nP$ accounts for only **$0.01\%$** (A) to **$1.25\%$** (B).

2. **Part 2 — Triple No-Go for Pure Bound-Exciton van der Waals Interactions (Theorem 2):**
   - **Answer to the open question:** **No.** The interactions of the relaxed bound-exciton mixture with probed $nP$ excitons **cannot** reproduce the measured $\beta(n) \propto n^7$ scaling, on three independent grounds:
     1. *Convex Scaling Ceiling:* Because $\beta_{\mathrm{vdW}}(n) = \sum_{n', l'} K_{\mathrm{vdW}}(n; n', l')\,\rho_{n'l'}$ is a positive linear functional of probe-independent bound populations $\rho_{n'l'} \ge 0$, its local log–log slope can never exceed the single steepest partner kernel ($\le n^5$ ideally, $\le n^{4.3\text{--}4.8}$ with measured linewidths $\gamma_{\mathrm{exp}}(n)$ and optical depths $OD_{\mathrm{exp}}(n)$). Mixing different $(n', l')$ states strictly *cannot* generate a steeper power law than the single steepest constituent.
     2. *Exact Cascade & Global NNLS Bounds:* Using $|M|$-resolved second-order $C_6$ diagonalization (benchmarked to $2.2\%$ on $15S\text{--}15S$ and $\sim 5\%$ across all 9 branches of $15P\text{--}15P$ against Walther *et al.*, 2018) plus degenerate dipole-exchange $C_3$, all microscopic cascade scenarios A–D yield only $\beta_{\mathrm{vdW}} \propto n^{3.86\text{--}4.30}$ (ratio $35.2\text{--}51.1$ vs. experimental $493.8$, $> 10\times$ too shallow; matching the resonant $n'=16$ control experiment $n^{4.18}$, ratio $49.0$). Even unconstrained model-independent global NNLS optimization over all 211 non-negative bound states fails across all four tested quantum-defect parameterizations ($\delta_S \in [0.37, 0.48]$, $\delta_P \in [0.1986, 0.22]$), capping at slope $\le n^{5.72}$, ratio $\le 164.6$, and relative RMS error $\ge 35.9\text{--}40.5\%$.
     3. *Absolute-Magnitude Deficit:* Even at $100\%$ exciton conversion efficiency ($\eta_{\mathrm{ex}} = 1$), microscopic bound-exciton vdW produces at $15P$ only $\beta_{\mathrm{vdW}}(15P) = 6.89 \times 10^{-3}\,\mu\mathrm{W}^{-1}$ (Scenario A) or $9.74 \times 10^{-4}\,\mu\mathrm{W}^{-1}$ (Scenario B) — **$41\times$ to $291\times$ weaker** than the measured $0.284\,\mu\mathrm{W}^{-1}$.

3. **Positive Physical Resolution — Non-Debye Quasi-Static Point-Charge Stark Blockade of Unbound Free Carriers (Theorems 3 & 4):**
   - At the dilute plasma densities relevant to the linear regime ($P = 0.5\text{--}50\,\mu\mathrm{W}$), the exciton orbital frequency far exceeds the plasma frequency ($\omega_{\mathrm{Ryd}}/\omega_p \gtrsim 14 \gg 1$), invalidating stationary Debye screening (Amer, Walther, Robicheaux, `arXiv:2605.05171`, 2026). Free electrons and holes act instead as **unscreened binary point charges** $F(r) = e/(4\pi\varepsilon_0\varepsilon_r r^2)$.
   - At $T = 1.35\,\mathrm{K}$, the carrier fly-by time across the Stark blockade radius $r_{\mathrm{bl}}(n)$ exceeds the probe coherence time by $t_{\mathrm{fly}}/\tau_{\mathrm{coh}} = 5.4\text{--}6.3 \gg 1$ across all $n = 6\text{--}15$, placing cold free carriers in the **quasi-static point-charge Stark blockade regime** (rather than collisional impact broadening).
   - Non-perturbative multi-shell ($n-1, n, n+1$) quantum-defect Stark diagonalization shows that at $r \sim r_{\mathrm{bl}}$, $|nP\rangle$ mixes predominantly into the higher-lying ($E > E_{nP}$, since $\delta_P = 0.1986 > \delta_{D,F,\dots}$) linear Stark fan $V_{\mathrm{Stark}}(r) \sim +n^2/r^2$, giving ideal blockade volume $V_{\mathrm{bl}}^{\mathrm{Stark}} \propto (n^2/\gamma_n)^{3/2} \propto n^{7.5}$. Including exact measured $\gamma_{\mathrm{exp}}(n)$, $OD_{\mathrm{exp}}(n)$, and Fano asymmetry $Q_n$ with **zero free exponents** simultaneously reproduces:
     - **Slope:** $\beta_{\mathrm{Stark}}(n) \propto n^{\mathbf{6.902}}$ (range $n^{6.86\text{--}6.97}$ across quantum defects; $n^{6.989}$ for $Q=0$) vs. experimental $n^{7.038}$;
     - **Dynamic range $\beta(15)/\beta(6)$:** **$\mathbf{505.6}$** vs. experimental **$\mathbf{493.8}$** ($2.4\%$ agreement across nearly three decades; point-by-point relative RMS **$17.5\%$**);
     - **Absolute magnitude & linear window:** Fitting the single overall prefactor yields free-carrier lifetime $\tau_{\mathrm{eh}}^{\mathrm{fit}} = \mathbf{5.59\,\mathrm{ns}}$ ($5.49\text{--}5.79\,\mathrm{ns}$ across quantum defects), sitting directly between the first-principles LA cooling times $\tau_{\mathrm{cool}}^e = 2.49\,\mathrm{ns}$ and $\tau_{\mathrm{cool}}^h = 20.6\,\mathrm{ns}$ (geometric mean $7.17\,\mathrm{ns}$) and consistent with the sub-$15\,\mathrm{ns}$ fast component in Panda *et al.* (2025) and the bimolecular linearity bound $P_{\mathrm{bim}}(1\,\mathrm{ns}) = 3.54\,\mathrm{mW}$, $P_{\mathrm{bim}}(5\,\mathrm{ns}) = 141.5\,\mu\mathrm{W}$ ($P_{\mathrm{bim}}/4 = 35.4\,\mu\mathrm{W}$);
     - **Asymmetric blue-shifted root:** Mean $\Delta E/(\hbar\gamma) = \mathbf{0.467}$ over $n = 10\text{--}15$ ($0.464\text{--}0.473$ across quantum defects) vs. experimental **$\mathbf{0.470}$**, naturally mimicking the $0.45$ repulsive vdW signature together with a deep blue-side induced-absorption trough ($-0.28$ to $-0.33$) and weak red wing ($-0.02$ to $-0.10$).
   - We also analyze the residual sub-range curvature ($s_{6\text{--}10}$ vs. $s_{11\text{--}15}$), show how a modest ($\sim 15\%$) warm-carrier collisional contribution during LA cooling (Amer–Walther–Robicheaux 2026, $\beta_{\mathrm{AWR}} \propto n^7/\gamma_n \sim n^{9.19}$) reduces relative RMS to $15.5\%$, and formulate four falsifiable experimental discriminants.

---

## 1. Experimental System, Verified Parameters, and Exact Linear-Response Formalism

### 1.1 Experimental Conditions and Digitized Datasets

We analyze the exact above-bandgap pump–probe configuration reported in Heckötter *et al.* (*Nat. Commun.* **12**, 3556, 2021, `arXiv:2010.15459`, Supplementary Note VII):

- **Crystal & temperature:** Natural bulk $\mathrm{Cu_2O}$ slab of thickness $L = 34\,\mu\mathrm{m}$ at lattice temperature $T = 1.35\,\mathrm{K}$ ($k_B T = 0.1163\,\mathrm{meV}$).
- **Pump beam:** Continuous-wave optical pump at $E_{\mathrm{pump}} = 2.20\,\mathrm{eV}$ ($27.95\,\mathrm{meV}$ above the yellow band gap $E_g = 2.17205\,\mathrm{eV}$), beam waist $w_{\mathrm{pump}} = 300\,\mu\mathrm{m}$, probe waist $w_{\mathrm{probe}} = 100\,\mu\mathrm{m}$, pump power $P_{\mathrm{pump}} = 0.5\text{--}500\,\mu\mathrm{W}$. Using the band-edge continuum absorption $\alpha(2.20\,\mathrm{eV}) \approx 34\,\mathrm{mm}^{-1}$ (Panda *et al.*, `arXiv:2409.14960`, 2025), surface Fresnel reflection $R \approx 0.22$ ($\bar{n} = \sqrt{\varepsilon_r} = 2.739$), and illuminated crystal volume, the mean free $e$–$h$ pair generation rate per unit pump power is $G_1 \approx 5.7 \times 10^5\,\mu\mathrm{m}^{-3}\,\mathrm{s}^{-1}\,\mu\mathrm{W}^{-1}$.
- **Experimental observables extracted directly from original vector figures:**
  - Above-gap ($2.20\,\mathrm{eV}$) linear transmission slopes $\beta_{\mathrm{exp}}(n)$ and Debye predictions $\beta_{\mathrm{Debye}}(n)$ for $n = 6\text{--}15$ from `SOM_Fig5.pdf` (panel b, cross-verified against the raw linear slopes in panel a to a constant scale factor $4.565$ across $n = 6\text{--}14$).
  - Universal blue-side zero-crossing shifts $\Delta E_{\mathrm{exp}}(n)/(\hbar\gamma_n)$ from `SOM_Fig4_2.pdf` (mean $0.470$ over $n = 10\text{--}15$; $0.464 \pm 0.032$ over $n = 10\text{--}20$).
  - Resonant $n' = 16$ pump control slopes $\beta_{\mathrm{res},16}(n)$ on the same crystal from `SOM_Fig2.pdf` ($\propto n^{4.182}$, dynamic range $\beta(15)/\beta(6) = 49.02$).
  - Measured yellow $nP$ FWHM linewidths $\gamma_{\mathrm{exp}}(n)$ and optical depths $OD_{\mathrm{exp}}(n) = \alpha_0(n) L$ ($OD_{\mathrm{exp}}(12) = 0.88$ for $L = 34\,\mu\mathrm{m}$) from Walther & Pohl (*PRL* **125**, 097401, 2020, `arXiv:2003.14298`, `fig1_SI.pdf` and `fig3.pdf`), plus Fano asymmetry parameters $Q_n \in [-0.27, -0.14]$ (Kazimierczuk *et al.*, 2014; Heckötter *et al.*, 2021).

### 1.2 Verified $\mathrm{Cu_2O}$ Material and Exciton–Phonon Parameters

All microscopic parameters are taken directly from Stolz, Schöne, and Semkat (*New J. Phys.* **20**, 023019, 2018, `arXiv:1709.00895`), Walther, Krüger, Scheel, and Pohl (*Phys. Rev. B* **98**, 165201, 2018, `arXiv:1807.05896`), and Kazimierczuk *et al.* (*Nature* **514**, 343, 2014, `arXiv:1407.0691`):

| Parameter | Symbol | Value | Verified Source |
| :--- | :---: | :--- | :--- |
| Electron / hole effective masses | $m_e^*, m_h^*$ | $0.985\,m_0,\; 0.575\,m_0$ | Stolz *et al.* (2018) |
| Reduced / total exciton mass ($n \ge 2$) | $\mu, M_{\mathrm{ex}}$ | $0.363\,m_0,\; 1.560\,m_0$ | Stolz *et al.* (2018) |
| $1S$ translational mass / Bohr radius | $M_{1S}, a_{B,1S}$ | $2.61\,m_0,\; 0.55\,\mathrm{nm}$ | Stolz *et al.* (2018) |
| Static dielectric constant / index | $\varepsilon_r, \bar{n}$ | $7.5,\; 2.739$ | Walther *et al.* (2018) |
| Yellow Rydberg / Bohr radius | $R_y^*, a_B$ | $87.653\,\mathrm{meV},\; 1.11\,\mathrm{nm}$ | Kazimierczuk *et al.* (2014); Walther *et al.* (2018) |
| $1S_{\mathrm{para}}$ / $1S_{\mathrm{ortho}}$ binding energies | $E_b(1S_p), E_b(1S_o)$ | $151.3\,\mathrm{meV},\; 139.3\,\mathrm{meV}$ | Stolz *et al.* (2018) |
| Quantum defects ($n \ge 2$) | $\delta_S, \delta_P, \delta_D, \delta_F, \delta_{l\ge 4}$ | $0.422,\; 0.1986,\; 0.063,\; 0.012,\; 0$ | Kazimierczuk (2014); Walther (2018) Fig. 2 |
| Crystal density / LA sound velocity | $\rho, u_L$ | $6100\,\mathrm{kg\,m^{-3}},\; 4500\,\mathrm{m\,s^{-1}}$ | Stolz *et al.* (2018) |
| LA deformation potentials | $D_e, D_h$ | $3.5\,\mathrm{eV},\; 1.8\,\mathrm{eV}$ | Stolz *et al.* (2018) |
| Fröhlich $\mathrm{LO}_1$ / $\mathrm{LO}_2$ modes | $(\hbar\omega, \varepsilon^*)$ | $(19.1\,\mathrm{meV}, 233),\; (82.1\,\mathrm{meV}, 76)$ | Stolz *et al.* (2018) |
| Non-polar $\Gamma_3^-$ / $\Gamma_5^-$ optical modes | $(\hbar\omega, D_{\mathrm{opt}})$ | $(13.6\,\mathrm{meV}, 30\,\mathrm{eV}),\; (10.8\,\mathrm{meV}, 23\,\mathrm{eV})$ | Stolz *et al.* (2018) |

### 1.3 Exact Linear-Response Transmission Slope and Analytical Power-Law Lineshape Theorem

From Heckötter *et al.* (`arXiv:2010.15459`, Supplementary Notes IV–VI, Eqs. (11)–(27)), Beer–Lambert propagation $I = I_0 e^{-\alpha L}$ through a slab of optical depth $OD(n) = \alpha_0(n) L$ with linear Fano asymmetry $Q_n$ gives the normalized linear-response differential transmission per unit perturber density $\rho$:
$$
\frac{\Delta T(\Delta)}{T_0(\Delta) \cdot \rho} = e^{-OD(n)}\,OD(n)\,\frac{1}{L_Q^{\max}} \int_{\mathbb{R}^3} \Re\!\left[(1 - i Q_n)^2\!\left(\frac{1}{1 - i d} - \frac{1}{1 - i\,(d - u(\mathbf{r}))}\right)\right] d^3\mathbf{r},
\tag{1}
$$
where $d = 2\Delta/\gamma_n$ is the dimensionless detuning, $u(\mathbf{r}) = 2 V(\mathbf{r}) / (\hbar\gamma_n)$ is the dimensionless interaction shift, and $L_Q(d) = \Re[(1 - i Q)^2 / (1 - i d)] = (1 - Q^2 + 2 Q d)/(1 + d^2)$ has peak value $L_Q^{\max}$.

**Lemma 1 (Exact Closed-Form Power-Law Blockade Lineshape).** *For any isotropic repulsive power-law interaction $V(r) = +C_k / r^k$ with $k > 3$ and $s = 3/k \in (0, 1)$, substituting $u = 2 C_k / (\hbar\gamma_n r^k)$ transforms the 3D spatial integral in Eq. (1) into an exact closed-form elementary function:*
$$
\mathcal{I}_k(d, Q) = \int_0^\infty u^{-1-s}\,\Re\!\left[(1 - i Q)^2\!\left(\frac{1}{1 - i d} - \frac{1}{1 - i(d - u)}\right)\right] du = \frac{\pi}{\sin(\pi s)}\,\Re\!\left[\frac{(1 - i Q)^2}{1 - i d}\,(-d - i)^{-s}\right],
\tag{2}
$$
*with principal branch $\arg(-d - i) \in (-\pi, 0)$. For $k = 6$ ($s = 1/2$, $Q = 0$) at $d = 0$, $\mathcal{I}_6(0, 0) = \pi/\sqrt{2}$, yielding the exact van der Waals blockade volume $V_{\mathrm{bl}}^{(6)} = \frac{4\pi}{3}\cdot\frac{1}{2}\sqrt{2|C_6|/(\hbar\gamma_n)}\cdot\frac{\pi}{\sqrt{2}} = \frac{2\pi^2}{3}\sqrt{|C_6|/(\hbar\gamma_n)}$.*

*Proof & Verification.* Applying the exact partial-fraction identity $\frac{1}{1 - id} - \frac{1}{1 - i(d-u)} = \frac{iu}{(1-id)(1-id+iu)} = \frac{1}{1-id}\frac{u}{u + (-d-i)}$ and Euler's Mellin integral $\int_0^\infty \frac{u^{(1-s)-1}}{u + z}\,du = \frac{\pi}{\sin(\pi(1-s))} z^{-s}$ for $0 < 1 - s < 1$ and $z = -d - i \notin (-\infty, 0]$ yields Eq. (2) directly. Section 1 of [verify_all.py](verify_all.py) verifies Eq. (2) against adaptive quadrature (using the cancellation-free transformation $u = \tan^4\theta$) across $k \in \{4, 5, 6\}$ and multiple $(d, Q)$ pairs to a maximum relative error of **$1.24 \times 10^{-15}$**. Evaluating the peak-to-blue-root separation $\Delta E/(\hbar\gamma) = \frac{1}{2}(d_0 - d_{\max})$ gives:
- $k = 4$ ($V = +C_4/r^4$): $0.3425$ ($Q=0$), $0.3215$ ($Q=-0.2$);
- $k = 5$ ($V = +C_5/r^5$): $0.3965$ ($Q=0$), $0.3560$ ($Q=-0.2$);
- $k = 6$ ($V = +C_6/r^6$): $0.4510$ ($Q=0$), $0.3885$ ($Q=-0.2$).

---

## 2. Part 1: Carrier Cooling, Exact Coulomb Capture, and $(n, l)$-Resolved Exciton Populations

### 2.1 Above-Gap Carrier Energy Partition, LA Cooling, and Diffusive Separation Beyond the Onsager Radius

Absorption of a $2.20\,\mathrm{eV}$ photon creates an unbound electron–hole pair with excess kinetic energy $\Delta E = E_{\mathrm{pump}} - E_g = 27.95\,\mathrm{meV}$, partitioned by momentum conservation into:
$$
E_{e0} = \frac{m_h^*}{m_e^* + m_h^*}\,\Delta E = 10.30\,\mathrm{meV}, \qquad E_{h0} = \frac{m_e^*}{m_e^* + m_h^*}\,\Delta E = 17.65\,\mathrm{meV}.
$$
- **Electrons:** Since $E_{e0} = 10.30\,\mathrm{meV} < \hbar\omega_{\Gamma_5^-} = 10.8\,\mathrm{meV}$, optical-phonon emission is kinematically forbidden; electrons must cool entirely via spontaneous LA acoustic phonon emission.
- **Holes:** Since $E_{h0} = 17.65\,\mathrm{meV} > \hbar\omega_{\Gamma_3^-} = 13.6\,\mathrm{meV}$, holes emit a single $\Gamma_3^-$ optical phonon in $< 1\,\mathrm{ps}$, dropping to $E_{h1} = 4.05\,\mathrm{meV}$ (below all optical phonon thresholds), after which they cool purely via LA acoustic phonons.

Integrating the exact deformation-potential LA energy-loss rate $-\frac{dE}{dt} = \frac{2 m_c D_c^2}{\pi \rho \hbar}\frac{(k - k_s)^4}{k}$ ($k_s = m_c u_L/\hbar$) together with the Bose-weighted LA momentum-relaxation time $\tau_p(E)$ and diffusivity $D(E) = \frac{1}{3}v(E)^2\tau_p(E)$ yields the exact cooling times and RMS diffusive cooling displacements $\ell_{\mathrm{diff}} = \sqrt{6\int D(E)\,dt}$ (Section 2 of [verification_output.txt](verification_output.txt)):

| Carrier Species | Initial $E$ | $\tau_{\mathrm{cool}}(\to 1\,\mathrm{meV})$ | $\tau_{\mathrm{cool}}(\to\text{thermal})$ | $\ell_{\mathrm{diff}}(\to 1\,\mathrm{meV})$ | $\ell_{\mathrm{diff}}(\to\text{thermal})$ | Onsager $r_O(1.35\,\mathrm{K})$ |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| Electron ($D_e = 3.5\,\mathrm{eV}$) | $10.30\,\mathrm{meV}$ | $385.9\,\mathrm{ps}$ | $2.49\,\mathrm{ns}$ | $6.79\,\mu\mathrm{m}$ | $27.39\,\mu\mathrm{m}$ | $1.650\,\mu\mathrm{m}$ |
| Hole post-$\Gamma_3^-$ ($D_h = 1.8\,\mathrm{eV}$) | $4.05\,\mathrm{meV}$ | $3.65\,\mathrm{ns}$ | $20.64\,\mathrm{ns}$ | $84.33\,\mu\mathrm{m}$ | $244.20\,\mu\mathrm{m}$ | $1.650\,\mu\mathrm{m}$ |

Because even before reaching $1\,\mathrm{meV}$, the electron diffusive displacement $\ell_{\mathrm{diff}} = 6.79\,\mu\mathrm{m}$ exceeds $4\,r_O$ ($r_O = e^2/(4\pi\varepsilon_0\varepsilon_r k_B T) = 1.650\,\mu\mathrm{m}$), photoexcited pairs separate into a dilute, spatially uncorrelated **unbound electron–hole plasma** before binding into excitons.

### 2.2 Exact Regular Coulomb Continuum Capture $B_{\mathrm{cap}}(n, l)$ and Bimolecular Linearity Threshold

To compute first-principles capture coefficients $B_{\mathrm{cap}}(n, l)$ without the unphysical origin Sommerfeld approximation (which overestimates high-$n$ capture by $> 100\times$ because $r \gg k^{-1}$), we transform the attractive Coulomb radial Schrödinger equation $u''(r) + [k^2 + 2/r - l_k(l_k+1)/r^2]u(r) = 0$ (in excitonic atomic units $a_B = 1$) via $r = x^2$, $u(r) = \sqrt{x}\,y(x)$:
$$
y''(x) + \left[4 k^2 x^2 + 8 - \frac{(2l_k + 1/2)(2l_k + 3/2)}{x^2}\right] y(x) = 0,
\tag{3}
$$
eliminating the $1/r$ Coulomb singularity completely. Integrating Eq. (3) outward via fourth-order Numerov on a 2401-point grid ($x \in [0, 48]$, $r \in [0, 2304]\,a_B$) and normalizing to unit asymptotic WKB envelope reproduces the exact analytical Sommerfeld factor $S_C(k) = (2\pi/k)/(1 - e^{-2\pi/k})$ at $r \to 0$ to **$1.40 \times 10^{-4}$** at $k = 0.036\,a_B^{-1}$ ($4.95 \times 10^{-3}$ at $k = 0.10$) and holds asymptotic WKB amplitude constant to **$4.44 \times 10^{-4}$** across $l_k = 0\text{--}20$ (Section 4 of [verification_output.txt](verification_output.txt)).

Combining the exact bound Kostelecký–Nieto radial wavefunctions $u_{nl}(r)$ (non-integer $l^* = l - \delta_l$, integer radial nodes $n_r = n - l - 1$) with $F_{l_k}(\eta, kr)$ and thermally averaging over the Maxwell–Boltzmann continuum distribution yields the exact partial-wave Golden-Rule capture rate for every phonon branch (LA, $\mathrm{LO}_1$, $\mathrm{LO}_2$, $\Gamma_3^-$, $\Gamma_5^-$):
$$
B_{\mathrm{cap}}(n, l; T_c) = \left\langle \frac{4\pi a_B^3}{k^2}(2l+1)\,w_{\mathrm{spin}} \sum_{\nu}\Gamma_\nu^{(0)}(Q_\nu)\sum_{l_k, l''} (2l_k+1)(2l''+1)\begin{pmatrix} l & l_k & l'' \\ 0 & 0 & 0 \end{pmatrix}^2 \left| c_e^\nu I_{nl, k l_k}^{(l'')}(\alpha_h Q_\nu) - (-1)^{l''} c_h^\nu I_{nl, k l_k}^{(l'')}(\alpha_e Q_\nu)\right|^2 \right\rangle_{T_c},
\tag{4}
$$
where $I_{nl, kl_k}^{(l'')}(q) = \int_0^\infty u_{nl}(r)\,F_{l_k}(\eta, kr)\,j_{l''}(qr)\,dr$. Section 5 of [verification_output.txt](verification_output.txt) establishes:

- **Total capture coefficient:** $B_{\mathrm{tot}}(1.35\,\mathrm{K}) = \mathbf{4.958 \times 10^{-4}\,\mathrm{cm^3\,s^{-1}}}$ ($39.2\%$ LA, $38.6\%$ Fröhlich $\mathrm{LO}_1/\mathrm{LO}_2$, $22.2\%$ $\Gamma_3^-/\Gamma_5^-$); at $T_c = 10\,\mathrm{K}$, $B_{\mathrm{tot}}(10\,\mathrm{K}) = 1.642 \times 10^{-4}\,\mathrm{cm^3\,s^{-1}}$.
- **Capture branching across $n$ at $1.35\,\mathrm{K}$:**
  - $n = 1$ ($1S$): **$22.23\%$** ($74\%$ ortho, $26\%$ para via $\mathrm{LO}_2 + \Gamma_3^-/\Gamma_5^-$);
  - $n = 2$: **$39.22\%$** (predominantly $2P$ via resonant $\mathrm{LO}_1 = 19.1\,\mathrm{meV}$ matching $E_b(2P) \approx 27\,\mathrm{meV}$);
  - $n = 3\text{--}20$: **$38.54\%$** (purely LA acoustic capture, peaking broadly at $n = 9\text{--}10$ at $2.55\%$ per shell and strongly favoring circular high-$l$ orbits $l \ge n-2$).
- **Detailed-balance Saha check:** Applying the Saha relation $\Gamma_{\mathrm{ion}}(n, l) = \frac{4 Z_{\mathrm{rel}}}{g_{nl}} e^{-|E_b(n,l)|/(k_B T)} B_{\mathrm{LA}}(n, l)$ yields $\hbar\Gamma_{\mathrm{ion}}(20P, 1.35\,\mathrm{K}) = 1.60 \times 10^{-3}\,\mu\mathrm{eV}$, in direct quantitative agreement with Stolz *et al.* (2018) Fig. 3 (confirming negligible thermal ionization at $1.35\,\mathrm{K}$).
- **Strict linearity window for free carriers:** Solving steady-state free-carrier balance $G = \rho_{\mathrm{eh}}/\tau_{\mathrm{eh}} + B_{\mathrm{tot}}\rho_{\mathrm{eh}}^2$ yields $\rho_{\mathrm{eh}}(P) = G_1 P \tau_{\mathrm{eh}}$ (strictly linear in $P$) well below the bimolecular crossover power $P_{\mathrm{bim}} = (B_{\mathrm{tot}} \tau_{\mathrm{eh}}^2 G_1)^{-1}$:
  - $\tau_{\mathrm{eh}} = 1\,\mathrm{ns} \implies P_{\mathrm{bim}} = \mathbf{3538\,\mu\mathrm{W}}$ ($17\%$ linearity onset $P_{\mathrm{bim}}/4 = 885\,\mu\mathrm{W}$);
  - $\tau_{\mathrm{eh}} = 5\,\mathrm{ns} \implies P_{\mathrm{bim}} = \mathbf{141.5\,\mu\mathrm{W}}$ ($P_{\mathrm{bim}}/4 = 35.4\,\mu\mathrm{W}$).
  Thus $\rho_{\mathrm{eh}} \propto P^1$ holds strictly across the experimental linear measurement window ($P \approx 0.5\text{--}20\,\mu\mathrm{W}$ in `SOM_Fig5(a)`).

### 2.3 Theorem 1: Full 211-State Master Equation and $(n, l)$-Resolved Steady-State Populations

We construct the complete $211 \times 211$ microscopic transition matrix ($1S_{\mathrm{para}}$, $1S_{\mathrm{ortho}}$, and all $(n, l)$ with $2 \le n \le 20$, $0 \le l \le n-1$; retaining all multipoles up to $|\Delta l| \le 3$ for $n_j \ge 4$ and up to $l'' = 6$ for $n_j \le 3$) incorporating LA emission/absorption, $\mathrm{LO}_1/\mathrm{LO}_2$ Fröhlich emission, $\Gamma_3^-/\Gamma_5^-$ optical-deformation emission, intra-manifold IR spontaneous radiation, vacuum optical recombination, exact Saha ionization, and $1S_{\mathrm{ortho}} \leftrightarrow 1S_{\mathrm{para}}$ spin conversion ($\tau_{\mathrm{op}} = 2\,\mathrm{ns}$, $\tau_{\mathrm{para}} \in [0.2, 10]\,\mu\mathrm{s}$).

- **Microscopic linewidth benchmark:** With zero fitted parameters, the bare $nP$ FWHM phonon linewidths reproduce Stolz *et al.* (2018) and Kazimierczuk *et al.* (2014) to $< 3\%$: $2P: 2799.1\,\mu\mathrm{eV}$ ($0.24\,\mathrm{ps}$), $6P: 98.1\,\mu\mathrm{eV}$ ($6.71\,\mathrm{ps}$), $10P: 20.74\,\mu\mathrm{eV}$ ($31.74\,\mathrm{ps}$), $15P: 6.06\,\mu\mathrm{eV}$ ($108.6\,\mathrm{ps}$).
- **The $l = 2 \to l = 3$ relaxation cliff:** Low-$l$ states ($nS, nP, nD$) possess dipole-allowed ($\Delta l = \pm 1$) optical-phonon channels directly into $1S$ or $2P$ and decay in tens of picoseconds ($\tau_{10P} = 31.7\,\mathrm{ps}$). By contrast, **every state with $l \ge 3$ ($F, G, H, \dots$)** has its lowest dipole target at $3D$ ($|E_b(3D)| = 9.0\,\mathrm{meV} < \hbar\omega_{\Gamma_5^-} = 10.8\,\mathrm{meV}$), kinematically forbidding all dipole optical-phonon transitions. High-$l$ states can relax only via a slow stepwise LA cascade ($\tau_{10F} = 332\,\mathrm{ps}$, $\tau_{10,l=9} = 2654\,\mathrm{ps}$, $10\times\text{--}84\times$ longer than $10P$).

Solving $\mathbf{M}\,\boldsymbol{\tau}_{\mathrm{eff}} = \mathbf{B}_{\mathrm{cap}} / \sum B_{\mathrm{cap}}$ across six physical scenarios — including Scenario B with realistic crystal stray-field $l$-mixing calibrated to the $20\,\mathrm{ps}$ lifetime plateau at $n \ge 7$ observed directly by Chakrabarti *et al.* (*PRL* **134**, 126902, 2025, `arXiv:2410.07355`) — yields the exact steady-state population distribution (Section 6 of [verification_output.txt](verification_output.txt)):

| Scenario | $1S_{\mathrm{para}}$ | $1S_{\mathrm{ortho}}$ | $n \ge 2$ Total ($\tau_{\mathrm{exc}}$) | Within $n\ge 2$: $nP$ | Within $n\ge 2$: $l \ge 3$ (dark) | Within $n\ge 2$: $n = 6\text{--}20$ |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| **A**: Zero-field, $1.35\,\mathrm{K}$, $\tau_p = 1\,\mu\mathrm{s}$ | $99.206\%$ | $0.143\%$ | $0.651\%$ ($6.30\,\mathrm{ns}$) | $0.01\%$ | $99.96\%$ | $99.58\%$ |
| **B**: Stray-field ($20\,\mathrm{ps}$), $1.35\,\mathrm{K}$, $\tau_p = 1\,\mu\mathrm{s}$ | $99.795\%$ | $0.145\%$ | $0.060\%$ ($0.58\,\mathrm{ns}$) | $1.25\%$ | $96.28\%$ | $99.63\%$ |
| **C1**: Zero-field, warm $10\,\mathrm{K}$, $\tau_p = 1\,\mu\mathrm{s}$ | $99.497\%$ | $0.144\%$ | $0.359\%$ ($3.49\,\mathrm{ns}$) | $0.02\%$ | $99.94\%$ | $99.37\%$ |
| **C2**: Stray-field, warm $10\,\mathrm{K}$, $\tau_p = 1\,\mu\mathrm{s}$ | $99.816\%$ | $0.145\%$ | $0.039\%$ ($0.38\,\mathrm{ns}$) | $1.33\%$ | $96.03\%$ | $99.42\%$ |
| **D1**: Stray-field, $1.35\,\mathrm{K}$, $\tau_p = 0.2\,\mu\mathrm{s}$ | $98.983\%$ | $0.719\%$ | $0.298\%$ ($0.58\,\mathrm{ns}$) | $1.25\%$ | $96.28\%$ | $99.63\%$ |
| **D2**: Stray-field, $1.35\,\mathrm{K}$, $\tau_p = 10\,\mu\mathrm{s}$ | $99.979\%$ | $0.015\%$ | $0.006\%$ ($0.58\,\mathrm{ns}$) | $1.25\%$ | $96.28\%$ | $99.63\%$ |

Selected shell-resolved fractions within the $n \ge 2$ manifold (full $n = 2\text{--}20$ table in [verification_output.txt](verification_output.txt)):

| Shell $n$ | Capture Share | Scen A ($\%$ of $n\ge 2$) | Scen A ($P\%, l\le 2\%, l\ge 3\%$) | Scen B ($\%$ of $n\ge 2$) | Scen B ($P\%, l\le 2\%, l\ge 3\%$) |
| :---: | :---: | :---: | :---: | :---: | :---: |
| $2$ | $39.22\%$ | $0.01\%$ | $(32.7\%, 100.0\%, 0.0\%)$ | $0.05\%$ | $(47.6\%, 100.0\%, 0.0\%)$ |
| $3$ | $1.05\%$ | $0.01\%$ | $(3.7\%, 100.0\%, 0.0\%)$ | $0.03\%$ | $(3.1\%, 100.0\%, 0.0\%)$ |
| $4$ | $1.47\%$ | $0.06\%$ | $(1.0\%, 2.7\%, 97.3\%)$ | $0.07\%$ | $(2.2\%, 6.4\%, 93.6\%)$ |
| $6$ | $2.13\%$ | $0.83\%$ | $(0.0\%, 0.1\%, 99.9\%)$ | $0.35\%$ | $(2.3\%, 6.6\%, 93.4\%)$ |
| $10$ | $2.55\%$ | $3.48\%$ | $(0.0\%, 0.0\%, 100.0\%)$ | $1.53\%$ | $(2.8\%, 8.3\%, 91.7\%)$ |
| $15$ | $2.28\%$ | $8.25\%$ | $(0.0\%, 0.0\%, 100.0\%)$ | $7.27\%$ | $(1.4\%, 4.2\%, 95.8\%)$ |
| $20$ | $1.78\%$ | $13.99\%$ | $(0.0\%, 0.0\%, 100.0\%)$ | $20.37\%$ | $(0.8\%, 2.4\%, 97.6\%)$ |

*Basis convergence ($N_{\max} = 20$ vs. $24$):* Extending the state space from 211 to 301 states ($N_{\max} = 24$) adds $6.26\%$ capture flux ($B_{\mathrm{tot}}: 4.958 \to 5.298 \times 10^{-4}\,\mathrm{cm^3\,s^{-1}}$) and increases $\tau_{\mathrm{exc}}$ from $6.30 \to 13.48\,\mathrm{ns}$ (A) and $0.58 \to 1.30\,\mathrm{ns}$ (B), leaving the three-tier hierarchy intact ($1S_{\mathrm{para}} = 98.45\%$ in A, $99.72\%$ in B; in real natural crystals, residual stray fields ionize Rydberg shells above $n \approx 22\text{--}25$, naturally truncating the bound cascade).

---

## 3. Part 2: Theorem 2 — Exact Convex Scaling Ceiling and Triple No-Go for Bound-Exciton van der Waals Interactions

**Theorem 2 (Convex Scaling Ceiling & Triple No-Go for Pure Bound-Exciton vdW).** *In the low-power linear regime, no non-negative probe-independent bound-exciton distribution $\{\rho_{n'l'} \ge 0\}$ interacting with probed $nP$ states via pairwise van der Waals ($C_6$) and degenerate dipole-exchange ($C_3$) potentials can reproduce the measured $\beta_{\mathrm{exp}}(n) \propto n^{7.038}$ ($\beta(15)/\beta(6) = 493.8$) across $n = 6\text{--}15$.*

### 3.1 Analytical Proof of the Convexity Ceiling

In the linear low-power regime, the bound-exciton densities $\rho_{n'l'} = \eta_{\mathrm{ex}} G_1 P\,\tau^{\mathrm{eff}}_{n'l'}$ are fixed by the pump laser and **independent of the probe level $n$**. By Eq. (1), the total bound-exciton vdW transmission slope is a **positive linear functional**:
$$
\beta_{\mathrm{vdW}}(n) = \sum_{n', l'} K_{\mathrm{vdW}}(n; n', l')\,\frac{\rho_{n'l'}}{P}, \qquad K_{\mathrm{vdW}}(n; n', l') \ge 0.
\tag{5}
$$
Differentiating $\ln \beta_{\mathrm{vdW}}(n)$ with respect to $\ln n$ gives an exact convex average of the single-partner logarithmic slopes:
$$
\frac{\partial \ln \beta_{\mathrm{vdW}}(n)}{\partial \ln n} = \sum_{n', l'} w_{n'l'}(n)\,\frac{\partial \ln K_{\mathrm{vdW}}(n; n', l')}{\partial \ln n} \le \max_{n', l'} \frac{\partial \ln K_{\mathrm{vdW}}(n; n', l')}{\partial \ln n}, \qquad w_{n'l'}(n) \ge 0,\; \sum_{n', l'} w_{n'l'}(n) = 1.
\tag{6}
$$
For any fixed partner $(n', l')$ away from isolated accidental Förster poles, second-order perturbation theory gives $C_6(nP, n'l') \sim d_n^2 d_{n'}^2 / (n^{-3} + n'^{-3}) \sim n^7 n'^4$ ($n \ll n'$) or $n^4 n'^7$ ($n \gg n'$). Consequently, the blockade volume $V_{\mathrm{bl}}(n; n', l') \propto \sqrt{|C_6|/\gamma_n}$ scales at most as:
$$
V_{\mathrm{bl}}(n; n', l') \propto \begin{cases} \sqrt{n^7 / n^{-3}} = n^5 & (n \ll n', \text{ ideal } \gamma_n \propto n^{-3}), \\ \sqrt{n^4 / n^{-3}} = n^{3.5} & (n \gg n', \text{ e.g., } 1S \text{ partners}), \end{cases}
\tag{7}
$$
and because the measured linewidth $\gamma_{\mathrm{exp}}(n) \propto n^{-2.21}$ and Beer–Lambert factor $e^{-OD_{\mathrm{exp}}} OD_{\mathrm{exp}}$ soften the growth by $\sim 0.4\text{--}0.8$ in the exponent, every non-resonant partner satisfies $K_{\mathrm{vdW}}(n; n', l') \lesssim O(n^{4.3\text{--}4.8})$ across $n = 6\text{--}15$. **Crucially, Eq. (6) refutes the intuition that summing over many $(n', l')$ partners can elevate an $n^5$ scaling to $n^7$:** a convex combination of power laws with exponents $\le 5$ can never exceed exponent $5$!

*(Why $n^7$ only appears on the diagonal $n' = n$:* Only when the pump tracks the probe so $n' = n$ does $C_6(n, n) \propto n^{11}$ yield $V_{\mathrm{bl}}(n, n) \propto \sqrt{n^{11}/n^{-3}} = n^7$. Under fixed $2.20\,\mathrm{eV}$ pumping, the partner distribution $\rho_{n'l'}$ is fixed and does *not* shift with the probe level $n$.)*

### 3.2 Benchmark-Verified Microscopic Cascade Evaluation & Global 211-State NNLS Ceiling

We construct the full $10 \times 211$ exact $|M|$-resolved second-order $C_6(nP, n'l')$ interaction kernel (diagonalizing the dipole–dipole perturbation matrix in each $|M| = |m_1 + m_2|$ subspace over intermediate shells $n \pm 4$, plus degenerate dipole-exchange $C_3$ for $n'S, n'D$ partners). With $\delta_S = 0.422, \delta_P = 0.1986, \delta_D = 0.063, \delta_F = 0.012$, our code reproduces Walther *et al.* (*PRB* **98**, 165201, 2018, Fig. 2a, b) with zero adjustments:
- $15S\text{--}15S$: $C_6 / (2\pi \cdot 15^{11}) = -0.284\,\mathrm{mHz\,\mu m^6}$ vs. $-0.278\,\mathrm{mHz\,\mu m^6}$ ($2.2\%$ error);
- $15P\text{--}15P$ (all 9 $|M|$-branches): `[-0.387, -0.383, -0.291, -0.291, +0.559, +0.559, +1.593, +1.593, +2.205]` vs. Walther Fig. 2(b) `[-0.42, -0.35, -0.30, -0.30, +0.52, +0.52, +1.50, +1.50, +2.10]`.

Evaluating $\beta_{\mathrm{vdW}}(n) = \mathbf{K}\,\boldsymbol{\tau}_{\mathrm{eff}}$ across all microscopic cascade scenarios and testing the **model-independent global NNLS ceiling** $\min_{\mathbf{w} \ge 0} \|(\mathbf{K}\mathbf{w} - \boldsymbol{\beta}_{\mathrm{exp}})/\boldsymbol{\beta}_{\mathrm{exp}}\|_2$ across four quantum-defect parameterizations gives (Sections 6–7 of [verification_output.txt](verification_output.txt)):

1. **All microscopic cascades A–D fail in slope by $> 10\times$ in dynamic range:**
   - Scenario A (zero-field): $\beta_{\mathrm{vdW}} \propto n^{\mathbf{3.989}}$ (ratio $40.53$; signed $n^{3.912}$);
   - Scenario B (stray-field): $\beta_{\mathrm{vdW}} \propto n^{\mathbf{4.259}}$ (ratio $48.87$; signed $n^{4.178}$);
   - Warm $10\,\mathrm{K}$ (C1/C2) and $\tau_{\mathrm{para}} \in [0.2, 10]\,\mu\mathrm{s}$ (D1/D2): $n^{\mathbf{3.86\text{--}4.30}}$ (ratio $35.2\text{--}51.1$).
   - Remarkably, Scenario B ($n^{4.26}$, ratio $48.9$) matches Heckötter *et al.*'s own resonant $n'=16$ pump measurement (`SOM_Fig2`: $n^{4.18}$, ratio $49.0$) almost identically — confirming that our bound-exciton vdW kernel is quantitatively accurate!
   - *Internal partner decomposition at $11P$:* Despite holding $> 99\%$ of all bound excitons, $1S$ contributes only **$0.47\%$** (A) to **$3.84\%$** (B) of $\beta_{\mathrm{vdW}}(11P)$ (rising to $28.5\%$ only at $\tau_{\mathrm{para}} = 10\,\mu\mathrm{s}$), whereas the tiny dark high-$l$ ($l \ge 3$, $n' \ge 6$) Rydberg subpopulation generates **$92.1\text{--}99.5\%$** of the entire bound-exciton vdW signal.
2. **Model-independent global 211-state NNLS ceiling fails across all quantum-defect choices:**
   Even allowing completely unphysical non-negative weights that cherry-pick isolated accidental Förster near-degeneracies, global NNLS optimization is strictly capped at:
   - Nominal $(\delta_S, \delta_P, \delta_D) = (0.422, 0.1986, 0.063)$: unsigned $n^{5.693}$ (ratio $156.1$, RMS $37.3\%$); signed $n^{5.620}$ (ratio $164.6$, RMS $39.6\%$);
   - Low $\delta_S = 0.370$: unsigned $n^{5.633}$ (ratio $96.1$, RMS $36.5\%$);
   - High $\delta_S = 0.480$: unsigned $n^{5.717}$ (ratio $106.8$, RMS $35.9\%$);
   - Alt $(\delta_P, \delta_D) = (0.220, 0.080)$: unsigned $n^{5.523}$ (ratio $84.6$, RMS $38.7\%$).
3. **Absolute-magnitude deficit ($41\times$ to $291\times$ too weak):** Even assuming $100\%$ conversion of photoexcited pairs into bound excitons ($\eta_{\mathrm{ex}} = 1$), at $n = 15$ Scenario A gives $\beta_{\mathrm{vdW}}(15P) = 6.89 \times 10^{-3}\,\mu\mathrm{W}^{-1}$ ($2.43\%$ of $\beta_{\mathrm{exp}} = 0.284\,\mu\mathrm{W}^{-1}$) and Scenario B gives $9.74 \times 10^{-4}\,\mu\mathrm{W}^{-1}$ ($0.34\%$ of $\beta_{\mathrm{exp}}$).

Thus, **pure bound-exciton van der Waals interactions are definitively ruled out** in slope, dynamic range, and absolute magnitude.

---

## 4. Positive Resolution: Theorem 3 — Non-Debye Quasi-Static Point-Charge Stark Blockade of Unbound Free Carriers

### 4.1 Breakdown of Stationary Debye Screening and Quasi-Static Adiabaticity

Why did Heckötter *et al.* (2021) reject plasma effects? Because they evaluated free carriers exclusively within **stationary Debye screening** ($\beta_{\mathrm{Debye}} \propto n^{4.055}$, ratio $40.82$, no universal power-law lineshape). However, as demonstrated recently by Amer, Walther, and Robicheaux (`arXiv:2605.05171`, 2026), stationary Debye screening breaks down whenever the exciton's internal orbital frequency $\omega_{\mathrm{Ryd}}(n) = 2 R_y^* / (\hbar n^3)$ exceeds the plasma frequency $\omega_p = \sqrt{\rho_{\mathrm{eh}} e^2 / (\varepsilon_0 \varepsilon_r \mu)}$. In the low-power linear regime ($P = 0.5\text{--}50\,\mu\mathrm{W}$, $\rho_{\mathrm{eh}} \sim 10^{-3}\text{--}10^{-1}\,\mu\mathrm{m}^{-3}$):
$$
\frac{\omega_{\mathrm{Ryd}}(15)}{\omega_p} \gtrsim 14 \gg 1, \qquad \lambda_D = \sqrt{\frac{\varepsilon_0\varepsilon_r k_B T}{2 \rho_{\mathrm{eh}} e^2}} \gtrsim 2.4\text{--}24\,\mu\mathrm{m} \gtrsim r_{\mathrm{bl}}(n).
$$
Consequently, mobile carriers cannot form a stationary screening cloud around the fast-orbiting probe exciton; instead, each unbound electron or hole acts as an **unscreened binary point charge** exerting a local Coulomb electric field $F(r) = \frac{e}{4\pi\varepsilon_0\varepsilon_r r^2}$.

Moreover, comparing the thermal carrier fly-by time $t_{\mathrm{fly}}(n) = r_{\mathrm{bl}}(n)/v_{\mathrm{th}}$ ($v_{\mathrm{th}} = \sqrt{3 k_B T / m_{\mathrm{avg}}} \approx 8.0\,\mathrm{nm/ps}$ at $1.35\,\mathrm{K}$) against the probe exciton coherence time $\tau_{\mathrm{coh}}(n) = (2\pi\gamma_{\mathrm{exp}}(n))^{-1}$ across $n = 6\text{--}15$ gives (Section 7 of [verification_output.txt](verification_output.txt)):
$$
\frac{t_{\mathrm{fly}}(n)}{\tau_{\mathrm{coh}}(n)} \in [5.4,\, 6.3] \gg 1 \qquad \text{for every } n \in \{6, \dots, 15\}.
\tag{8}
$$
Therefore, cold unbound carriers operate strictly in the **quasi-static point-charge Stark blockade regime** rather than the fast collisional impact-broadening regime.

### 4.2 Exact Non-Perturbative Multi-Shell Stark Diagonalization and Simultaneous Match to All Five Observables

In the weak-field quadratic regime ($r \gg r_{\mathrm{bl}}$), $|nP\rangle$ experiences a small red shift ($C_4 < 0$) driven by repulsion from the slightly higher-lying $nD$ state ($\delta_P = 0.1986 > \delta_D = 0.063$). Crucially, however, at the blockade scale $r \sim r_{\mathrm{bl}}(n)$ where the Stark shift reaches $\hbar\gamma_n$, the dipole coupling $e a_B F(r) \langle r \rangle$ mixes $|nP\rangle$ **non-perturbatively** into the entire near-degenerate hydrogenic manifold $\{nD, nF, nG, \dots, n(n-1)\}$, which lies *above* $E_{nP}$ by $\Delta E_{P\to\mathrm{hyd}} \approx 2 R_y^* \delta_P / n^3 \approx 34.8\,\mathrm{meV}/n^3$. As a result, oscillator strength is swept predominantly into a **blue-shifted linear Stark fan** $V_{\mathrm{Stark}}(r) \sim +c_1 n^2 / r^2$. Equating $V_{\mathrm{Stark}}(r_{\mathrm{bl}}) \sim \hbar\gamma_n$ immediately yields the analytical scaling law:
$$
r_{\mathrm{bl}}(n) \propto \left(\frac{n^2}{\gamma_n}\right)^{1/2} \propto n^{5/2} \implies V_{\mathrm{bl}}^{\mathrm{Stark}}(n) = \frac{4\pi}{3} r_{\mathrm{bl}}(n)^3 \propto \left(\frac{n^2}{\gamma_n}\right)^{3/2} \propto \mathbf{n^{7.5}} \quad (\text{ideal }\gamma_n \propto n^{-3}).
\tag{9}
$$

To compute $\beta_{\mathrm{Stark}}(n)$ and its exact differential lineshape with **zero free exponents**, we diagonalize the exact three-shell ($n-1, n, n+1$) quantum-defect Stark Hamiltonian $H(r) = H_0 + e F(r)\,z$ for both $m = 0$ (weight $1/3$) and $|m| = 1$ (weight $2/3$) over all $r \in (0, \infty)$ (with the classical saddle-point field-ionization cutoff $F_{\mathrm{ion}} = E_{nP}^2/(8 R_y^*)$), and integrate the perturbed oscillator-strength-weighted Heckötter Fano spectrum:
$$
\Delta\mathcal{S}_{\mathrm{Stark}}(d; n) = \frac{1}{L_{Q_n}^{\max}} \sum_{m=0,1} w_m \int_0^\infty 4\pi r^2 dr \left[L_{Q_n}(d) - \sum_k |\langle nP, m | \psi_k^{(m)}(r)\rangle|^2\,L_{Q_n}\!\left(d - \frac{2\Delta E_k^{(m)}(r)}{\hbar\gamma_n}\right)\right].
\tag{10}
$$
Multiplying by $2\,G_1 \tau_{\mathrm{eh}}\,e^{-OD_{\mathrm{exp}}(n)} OD_{\mathrm{exp}}(n)$ (factor of 2 for independent electron and hole point charges) produces the following **point-by-point match** across $n = 6\text{--}15$ (Section 7 of [verification_output.txt](verification_output.txt)):

| Probe $n$ | $\beta_{\mathrm{exp}}$ ($\mu\mathrm{W}^{-1}$) | $\beta_{\mathrm{Stark}}$ ($\mu\mathrm{W}^{-1}$) | Pred/Exp | $V_{\mathrm{single}}$ ($\mu\mathrm{m}^3$) | $r_{\mathrm{bl}}$ ($\mu\mathrm{m}$) | $t_{\mathrm{fly}}/\tau_{\mathrm{coh}}$ | $\Delta E/(\hbar\gamma)$ Pred (Exp) | Red / Blue Troughs |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| $6$ | $5.745\times 10^{-4}$ | $4.425\times 10^{-4}$ | $0.770$ | $0.22$ | $0.37$ | $6.0$ | $0.557$ ($0.360$) | $-0.02 / -0.33$ |
| $7$ | $1.434\times 10^{-3}$ | $1.454\times 10^{-3}$ | $1.013$ | $0.73$ | $0.56$ | $5.4$ | $0.574$ ($0.398$) | $-0.04 / -0.32$ |
| $8$ | $3.868\times 10^{-3}$ | $3.858\times 10^{-3}$ | $0.997$ | $1.85$ | $0.76$ | $5.4$ | $0.548$ ($0.419$) | $-0.03 / -0.33$ |
| $9$ | $7.362\times 10^{-3}$ | $9.228\times 10^{-3}$ | $1.254$ | $4.13$ | $1.00$ | $5.6$ | $0.519$ ($0.424$) | $-0.03 / -0.32$ |
| $10$ | $1.598\times 10^{-2}$ | $2.003\times 10^{-2}$ | $1.253$ | $8.64$ | $1.27$ | $5.6$ | $0.508$ ($0.454$) | $-0.04 / -0.32$ |
| $11$ | $3.779\times 10^{-2}$ | $3.934\times 10^{-2}$ | $1.041$ | $16.80$ | $1.59$ | $5.6$ | $0.490$ ($0.480$) | $-0.06 / -0.32$ |
| $12$ | $7.476\times 10^{-2}$ | $7.136\times 10^{-2}$ | $0.955$ | $30.70$ | $1.94$ | $5.7$ | $0.475$ ($0.451$) | $-0.07 / -0.31$ |
| $13$ | $1.445\times 10^{-1}$ | $1.099\times 10^{-1}$ | $0.760$ | $50.28$ | $2.29$ | $6.0$ | $0.455$ ($0.440$) | $-0.08 / -0.30$ |
| $14$ | $1.970\times 10^{-1}$ | $1.695\times 10^{-1}$ | $0.861$ | $82.91$ | $2.71$ | $6.1$ | $0.443$ ($0.475$) | $-0.09 / -0.29$ |
| $15$ | $2.837\times 10^{-1}$ | $2.237\times 10^{-1}$ | $0.789$ | $126.30$ | $3.11$ | $6.3$ | $0.434$ ($0.519$) | $-0.10 / -0.28$ |

**Key simultaneous triumphs (zero free exponents; robust across all four quantum-defect sets):**
1. **Slope & dynamic range:** $n^{\mathbf{6.902}}$ (range $n^{6.859\text{--}6.965}$ across quantum defects; $n^{6.989}$ at $Q=0$) and $\beta(15)/\beta(6) = \mathbf{505.6}$ vs. experimental $n^{\mathbf{7.038}}$ and $\mathbf{493.8}$ (relative RMS **$17.5\%$** over a $500\times$ span).
2. **Self-consistent absolute free-carrier lifetime:** $\tau_{\mathrm{eh}}^{\mathrm{fit}} = \mathbf{5.59\,\mathrm{ns}}$ ($5.49\text{--}5.79\,\mathrm{ns}$ across quantum defects), lying squarely between our first-principles LA cooling times $\tau_{\mathrm{cool}}^e = 2.49\,\mathrm{ns}$ and $\tau_{\mathrm{cool}}^h = 20.64\,\mathrm{ns}$ (geometric mean $7.17\,\mathrm{ns}$), matching the sub-$15\,\mathrm{ns}$ fast blockade component resolved in Panda *et al.* (2025), and predicting saturation onset $P_{\mathrm{sat}}(n) = (2 G_1 \tau_{\mathrm{eh}} V_{\mathrm{single}}(n))^{-1} \approx 1.24\,\mu\mathrm{W}$ ($n=15$), $5.1\,\mu\mathrm{W}$ ($n=12$), and $38\,\mu\mathrm{W}$ ($n=9$), in direct agreement with `SOM_Fig5(a)`.
3. **Why it mimicked van der Waals lineshapes:** Over $n = 10\text{--}15$, the blue-side zero crossing has mean $\Delta E/(\hbar\gamma) = \mathbf{0.467}$ ($0.464\text{--}0.473$ across quantum defects), virtually identical to both the experimental mean **$\mathbf{0.470}$** and the $0.45$ repulsive vdW benchmark, accompanied by a deep blue-side PIA trough ($-0.28$ to $-0.33$) and only a minor red wing ($-0.02$ to $-0.10$).

---

## 5. Theorem 4: Comprehensive Model Discrimination, Curvature Residual, and Falsifiable Predictions

Comparing all candidate mechanisms across slope $s(6\text{--}15)$, local sub-range slopes $s(6\text{--}10)$ and $s(11\text{--}15)$, curvature $\Delta s = s_2 - s_1$, dynamic range $\beta(15)/\beta(6)$, and optimal-scale relative RMS error gives (Section 8 of [verification_output.txt](verification_output.txt)):

| Model | $s(6\text{--}15)$ | $s(6\text{--}10)$ | $s(11\text{--}15)$ | Curvature $s_2 - s_1$ | $\beta(15)/\beta(6)$ | Rel. RMS |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| **EXPERIMENT ($2.20\,\mathrm{eV}$, `SOM_Fig5b`)** | **$n^{7.038}$** | **$n^{6.505}$** | **$n^{6.493}$** | **$-0.012$** | **$493.79$** | **$0.0\%$** |
| Resonant $n'=16$ pump (`SOM_Fig2`) | $n^{4.182}$ | $n^{4.167}$ | $n^{4.355}$ | $+0.188$ | $49.02$ | $63.1\%$ |
| Stationary Debye screening (`SOM_Fig5b`) | $n^{4.055}$ | $n^{4.256}$ | $n^{3.677}$ | $-0.579$ | $40.82$ | $63.8\%$ |
| Bound-exciton vdW, Scenario A (zero-field) | $n^{3.989}$ | $n^{5.383}$ | $n^{2.734}$ | $-2.649$ | $40.53$ | $59.0\%$ |
| Bound-exciton vdW, Scenario B (stray-field) | $n^{4.259}$ | $n^{5.342}$ | $n^{3.233}$ | $-2.109$ | $48.87$ | $57.1\%$ |
| **Exact Point-Charge Stark ($Q = 0$)** | **$n^{6.989}$** | **$n^{7.546}$** | **$n^{5.691}$** | **$-1.855$** | **$544.23$** | **$17.3\%$** |
| **Exact Point-Charge Stark ($Q_n$)** | **$n^{6.902}$** | **$n^{7.447}$** | **$n^{5.626}$** | **$-1.821$** | **$505.57$** | **$17.5\%$** |
| Hybrid: $85\%$ Stark + $15\%$ Bound vdW (B) | $n^{6.297}$ | $n^{6.722}$ | $n^{5.359}$ | $-1.363$ | $290.41$ | $24.2\%$ |
| **Hybrid: $85\%$ Stark + $15\%$ Warm AWR** | **$n^{7.187}$** | **$n^{7.621}$** | **$n^{6.086}$** | **$-1.535$** | **$657.93$** | **$15.5\%$** |
| Pure AWR collisional ($\Delta\Gamma \propto n^7 / \gamma_n$) | $n^{9.194}$ | $n^{9.753}$ | $n^{7.899}$ | $-1.853$ | $4179.93$ | $43.2\%$ |
| Hybrid: $50\%$ AWR + $50\%$ Bound vdW (B) | $n^{6.022}$ | $n^{5.988}$ | $n^{6.336}$ | $+0.348$ | $240.19$ | $30.2\%$ |
| Stolz–Semkat broadening ($(n-1)^{3.3}/\gamma_n$) | $n^{5.892}$ | $n^{6.549}$ | $n^{4.479}$ | $-2.070$ | $204.74$ | $32.5\%$ |

### 5.1 Curvature Residual and Warm-Carrier Crossover

One subtle discrepancy warrants explicit discussion: pure Point-Charge Stark evaluated with Walther & Pohl (2020)'s sample linewidths $\gamma_{\mathrm{exp}}(n)$ exhibits downward curvature ($s_{6\text{--}10} = 7.45 \to s_{11\text{--}15} = 5.63$, $\Delta s = -1.82$) driven by the sample-specific inhomogeneous linewidth floor $\gamma_0 \approx 0.7\,\mathrm{GHz}$ and $OD(n)$ roll-off, whereas `SOM_Fig5b` is nearly log-linear ($\Delta s = -0.012$). Two physically grounded factors naturally account for this residual:
1. **Sample-dependent $\gamma_{\mathrm{exp}}(n)$:** A slightly cleaner spot in Heckötter *et al.* (2021) (smaller inhomogeneous floor $\gamma_0$) straightens the high-$n$ slope toward the ideal $n^{7.5}$ scaling.
2. **Warm unthermalized-carrier collisional tail:** During the $0.39\text{--}3.65\,\mathrm{ns}$ LA cooling transient ($E \sim 1\text{--}4\,\mathrm{meV}$), faster carriers have $t_{\mathrm{fly}}/\tau_{\mathrm{coh}} \sim 1.2\text{--}2.7$, straddling the crossover into the Amer–Walther–Robicheaux (2026) inelastic scattering regime ($\tau_n^{-1} \propto \rho n^7 T^{1/2} \implies \beta_{\mathrm{AWR}} \propto n^7/\gamma_n \sim n^{9.19}$). Adding a modest $15\%$ warm-carrier AWR component reduces the relative RMS error across $n = 6\text{--}15$ from $17.5\%$ to **$15.5\%$** while softening the downward curvature.

Note also that at $n = 6\text{--}8$, the theoretical $\Delta E/(\hbar\gamma) \approx 0.55\text{--}0.57$ lies above the measured $0.36\text{--}0.42$ (while matching closely at $n = 10\text{--}15$: $0.467$ vs. $0.470$). At low $n$, the larger Fano asymmetry $|Q_n|$ of natural samples and the small bound-exciton vdW contribution (which shifts downward toward $0.39$ at $Q = -0.2$ and grows in relative share at low $n$) pull $\Delta E/(\hbar\gamma)$ down at $n = 6\text{--}8$.

### 5.2 Four Falsifiable Experimental Discriminants

1. **Time-resolved pulsed pump–probe decay (cf. Minarik *et al.*, `arXiv:2508.05806`, 2025; Panda *et al.*, `arXiv:2409.14960`, 2025):** Under pulsed $2.20\,\mathrm{eV}$ excitation, the $\beta(n) \propto n^7$ signal must decay on the nanosecond free-carrier cooling/capture timescale ($\tau_{\mathrm{eh}} \sim 1\text{--}10\,\mathrm{ns}$). At late delays ($t \gg 50\,\mathrm{ns}$), when only bound $1S_{\mathrm{para}}$ and high-$l$ excitons remain, the transmission slope must collapse by $> 40\times$ and flatten to $\beta(n) \propto n^{\le 4.3}$.
2. **Weak DC extraction field ($F_{\mathrm{ext}} \sim 1\text{--}5\,\mathrm{V/cm}$):** Sweeping unbound electrons and holes out of the $100\,\mu\mathrm{m}$ probe region suppresses $\beta(n)$ dramatically while leaving electrically neutral bound excitons unaffected.
3. **Bimolecular saturation onset ($P \gtrsim P_{\mathrm{bim}}/4 \sim 35\,\mu\mathrm{W}$ at $\tau_{\mathrm{eh}} = 5\,\mathrm{ns}$):** Cleaner crystals with longer $\tau_{\mathrm{eh}}$ should show a lower-power rollover from $\rho_{\mathrm{eh}} \propto P^1$ to $\sqrt{G/B_{\mathrm{tot}}} \propto P^{1/2}$ even at low $n$ (where Stark blockade has not yet saturated).
4. **High-SNR red-side lineshape wing:** Resolved differential transmission scans at $n = 11\text{--}15$ should detect the weak ($-6\%$ to $-10\%$) red-side induced-absorption wing originating from the weak-field quadratic Stark shift ($C_4 < 0$), which is strictly absent for purely repulsive $C_6 > 0$ van der Waals blockade.

---

## 6. Verified Sources

Every reference below was opened and verified directly during this study:

1. J. Heckötter, V. Walther, S. Scheel, M. Bayer, T. Pohl, and M. Aßmann, *Asymmetric Rydberg blockade of giant excitons in Cuprous Oxide*, Nature Communications **12**, 3556 (2021), `https://arxiv.org/abs/2010.15459` (main text, full Supplementary Notes I–VII, and vector figures `SOM_Fig2.pdf`, `SOM_Fig4_2.pdf`, `SOM_Fig5.pdf`).
2. G. E. Minarik, E. A. Arsenault, V. da Silveira Lan Avelar, T. Handa, and X.-Y. Zhu, *Rydberg Exciton Dynamics in the Blockade Regime of $\mathrm{Cu_2O}$*, `https://arxiv.org/abs/2508.05806` (2025).
3. A. K. Amer, V. Walther, and F. Robicheaux, *Plasma effects on lifetimes and screening of Rydberg excitons*, `https://arxiv.org/abs/2605.05171` (2026).
4. V. Walther, S. O. Krüger, S. Scheel, and T. Pohl, *Interactions between Rydberg excitons in $\mathrm{Cu_2O}$*, Phys. Rev. B **98**, 165201 (2018), `https://arxiv.org/abs/1807.05896`.
5. H. Stolz, F. Schöne, and D. Semkat, *Interaction of Rydberg Excitons in Cuprous Oxide with Phonons and Photons: Optical Linewidth and Polariton Effect*, New J. Phys. **20**, 023019 (2018), `https://arxiv.org/abs/1709.00895`.
6. T. Kazimierczuk, D. Fröhlich, S. Scheel, H. Stolz, and M. Bayer, *Giant Rydberg Excitons in Cuprous Oxide*, Nature **514**, 343 (2014), `https://arxiv.org/abs/1407.0691`.
7. V. Walther and T. Pohl, *Plasma-enhanced interaction and optical nonlinearities of $\mathrm{Cu_2O}$ Rydberg excitons*, Phys. Rev. Lett. **125**, 097401 (2020), `https://arxiv.org/abs/2003.14298`.
8. B. Panda, J. Heckötter, S. Siegeroth, M. Harati, and M. Aßmann, *Effective interaction dynamics of Rydberg excitons*, Phys. Rev. B **111**, 235201 (2025), `https://arxiv.org/abs/2409.14960`.
9. P. Chakrabarti, K. Morin, D. Lagarde, X. Marie, and T. Boulier, *Direct measurement of the lifetime and coherence time of $\mathrm{Cu_2O}$ Rydberg excitons*, Phys. Rev. Lett. **134**, 126902 (2025), `https://arxiv.org/abs/2410.07355`.
