# Second revision · 2026-12-31

[Timestamped inputs, commands and results](trace/revision.md)

This extends the [first revision](https://github.com/QingyunQian/OpenProblemHunter/tree/1d439038a26b076970b72a626bacf3f61a0fbca6/problems/atomic-molecular/PC-014946-caoh-intermediate-field-resonances) of [#15445](https://github.com/OpenRSI-Foundation/physics-commons/issues/15445). In response to the [second review](https://github.com/OpenRSI-Foundation/physics-commons/issues/15445#issuecomment-8243707724), I recomputed all seven even orbital cutoffs from 4 to 16. Some high incident waves reverse the two-field ordering, so the previous two-field proof is replaced at high cutoffs by a three-field inequality.

With all incident projections and Lmax = 16, the axial calculation gives quenching rates of 78.2283, 24.1855 and 2.6984 in units of 10⁻¹¹ cm³/s at 35, 65 and 600 V/cm, respectively. The published calculated curve gives approximately 6.27, 23.20 and 0.80. Even allowing arbitrary field-independent nonnegative incident weights, the optimal simultaneous multiplicative fit at 16 still needs a factor of 2.51486.

This is a partial result. It excludes the smaller orbital cutoff and fixed entrance reweighting as sufficient explanations within this axial model. The finite comparison bounds changes through the paper's cutoff. The infinite tail is conditional, particularly at 600 V/cm. The underlying model discrepancy, the identification of temporary states and their contribution to experimental loss remain open.

---

The original entries below are historical. Their resonance assignments and claims concerning experimental loss were withdrawn.

# Research & Verification Log — PC-014946

## 1. Literature Verification & Hamiltonian Calibration
- Opened and verified primary sources: `arXiv:2505.09592` (Vilas *et al.*, main text, Supplemental Material, and Figures 1–4, S2, S4, S5), `arXiv:1906.09643` (Augustovičová & Bohn 2019 — corrected after an initial wrong arXiv ID guess), `arXiv:2208.13762` (Hallas *et al.* 2023, 1064 nm polarizabilities $\alpha_\perp = 234.6\,\mathrm{a.u.}, \alpha_\parallel = 142.6\,\mathrm{a.u.}$), `arXiv:2301.08656` (Anderegg *et al.* 2023), `arXiv:1910.10689` (Caldwell & Tarbutt 2020), `arXiv:2005.13148` (Croft *et al.* 2020), `physics/0008017` (Bohn 2001), `physics/0203089` (Avdeenkov & Bohn 2002), plus verified DOIs for Johnson (1973, 1978), Manolopoulos (1986), and Li & Coxon (1995).
- Verified the critical linear-molecule $(010)$ spin-rotation operator $H_{\rm sr} = \gamma(N_x S_x + N_y S_y)$ ($\gamma = 35.5\,\mathrm{MHz}$, yielding $J=3/2 - J=1/2 = \frac{3}{4}\gamma = 26.625\,\mathrm{MHz}$ rather than $\frac{3}{2}\gamma$).
- Benchmarked the 24-state monomer Hamiltonian against Anderegg *et al.* zero-$g$-factor crossings ($59.53, 63.80\,\mathrm{V/cm}$ vs. $59.6, 64.1\,\mathrm{V/cm}$), Vilas *et al.* Fig. S4(a) threshold map ($2E_{d_3}(400)-2E_{d_3}(0) = 1.9763\,\mathrm{mK}$ vs. $\sim 1.97\,\mathrm{mK}$), and Eq. (S9) zero-field $C_6$ coefficients ($-0.8644$ vs. $-0.85$ for $a_3+a_3$; $+1.3427$ vs. $+1.36$ for $d_3+d_3$).
- Verified exact $XZ$-plane reflection symmetry $\mathcal{R}_y$ to machine zero ($0.0$) and enumerated all 96 hyperfine pair crossings with $d_3+d_3$ below $250\,\mathrm{V/cm}$.

## 2. Scattering Engine Engineering & Convergence
- Initial single-threaded $C_{2v}$ full-block prototype ($N_{\rm ch} = 1125$, 628 uniform sectors, unblocked `zsytrf`) stalled (>27 min). Killed and redesigned with:
  1. Exact axial `diagX` + $\mathcal{R}_y = +1$ symmetry reduction ($N_{\rm ch} = 338$ at $L_{\max}=4, |M_L|\le 3$; $N_{\rm ch} = 485$ at $L_{\max}=6$),
  2. Geometric radial mesh ($r_0 = 30\,a_0 \to r_m = 5000\text{--}10\,000\,a_0$, `dlnr` $= 0.045$, ~109 sectors),
  3. Automatic `zsytrf`/`zsytri` ($N < 420$) vs. blocked `zgetrf`/`zgetri` ($N \ge 420$) inversion switch,
  4. OpenMP parallelization over $(\mathcal{E}, E_c)$ tasks (`sweep` and `grid2d`).
- Verified exact hard-wall ($y_{\rm SR}=0$) unitarity to $2.67\times 10^{-15}$ (12-state) and $4.00\times 10^{-15}$ (24-state), radial step convergence ($1.9\times 10^{-3}$), $r_m$ convergence ($3.8\times 10^{-4}$), `diagX` vs. exact full-$C_{2v}$ `pol=X` agreement ($0.2\text{--}5.7\%$), and $L_{\max}=4 \to 6$ convergence ($+4.9\text{--}5.2\%$, preserving both Region IV doublet peaks within $<0.5\,\mathrm{V/cm}$).
- Caught and corrected a CLI positional-argument mismatch (`pol_mode` vs. `ML_cut`) and verified that restricting $|M_L| = 0$ destroys the $191\,\mathrm{V/cm}$ resonance, establishing the $|M_L| = 1, 2$ angular-momentum selection rule.

## 3. Resonance Discovery, Bound-State Matching, & Pole Extraction
- Full causal channel ablations (`NO_ALL_CLOSED`, `NO_CE_ALL`, `NO_CE_CLOSED`, `NO_CF_ALL`, `NO_CF_CLOSED`, `NO_BE_ALL`, `NO_BF_ALL`) cleanly separated open-channel dipolar relaxation (Region I peak $35\,\mathrm{V/cm}$: $98.8\%$ open; Feature III-A $125\,\mathrm{V/cm}$: $99.0\%$ open) from genuine closed-channel Feshbach resonances (III-B at $141.4\,\mathrm{V/cm}$; IV-A/IV-B doublet at $189.7/196.0\,\mathrm{V/cm}$).
- Implemented Johnson (1978) multichannel log-derivative outward/inward matching (`qbound_adiab`) with explicit $E_{\rm cut} = E_c$ Feshbach partitioning (fixing an initial bug that filtered channels against $E_{\max}$ instead of $E_c$) and hyperfine-resolved wavefunction reconstruction. Matched every closed-channel resonance to exact long-range dipolar tetramer bound states ($\langle R\rangle = 265\text{--}541\,a_0$, $|\lambda_{\min}| < 10^{-11}$) within $<0.5\,\mathrm{V/cm}$ at both $E_c = 100\,\mu\mathrm{K}$ and $E_c = 10\,\mu\mathrm{K}$.
- Performed $\Delta\mathcal{E} = 0.5\text{--}1.0\,\mathrm{V/cm}$ fine sweeps across Regions III and IV ($y_{\rm SR} \in \{1.0, 0.3, 0.0\}$, $\phi_{\rm SR} \in \{0, \pi/4, \pi/2, 3\pi/4\}$, $E_c = 10, 100\,\mu\mathrm{K}$), resolving the hyperfine doublet IV-A ($191.0\,\mathrm{V/cm}$) + IV-B ($196.0\,\mathrm{V/cm}$) and the narrow III-B peak ($142.0\,\mathrm{V/cm}$).
- Caught and corrected the causal pole half-plane sign for upward-crossing ($\delta\mu > 0$) bound states: $(\mathcal{E} - \mathcal{E}_r) - i\,\mathrm{FWHM}_{\mathcal{E}}/2$ in the upper half-plane, reducing complex $S_{00}$ fit RMS by $>10\times$ to $4.8\times 10^{-4}\text{--}1.97\times 10^{-3}$ and yielding exact overcoupled partial widths verified against independent $P/Q$ Feshbach Golden-Rule entrance widths and multi-channel Breit–Wigner unitarity.

## 4. 2D Thermal Averaging & ODT Inhomogeneity
- Computed full 24-state ($26\times 14 = 364$ pts) and 12-state all-$M_{\rm tot}$ ($30\times 14 = 420$ pts) 2D $(\mathcal{E}, E_c)$ grids over $E_c \in [2, 620]\,\mu\mathrm{K}$, plus full 24-state all-$M_{\rm tot}$ totals ($M_{\rm tot}=0, \pm 1, \pm 2$) and Gaussian ODT trap-depth shifts ($U_0 = 4.50, 4.35, 4.20\,\mathrm{mK}$).
- Demonstrated linear energy march of the Region IV peak ($182 \to 225\,\mathrm{V/cm}$ across $2 \to 450\,\mu\mathrm{K}$), proved kinetic broadening ($\Delta\mathcal{E}_{\rm th} \approx 18\text{--}27\,\mathrm{V/cm}$) dominates ODT inhomogeneity ($\sigma_{\mathcal{E},\rm ODT} = 0.16\,\mathrm{V/cm}$) by $100\times$, and established definitive temperature thresholds ($T \le 30, 10, 3\,\mu\mathrm{K}$) for resolving individual Feshbach peaks experimentally.


## Revision of 31 December 2026

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/15445#issuecomment-8232308201) · [Previous version](https://github.com/QingyunQian/OpenProblemHunter/tree/dad1afdc3c2f65875a3f9a1adfa405682d29cac5/problems/atomic-molecular/PC-014946-caoh-intermediate-field-resonances). The review identified the wrong peak ordering and an incomplete high-field sum. This revision adds a 0–600 V/cm overlay, recomputes the sum over all incident projections, separates the individual waves, varies the radial grid and treats the transverse trap in a separate calculation without axial symmetry. The original full-solution claim is withdrawn.

Revised with OpenAI Codex (GPT-6). The prior session material is historical.
