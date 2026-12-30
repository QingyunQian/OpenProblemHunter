# Research Log — PC-014501

## 1. Literature Verification & Source Audit

All primary references were downloaded from arXiv and opened directly before citing:

- **Cicoli, Licheri, Mahanta, McDonough, Pedro, Scalisi (2023)**, *Early Dark Energy in Type IIB String Theory* (`arXiv:2303.03414`) — Verified exact author list, exact $C_2$ kinetic normalization $K_{G\bar G}|_{b=0} = -g_s \hat{\kappa}_{\alpha ab} t^\alpha / (4\mathcal{V})$, $B_2$ stabilization via $V_b$, fluxed D7 gauge kinetic function $f_{\rm D7}$ with $\bar{S}$-cancellation, LVS benchmarks (Tables 2–3), ED1 Kähler potential amplitude (Eq. 6.36), and the concluding remark posing simultaneous EDE + FDM from two $C_2$ axions.
- **Cicoli, Guidetti, Righi, Westphal (2022)**, *Fuzzy Dark Matter Candidates from String Theory* (`arXiv:2110.02964`) — Verified closed-string $C_2$/$C_4$ FDM decay constant/mass formulas, natural LVS parameter ranges (Table 1), misalignment conventions ($\theta_i = \pi/\sqrt{3}$), and isocurvature bounds.
- **Cicoli, Schachner, Shukla (2022)**, *Systematics of type IIB moduli stabilisation with odd axions* (`arXiv:2109.14624`) — Verified $(\alpha')^3$-corrected odd-moduli inverse Kähler metric and the non-SUSY $B_2$-tachyon criterion (Eq. 6.24) when $\hat{\kappa}_{s,ab} < 0$ on the LVS blow-up hole.
- **Grimm & Louis (2004)** (`hep-th/0403067`), **Grimm, Kerstan, Palti, Weigand (2011)** (`arXiv:1105.3193`), **Cicoli, Goodsell, Ringwald (2012)** (`arXiv:1206.0819`), **Gao & Shukla (2013)** (`arXiv:1307.1139` — note that an unrelated arXiv ID `1303.0630` was inspected and rejected as a nuclear physics paper), **Long, McAllister, McGuirk (2014)** (`arXiv:1404.7852`), **Carta, Moritz, Westphal (2020)** (`arXiv:2003.04902`), **Altman, Carifio, Gao, Nelson (2022)** (`arXiv:2111.03078`), **Crinò, Quevedo, Schachner, Valandro (2022)** (`arXiv:2204.13115`), **Poulin et al. (2019)** (`arXiv:1811.04083`), **Marsh (2016)** (`arXiv:1510.07633`), **Hui et al. (2017)** (`arXiv:1610.08297`), and **Allali, Hertzberg, Rompineve (2021)** (`arXiv:2104.12798`).

## 2. Systematic Search for a Smooth $h^{1,1}_- = 2$ LVS Calabi–Yau Orientifold

Before constructing **Model E**, four explicit toric CY3 orientifold candidates with $h^{1,1}_- = 2$ were constructed, tested numerically, and rejected for sharp geometric obstructions (leading directly to Theorem 2):

1. **$\operatorname{Bl}_p((\mathbb{P}^1)^4)$ with pure divisor-swap involution:** Matrix determinant $\det M_\sigma = +1$ forces an odd defining polynomial $P_{\rm odd}$, which vanishes identically on a codimension-2 ambient locus intersecting $X$ in isolated conifold singularities.
2. **$\mathbb{P}^1 \times \mathbb{P}^1 \times \mathrm{dP}_3$ with $\mathrm{diag}(\sigma_1, -1, -1)$:** Smooth, but fixed locus yields 16 O3-planes and zero O7-planes, providing no O7-plane charge to cancel D7-branes.
3. **Elliptic fibration over $\mathrm{dP}_5$ using zero-section $S_0$ as LVS hole:** Yields $\hat{\kappa}_{s,ab} = -2\delta_{ab} < 0$, triggering the non-SUSY $B_2$-tachyon of `arXiv:2109.14624` Eq. (6.24).
4. **$\mathbb{P}^3 \times \mathbb{P}^1$ blown up along two odd pairs + $(1,1,1,0)$:** The shrinkable Swiss-cheese divisor was an exchanged pair $E_s = D_4 + D_5$, trapping the odd mode $O_+ = D_4 - D_5$ on the small hole (constant eigenvalue $6.0$ instead of scaling with $\mathcal{V}^{1/3}$).
5. **Successful Construction — Model E ($\operatorname{Bl}_C(\mathbb{P}^1 \times \mathbb{P}^1 \times \mathrm{dP}_5)$ with $M_{\mathrm{O7}} = \mathrm{diag}(+1,+1,+1,-1)$):** Smooth, favorable, $\chi = -52 < 0$, 40 unimodular symmetric cones, 0 O3-planes, 2 smooth K3 O7-planes, exact rigid $\sigma$-invariant LVS Swiss-cheese hole $D_8$ with $D_8\cdot O_a\cdot O_b \equiv 0$ and $\mathcal{V} = \mathcal{V}_{\mathrm{bulk}} - \frac{1}{6}\tau_8^{3/2}$, rank-2 bulk odd metric scaling as $\mathcal{V}^{1/3}$, and rigid bulk divisor $D_{11}$ with $D_{11}\cdot O_a\cdot O_b = -2\delta_{ab}$ admitting exact integer even-flux cancellation of both $\bar{S}$ and $\Delta Q_{\mathrm{D3}}^{\mathrm{flux}} = 0$.

## 3. Analytical & Numerical Milestones and Bug Fixes

- **Hierarchy Reversal & Exact $\mathcal{O}(\beta^4)$ Cancellation:** Recognizing that $m_{\mathrm{FDM}}/m_{\mathrm{EDE}} \sim 2\times 10^5$ and $\Lambda_{\mathrm{FDM}}^4 / V_0 \sim 10^7$ led to aligning the canonical basis to the heavy FDM charge vector $\mathbf{u}_2$, proving exact cancellation of fast-FDM modulation in $[1-\cos]^3$ through $\mathcal{O}(\beta^2)$ ($\eta_{\mathrm{kin}} = \frac{45}{32}\beta^4$).
- **KNP Flux Alignment on $D_{11}$:** Using $|\mathbf{r}\wedge\mathbf{p}| = 1$ with $|\mathbf{p}|^2 = 10$ or $13$ simultaneously matches $f_{\mathrm{EDE}}/f_{\mathrm{FDM}} \sim 5\text{--}12$ and cuts required D7 gauge ranks by $4.4\text{--}5.6\times$ (from $M_1 = 924$ down to $M_1 = 164\text{--}212$).
- **Simplicial 5D Bulk Kähler Cone Enumeration:** Enumerating all 5 exact integer extreme rays of $\ker(M_{D_8})$ revealed exact Mori-cone odd-curve volumes $t_{\mathrm{odd},1} = \min(x_1, x_2, x_4)$ and $t_{\mathrm{odd},2} = \min(x_3, x_4)$, enabling clean separation of ED1 actions in Benchmark C.
- **Numerical Diagnostics Fixed Before Final Run:**
  1. Replaced dense $9^4$ intersection-ring expansion with sparse nonzero-row expansion, accelerating Model E exact intersection solving from $\sim 70\,\mathrm{s}$ to $3.0\,\mathrm{s}$.
  2. Replaced finite-difference Jacobian with exact Cauchy–Riemann analytic Jacobian for the 40-chart smoothness check ($16\,\mathrm{s}$ total).
  3. Eliminated float64 catastrophic cancellation in $2.5 - \frac{15}{4}J_0(\beta)\cos\theta + \frac{3}{2}J_0(2\beta)\cos(2\theta) - \frac{1}{4}J_0(3\beta)\cos(3\theta)$ at small $\theta$ by expressing the Bessel-averaged potential directly in $u = 2\sin^2(\theta/2)$ and $s = \sin\theta$.
  4. Computed $\log_{10}(\Gamma_{\Phi_{\mathrm{H}}\to 5\Phi_{\mathrm{L}}}/\mathrm{eV}) = -440.7$ directly in log-space to avoid float64 underflow below $10^{-308}$.
  5. Verified all 5 verification modules end-to-end in `verify_all.py` (total wall time $66.24\,\mathrm{s}$, exit code $0$).
