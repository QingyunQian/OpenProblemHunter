# PC-014501: Separate two-form axions for early dark energy and fuzzy dark matter in one compactification

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Official problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-014501/) · [Proof](proof.md) · [Verification Suite](verify_all.py) · [Saved Output](verification_output.txt) · [Research Log](log.md) · [Redacted Trajectory](trace/session_trajectory_redacted.jsonl)

## Verdict

**YES — Constructively proven, with sharp geometric, instantonic, and WGC conditions governing the attainable fuzzy dark-matter relic fraction.**

We construct an explicit smooth type IIB Calabi–Yau orientifold in the Large Volume Scenario (LVS) with $h^{1,1}_- = 2$ (**Model E**: $\operatorname{Bl}_C(\mathbb{P}^1\times\mathbb{P}^1\times\mathrm{dP}_5)$, $h^{1,1}=9$, $h^{2,1}=35$, $\chi=-52$, $h^{1,1}_+=7$, $h^{1,1}_-=2$, zero O3-planes, two smooth K3 O7-planes, rigid LVS Swiss-cheese hole $D_8$ with $D_8\cdot O_a\cdot O_b \equiv 0$, and rigid bulk divisor $D_{11}$ with $D_{11}\cdot O_a\cdot O_b = -2\delta_{ab}$ and exact integer even-flux cancellation of both $\bar{S}$ and $\Delta Q_{\mathrm{D3}}^{\mathrm{flux}} = 0$). Five exact theorems and four end-to-end verified benchmarks establish:

1. **Exact Survival Under Canonical Normalization & Kinetic Mixing (Theorem 1):** Because FDM is both heavier ($m_{\mathrm{FDM}}/m_{\mathrm{EDE}} \sim 2\times 10^5$) and taller ($\Lambda_{\mathrm{FDM}}^4 / V_0 \sim 10^7$) than EDE, aligning the canonical basis to the heavy FDM charge vector leaves $V_{\mathrm{FDM}}(\Phi_{\mathrm{H}})$ exact and suppresses fast-FDM modulation of $V_{\mathrm{EDE}} \propto [1-\cos]^3$ through $\mathcal{O}(\beta^2)$, leaving only an $\mathcal{O}(\beta^4)$ Jacobi–Anger shift $\eta_{\mathrm{kin}} = \frac{45}{32}\beta^4 \sim 10^{-19}$. Full nonlinear coupled two-axion ODEs verify $|\Delta f_{\mathrm{EDE}}|/f_{\mathrm{EDE}} \le 1.1\times 10^{-8}$ and $|\Delta\Omega_{\mathrm{FDM}}|/\Omega_{\mathrm{FDM}} \le 1.5\times 10^{-9}$ up to kinetic mixing $\epsilon = 0.85$.
2. **No Small-Hole Localization & No $B_2$-Tachyons (Theorem 2):** Neither $C_2$ axion can reside on the LVS blow-up hole $D_s$; avoiding $B_2$-tachyons and attaining $f \sim 10^{16}\text{--}10^{17}\,\mathrm{GeV}$ requires $D_s\cdot O_a\cdot O_b \equiv 0$ and a rank-2 bulk odd metric $-\hat{\kappa}_{\mathrm{bulk},ab}(t)$ with both eigenvalues scaling as $\mathcal{V}^{1/3}$.
3. **KNP Flux Alignment & Harmonic-Pollution / Moduli Bounds (Theorems 3–4):** Aligning odd fluxes $\mathbf{p}, \mathbf{r}$ ($|\mathbf{r}\wedge\mathbf{p}| = 1$) on $D_{11}$ yields $f_{\mathrm{EDE}}/f_{\mathrm{FDM}} = (M_1/M_2)|\mathbf{p}|^2$ and cuts required D7 gauge ranks by $4.4\text{--}5.6\times$ (down to $M_1 = 164\text{--}212, M_2 = 179\text{--}232$, matching the single-axion EDE range of `arXiv:2303.03414`). Preserving $w_{\mathrm{eff}} \simeq 0.5$ EDE dilution requires subleading harmonic pollution $\eta \lesssim 10^{-3}$ (Model E achieves $\eta_{\mathrm{ED1}} \le 1.1\times 10^{-14}$), and stabilizing $\theta_{11}$ and $b^a$ via an unfluxed stack ($N_b \simeq 325\text{--}420$) yields a consistent low-scale inflation window ($H_{\mathrm{inf}} < m_b \simeq 7\times 10^{-3}\,\mathrm{eV}$, $T_{\mathrm{RH}}^{\max} \simeq 2.3\,\mathrm{TeV} \gg T_{\mathrm{BBN}}$).
4. **Sharp WGC Relic-Fraction Dichotomy (Theorem 5):**
   - **Dual Fluxed-D7 Benchmarks A1 & A2** ($f_{\mathrm{EDE}} = 0.17\text{--}0.19\,M_P$, $V_0^{1/4} = 0.46\text{--}0.50\,\mathrm{eV}$, $f_{\mathrm{EDE}}(z_c) = 0.122$ at $z_c = 3898$, $m_{\mathrm{FDM}} = 1.00\text{--}1.04\times 10^{-22}\,\mathrm{eV}$, $f_{\mathrm{FDM}} = 3.4\text{--}4.9\times 10^{16}\,\mathrm{GeV}$): span the **full physical relic fraction $f_{\mathrm{DM}} \in (0, 1]$** from natural $\mathcal{O}(1)$ misalignment (in A1: $14.8\%$ at $\theta_i=1.0$, $60.3\%$ at $\pi/\sqrt{3}$, $100\%$ at $\theta_i=2.15$).
   - **Hybrid Fluxed-D7 EDE + Pure-ED1 FDM (Benchmark C):** Obeys the axion WGC ($\lambda_2 \le 1$, and $\lambda_2 = 0.109$ on Model E due to ED1-suppression on EDE), capping natural $\theta_i = \pi/\sqrt{3}$ misalignment to **$f_{\mathrm{DM}} \le 3.03\%$** at the universal WGC ceiling ($0.04\%$ on Model E).

## Repository Contents

- [`proof.md`](proof.md) — Complete analytical derivations (Theorems 1–5), Model E geometric tables, four end-to-end LVS benchmarks, coupled nonlinear ODE tables, stability/decay/resonance audit, and verified references.
- [`verify_all.py`](verify_all.py) — Self-contained Python 3 verification suite (NumPy + SciPy) executing Modules 1–5 with strict assertions.
- [`verification_output.txt`](verification_output.txt) — Exact saved output of `verify_all.py` (`ALL 5 VERIFICATION MODULES PASSED`).
- [`log.md`](log.md) — Research chronology, failed geometric candidates, numerical discoveries, and literature verification record.
- [`trace/session_trajectory_redacted.jsonl`](trace/session_trajectory_redacted.jsonl) — Complete redacted AI session trajectory.
- [`SHA256SUMS`](SHA256SUMS) — SHA-256 integrity manifest for all files in this directory.

## How to Verify

```bash
shasum -a 256 -c SHA256SUMS
python3 -B verify_all.py
```

Requires Python 3.10+ with `numpy` and `scipy` (wall time ~66 s on a single CPU core).

Text and data CC BY 4.0. Code Apache-2.0.
