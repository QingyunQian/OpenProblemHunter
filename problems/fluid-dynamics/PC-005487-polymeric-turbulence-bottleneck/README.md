# PC-005487: Origin of Spectral Bottleneck Suppression Near Unit Deborah Number in Polymeric Turbulence

**Status:** Complete resolution with exact analytical theorems, direct $Re_\lambda = 460$ benchmark reanalysis (`arXiv:2507.21510`), two independent $Re_\lambda = 460$ 3D viscoelastic EDQNM spectral closures (including a self-consistent coupled 2-field Oldroyd-B closure), and live 3D pseudospectral Fattal–Kupferman log-conformation Oldroyd-B/FENE-P DNS with causal surgery.

## Headline Resolution

1. **Scale-Resolved Energy-Exchange Origin of the Non-Monotonic $\mathrm{De}$-Dependence:**
   - **Suppression at $\mathrm{De} = 0 \to 1$:** In the scale-invariant extraction range ($E_f \propto \gamma^{2/3}k^{-7/3}$, $\Pi_f \propto \gamma k^{-1}$), fluid-to-polymer transfer $T_{fp}(k) = -c_\Pi\gamma k^{-2} < 0$ acts as a **sub-Laplacian distributed spectral sink** $\gamma_p(k) \propto \gamma^{1/3}k^{+1/3}$ with effective hyperviscous order **$\alpha_{\mathrm{eff}} = 1/6 \ll 1$**, exactly matching the local nonlinear turnover rate $\omega_{\mathrm{NL}}(k) \propto k^{1/3}$. This smoothly depletes $86\%$ of $\Pi_f$ before $k_\eta$ ($0.896 \to 0.125\,\varepsilon_t$), suppressing the bottleneck from $+24.5\%$ ($\mathrm{De}=0$) to $+0.2\%$ ($\mathrm{De}=1$).
   - **Re-emergence at $\mathrm{De} = 3, 9$:** Total polymer dissipation remains saturated ($\varepsilon_p/\varepsilon_t \approx 0.75$) and the fluid nonlinear cascade arriving near $k_\eta$ drops *further* ($0.125 \to 0.052 \to 0.045\,\varepsilon_t$). Instead, internal polymer relaxation throttling ($D_p(k) = (2/\tau_p)E_p(k) \propto \mathrm{De}^{-1}$) builds up advected elastic energy $E_p(k) \sim k^{-4/3}$ ($E_p/E_f \propto k^{+1}$), shifting the exact sign-reversal scale $k_{\mathrm{rev}}(\mathrm{De})$ outward ($r_{\mathrm{rev}}/L: 0.00586 \to 0.00977 \to 0.01172$) and causing a **$3.57\times$–$4.62\times$ surge in high-$k$ polymer-to-fluid elastic re-injection** ($T_{fp}(k) > 0$, $\Delta\mathcal{P}_{\mathrm{back}}/\varepsilon_t = 0.0198 \to 0.0707 \to 0.0915$, supplying $64\text{--}74\%$ of small-scale dissipation). This lowers $\nu_{\mathrm{eff}}(k) < \nu_s$ and drives the $+59.4\%$ ($\mathrm{De}=3$) and $+98.0\%$ ($\mathrm{De}=9$) bumps peaking at $k_{\mathrm{peak}}\eta \approx 0.29\text{--}0.30$ ($2.3\times$ higher than Newtonian $0.126$).

2. **Connection to High-$k$ Local Equipartition / Incomplete Thermalization (Split Verdict):**
   - **Exact 3D Solenoidal Gibbs Baseline:** $\mathcal{F}_{\mathrm{Gibbs}} = 3/2 = 1.500$, $K_{\mathrm{Cart,Gibbs}} = 18/5 = 3.600$.
   - **$\mathrm{De} = 0 \to 1$ — YES:** Genuine suppression of incomplete thermalization (fluid-triad dominance $\mathcal{R}_{\mathrm{NL}}$ drops $2.6\times\text{--}49\times$; 3D DNS extraction-band flatness jumps $1.616 \to 1.852$ and gradient flatness rises $3.87 \to 4.02\text{--}4.23$, matching hypoviscous $\alpha = 0.5$).
   - **$\mathrm{De} = 1 \to 3, 9$ — NO:** The reappearing high-$k$ bump is **not** a return of fluid-triad incomplete thermalization. $\mathcal{R}_{\mathrm{NL}}$ drops *further* ($20.2 \to 15.3 \to 13.3$; $0.93 \to 0.74 \to 0.70$ in coupled 2-field EDQNM — exact opposite to hyperviscous thermalization $51.8 \to 71.1$), gradient flatness stays strictly above Newtonian ($3.94\text{--}4.23$ vs $3.87$, opposite to hyperviscous $3.56$), and ablating *only* positive high-$k$ $T_{fp}(k) > 0$ annihilates the bump in both $Re_\lambda = 460$ EDQNM and 3D DNS.

## Files

- [proof.md](proof.md) — Complete analytical proofs (Theorems 1–3, Lemma 3.1), exact `arXiv:2507.21510` $Re_\lambda = 460$ benchmark reanalysis, EDQNM closure tables, 15-case well-resolved $64^3$ 3D DNS & causal-surgery campaign, and verified references.
- [verify_all.py](verify_all.py) — Self-contained verification script (Python 3 stdlib + `g++` C++17) running all 4 verification modules (analytical/Monte Carlo checks, both live $Re_\lambda = 460$ EDQNM suites, and live 9-case 3D pseudospectral Oldroyd-B/FENE-P/hyperviscous/surgery DNS).
- [verification_output.txt](verification_output.txt) — Verbatim output of `python3 verify_all.py`.
- [src/viscoelastic_edqnm.cpp](src/viscoelastic_edqnm.cpp) — C++17 $Re_\lambda = 460$ 3D viscoelastic EDQNM solver with hyperviscous benchmark and sink-only causal ablations.
- [src/edqnm_coupled_2field.cpp](src/edqnm_coupled_2field.cpp) — C++17 self-consistent coupled 2-field $(E_f(k), E_p(k))$ Oldroyd-B EDQNM solver at $Re_\lambda = 460$ (zero hand-prescribed backscatter).
- [src/viscoelastic_dns3d.cpp](src/viscoelastic_dns3d.cpp) — C++17 $2/3$-dealiased 3D pseudospectral Fattal–Kupferman log-conformation Oldroyd-B/FENE-P DNS solver with exact analytical relaxation and frozen-$\gamma_p(k)$ causal-surgery mode.
- [log.md](log.md) — Research and verification log.
- [trace/session_trajectory_redacted.jsonl](trace/session_trajectory_redacted.jsonl) — Full redacted session trajectory.
- [SHA256SUMS](SHA256SUMS) — SHA-256 integrity manifest for all files.

## Reproduction

```bash
python3 verify_all.py
```

Requires only Python 3 (standard library) and a C++17 compiler (`g++` with OpenMP support).
