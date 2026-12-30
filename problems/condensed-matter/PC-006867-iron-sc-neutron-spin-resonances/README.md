# PC-006867 · Microscopic origins of double and above-gap neutron spin resonances in iron-based superconductors

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-006867) · **Complete analytical and multiorbital numerical resolution**

We resolve the open problem posed by Hong *et al.* (Phys. Rev. Lett. **125**, 117002 (2020), `arXiv:2005.06146`) and Lu, Lei, Zhao, Hosono, and Dai (2026, `arXiv:2607.11355`, Sec. VII.B, p. 48): determining when multiorbital spin-susceptibility theory quantitatively reproduces peak energies, downward/3D dispersions, spin polarizations, and absolute spectral weights in the benchmark iron-based superconductors $\mathrm{KCa_2Fe_4As_4F_2}$ and $\mathrm{Ba(Fe_{1-x}Co_x)_2As_2}$, and establishing when the data require a pure superconducting spin exciton, a magnetic-order remnant, their hybridization, or incipient-band/correlated contributions.

## Key Findings

1. **Exact Continuum Thresholds, Coherence Factors & 2-Fe BZ Correction in $\mathrm{KCa_2Fe_4As_4F_2}$ (Theorem 1):**
   - Exact variational two-sided Pythagorean bounds on $\Omega_{\mathrm{edge}}^{(h,e)}(\mathbf{q}) = \min_{\mathbf{k}}[E_h(\mathbf{k}) + E_e(\mathbf{k}+\mathbf{q})]$ and the exact detuned coherence law $C^-_{he} = \cos^2((\theta_h+\theta_e)/2)$ prove that active hole–electron mismatch suppresses coherence while elevating the commensurate threshold at $\mathbf{Q}_{\mathrm{AF}}$ ($\delta=0$) to **$25.11\,\mathrm{meV}$**—strictly *above* the $18\text{–}19\,\mathrm{meV}$ commensurate apex.
   - Correcting the 2-Fe BZ wavevector $|\mathbf{q}| = 2\sqrt{2}\,\delta\,(\pi/a_t)$ shows that at the measured incommensurate peak $\delta = 0.067\,\mathrm{r.l.u.}$ ($16\,\mathrm{meV}$) and wing $\delta = 0.142\,\mathrm{r.l.u.}$ ($11\,\mathrm{meV}$), active $\beta_{1,2}\to\delta$ (`9.90–13.20 meV`) and $\gamma_{1,2}\to\delta$ (`7.22 meV`) continuums lie below $E_R$, whereas the ARPES-observed **incipient $M$-point hole bands $\epsilon$** ($E_{\mathrm{inc}} = 10\,\mathrm{meV}$) sit at $19.22\,\mathrm{meV}$ ($\beta_2\to\epsilon$) and $13.32\,\mathrm{meV}$ ($\gamma\to\epsilon$) with constructive $s_\pm$ coherence $C^-_{h\epsilon} = 0.7341$ (vs. $0.2659$ for $s_{++}$).

2. **Downward Above-Gap Dispersion, Active-FS Breakdown & Bilayer Bound in $\mathrm{KCa_2Fe_4As_4F_2}$ (Theorem 2):**
   - Controlled ARPES ablation proves active-FS-only RPA fails ($U_{\mathrm{eff}} = 6.82\,\mathrm{eV}$, spurious $+8\,\mathrm{meV}$ peak, negative $-1.62$ at $16\,\mathrm{meV}$), while adding the incipient $M$-bands restores physical $U_{\mathrm{eff}} = 1.52\,\mathrm{eV}$, $8\,\mathrm{meV}$ spin-gap depletion, and a positive $16\,\mathrm{meV}$ resonance.
   - The unmodified 5-orbital Graser tight-binding model at $n = 5.75$ with Hund-metal bandwidth narrowing ($b_w = 0.18$, $m^*/m_b = 5.5$) and short-range AF form factor ($J_{\mathrm{AF}}/U = 0.22$) reproduces Hong *et al.* Fig. S6 quantitatively: negative depletion $2\text{–}12\,\mathrm{meV}$, sharp peak at exact **$16.0\,\mathrm{meV}$** at $\delta = 0.0625\,\mathrm{r.l.u.}$, and monotonic downward dispersion from $\delta(11\,\mathrm{meV}) = 0.1042$ to $\delta(16) = 0.0625$ (exp $0.067$) to the **exact commensurate merge** $\delta(18) = 0.0000$ (exp $0.000$).
   - Hong *et al.*'s flat $L$-dependence bounds interlayer bilayer exchange to $|J_\perp|/U \lesssim 0.014$ ($L$-asymmetry $= 0\%, 7.3\%, 14.6\%, 35.2\%$ at $J_\perp/U = 0, 0.01, 0.02, 0.05$). We predict a falsifiable absolute resonance weight $M^2_{\mathrm{res}} \approx 0.0142\,\mu_B^2/\mathrm{Fe} = 0.0567\,\mu_B^2/\mathrm{f.u.}$

3. **Co-122 Double Resonance: Paramagnetic SOC Bound, Longitudinal-Exciton No-Go Theorem & 5-Doping Hybridization (Theorem 3):**
   - Full $P4/nmm$ $75\times 75$ 5-orbital + atomic SOC ($\lambda_{\mathrm{SOC}} = 50\,\mathrm{meV}$) RPA reproduces Christensen–Fernandes Hund-driven spin reorientation ($y \to x$ from $J_H/U = 0.10\text{–}0.18$ to $0.25\text{–}0.30$) and $L=1 > L=2$ ordering, but proves paramagnetic SOC yields only $0.85\%$ Stoner anisotropy and at most $0.75\,\mathrm{meV}$ peak splitting ($\omega_x=\omega_y=7.75$, $\omega_z=8.50\,\mathrm{meV}$)—insufficient alone for the $4.0\text{–}4.5$ vs. $8.0\text{–}8.5\,\mathrm{meV}$ double resonance.
   - Exact $80\times 80$ BdG–SDW–SOC RPA ($M_{\mathrm{SDW}} = 95\,\mathrm{meV}$, $m_{\mathrm{ord}} = 0.274\,\mu_B/\mathrm{Fe}$) proves a **Longitudinal-Exciton No-Go Theorem**: while normal-state longitudinal weight is suppressed $>100\times$ ($p_N = 0.0087$), $[\mathcal{S}^x(\mathbf{Q}_1), \mathcal{H}_M]=0$ and $\{\mathcal{S}^x(\mathbf{Q}_1), \mathcal{H}_\Delta\}=0$ force an itinerant longitudinal $s_\pm$ exciton with $p_{\mathrm{SC}} = 0.8974$, directly falsified by Waßer *et al.*'s $p_{\mathrm{SC}} = 0.00 \pm 0.06$ at $x=0.045$.
   - Dyson hybridization of the 3D SOC-anisotropic local-moment magnon remnant with a universal ($\alpha_{2\mathrm{D}} = 0.80$) 2D itinerant $s_\pm$ spin exciton quantitatively unifies all five Co-122 benchmark dopings ($x = 0.045, 0.056, 0.060, 0.075, 0.109$).

4. **Absolute Spectral Weight & Fermi-Liquid Spin Ward Identity (Theorem 4):**
   - Exact 2D BZ-integrated absolute spectral weight for optimally doped $\mathrm{BaFe_{1.85}Co_{0.15}As_2}$ ($x = 0.075$, Inosov *et al.*, Nat. Phys. **6**, 178 (2010)) proves that naive vertex-free $Z_{\mathrm{os}}^2$ bubble dressing underestimates both $M^2_{\mathrm{res}}$ and $M^2_N(0\text{–}35\,\mathrm{meV})$ by **$6.3\text{–}7.4\times$**, whereas Ward-consistent Fermi-liquid RPA ($\Lambda_{s,\alpha} Z_\alpha \approx 1$ on ARPES-renormalized bands $b_w = 0.45$) directly reproduces Inosov *et al.*'s peak ($\chi''_S = 367.5\text{–}556.8$ vs. $480\,\mu_B^2\,\mathrm{eV}^{-1}/\mathrm{f.u.}$), net resonance weight ($0.0186$ vs. $0.013\,\mu_B^2/\mathrm{f.u.}$), and normal-state weight ($0.101\text{–}0.159$ vs. $0.17\,\mu_B^2/\mathrm{f.u.}$).

## Contents

- [proof.md](proof.md) — Complete proofs of Theorems 1–4, quantitative benchmark tables, four-regime classification matrix, and 12 verified primary references.
- [src/pc6867_engine.cpp](src/pc6867_engine.cpp) — Self-contained zero-dependency C++17+OpenMP 6-suite multiorbital susceptibility engine ($25\times 25$, $75\times 75$ $P4/nmm$ SOC-RPA, $80\times 80$ BdG–SDW–SOC, and 2D BZ absolute spectral-weight integrator).
- [verify_all.py](verify_all.py) — Standalone Python 3 standard-library verification driver checking 26 strict analytical and benchmark assertions.
- [verification_output.txt](verification_output.txt) — Complete unedited output from `verify_all.py` (**26/26 assertions PASSED**, runtime `119.74s`).
- [log.md](log.md) — Chronological research, literature extraction, algorithmic audit, and discovery log.
- [trace/session_trajectory_redacted.jsonl](trace/session_trajectory_redacted.jsonl) — Full redacted AI session trajectory exported directly from the solver transcript.
- [SHA256SUMS](SHA256SUMS) — SHA-256 checksums for all tracked files.

## Reproduction

Requirements: Python 3.10+ (standard library only) and a C++17 compiler with OpenMP (`g++`).

```bash
shasum -a 256 -c SHA256SUMS
OMP_NUM_THREADS=16 python3 -B verify_all.py
```

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | https://github.com/QingyunQian | QingyunQian | solver
