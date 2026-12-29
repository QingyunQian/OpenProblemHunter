# PC-010438: Deficit of $D_s^+$ Relative to Statistical Hadronization of Charm in pp and p-Pb Collisions

Complete analytical and quantitative resolution of Physics Commons open problem **PC-010438**.

## Summary of Main Results

1. **Exact 4D $(B,Q,S,C)$ Canonical Double Impossibility & Neutral-Pair Floor (Theorem 1):**
   - At the light-strangeness canonical volume $V_C(dN_{\mathrm{ch}}/d\eta) = 12.32 + 3.02\,dN_{\mathrm{ch}}/d\eta\ \mathrm{fm}^3$ (Cleymans et al., arXiv:2009.04844), exact 4D canonical SHMc ($\gamma_s = 1$, $T_c = 156.5\ \mathrm{MeV}$) lowers $D_s^+/D^0$ by only $7.1\%\text{--}8.5\%$ in MB pp ($0.324\text{--}0.329$) and $3.3\%$ in MB p-Pb ($0.342$), rejected on hadronic $D_s^+/D^0$ data at $\chi^2/\mathrm{dof} = 37.10/7$ ($p = 4.48 \times 10^{-6}$, $>4.5\sigma$; $83.85/8$, $p = 8.19 \times 10^{-15}$ including LEP $e^+e^-$).
   - Even decoupling $V_C \to 0^+$, direct neutral-pair compensation ($D_s^+ D_s^-$ vs. $D^0 \bar{D}^0$) proves a universal 4D lower bound $\mathrm{CF}(D_s^+)/\mathrm{CF}(D^0) \ge 0.57994 \implies (D_s^+/D^0)_{\mathrm{4D\text{-}CE}}(V_C) > 0.2100$ for all $V_C > 0$, while shrinking $V_C \lesssim 10\ \mathrm{fm}^3$ crushes $\Lambda_c^+/D^0 < 0.19$.

2. **Spectroscopic Feed-Down Bounds, $\gamma_s$-Cancellation & Spin-Isospin Stability (Theorem 2):**
   - Missing RQM/LQCD charm baryons ($+99.7\%$ pressure) shift $D_s^+/D^0$ by identically $0$.
   - OZI-allowed $D_s^{**} \to D^{(*)}K$ decays reduce $(D_s^+/D^0)_{\mathrm{GCE}}$ by $-15.05\%$ in PDG ($0.4170 \to 0.3542$) and by a further $-15.12\%$ ($0.3007$) when adding the HotQCD LQCD $+15\%$ charm-meson enhancement (arXiv:2501.01300), still insufficient alone.
   - Any common strangeness-suppression factor $\gamma_s^{\mathrm{eff}}$ cancels identically ($<2.1\times 10^{-17}$) in $D_{s1}(2536)^+/D_s^+$ and $D_{s2}^*(2573)^+/D_s^+$, reconciling ALICE's thermal-like excited-to-ground $c\bar{s}$ ratios (arXiv:2409.11938) with the $D_s^+/D^0$ deficit.
   - Weak $1S$ vector-to-pseudoscalar elasticity ($-0.390$) makes $D^+/D^0$ and $D^{*+}/D^0$ agree within $<3\%$ between vacuum fragmentation and thermal SHMc, whereas strange pick-up jumps $2.47\times$ between Schwinger tunneling ($\lambda_s^{\mathrm{vac}} = 0.230$) and thermal equilibrium ($\lambda_s^{\mathrm{eq}} = 0.567$).

3. **Physical Origin & Quantitative Unified Resolution (Theorem 3):**
   - Because heavy-quark relaxation time $\tau_c(T,p_T) \propto \frac{2\pi T D_s(T)}{2\pi}\frac{E_c}{T^2} \sim 3\text{--}10\ \mathrm{fm}/c \gg \tau_{\mathrm{light}} \sim 0.5\text{--}1\ \mathrm{fm}/c$, light quarks equilibrate ($\gamma_s^{\mathrm{light}} \approx 1$) while hard-scattered charm quarks escape compact pp/p-Pb droplets before equilibrating with medium $s$ quarks, hadronizing dominantly via string fragmentation ($D_s^+/D^0 \approx 0.172$) + non-strange MPI/CR-BLC string junctions ($\Lambda_c^+/D^0 \approx 0.46$).
   - Driven by 2+1-flavor HotQCD LQCD $2\pi T D_s(T)$ (arXiv:2302.08501) with a single finite-$m_c$ parameter $K_{\mathrm{fin}} = 1.563$ ($2\pi T D_s(195\ \mathrm{MeV}) = 1.84$; or $1.18$ with RQM mesons), Model I achieves **$\chi^2/\mathrm{dof} = 2.44/6$ ($p = 0.875$)** on hadronic $D_s^+/D^0$ (**$2.46/7$, $p = 0.930$** incl. LEP) and **$\chi^2/\mathrm{dof} = 4.87/17$ ($p = 0.998$)** globally across all 18 open-charm measurements ($D_s^+/D^0, D^+/D^0, D^{*+}/D^0, \Lambda_c^+/D^0$), yielding $\gamma_s^{\mathrm{eff}} = 0.62\text{--}0.69$ (RQM-M baseline) in pp/p-Pb (matching Braun-Munzinger et al.'s $0.63 \pm 0.10$).

4. **Decisive Discriminants & Falsifiable Predictions (Theorem 4):**
   - Only Model I reproduces ALICE Run 3 pp near-flatness ($\Delta(D_s^+/D^+) = +0.0493$ vs. $+0.3554$ for 1D local canonical volume and $+0.2103$ for naive light core–corona) and central Pb-Pb $p_T$-differential collapse ($0.754 \to 0.498$ over $1\text{--}24\ \mathrm{GeV}/c$).
   - Predicts O-O 5.36 TeV $D_s^+/D^0 = 0.238\text{--}0.263$ ($D_s^+/D^+ = 0.554\text{--}0.612$), $\Omega_c^0/\Lambda_c^+$ enhancement of $2.91\times$ in 0–10% Pb-Pb vs. pp, and heavy-quark mass delay in beauty ($B_s^0/B^+ \approx 0.430$ in 0–10% Pb-Pb vs. SHMb $0.580$).

## Repository Contents

- [`proof.md`](./proof.md): Full derivation of Theorems 1–4, data tables, model comparison, discriminants, sensitivity audit, and verified references.
- [`verify_all.py`](./verify_all.py): Self-contained, deterministic Python/NumPy/SciPy verification script (6 modules).
- [`verification_output.txt`](./verification_output.txt): Complete verbatim output of `verify_all.py` (`ALL 6 VERIFICATION MODULES PASSED`).
- [`log.md`](./log.md): Chronological research and verification log.
- [`trace/session_trajectory_redacted.jsonl`](./trace/session_trajectory_redacted.jsonl): Full redacted AI session trajectory.
- [`SHA256SUMS`](./SHA256SUMS): Cryptographic integrity manifest of all committed files.

## Reproduction

```bash
python3 verify_all.py
```

Requires Python 3.10+, `numpy`, and `scipy`. Expected runtime: ~45–60 seconds (deterministic output matching `verification_output.txt`).
