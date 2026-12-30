# PC-005913: Emergence of the High-$\beta$ Fermi-Accelerated Electron Bump under Open Outflow Boundaries in Trans-Relativistic Reconnection

## Summary Verdict

**Conditional, Episode-Gated YES (Shifted to $L_x \gtrsim (1.3\text{--}3.0)\,L_0$):**

In 2D collisionless antiparallel magnetic reconnection in a symmetric electron–proton plasma with physical mass ratio $m_p/m_e = 1836$ and equal upstream temperatures ($T_e = T_i$) at high proton beta approaching the hot-plasma limit $\beta_{\max} = 1/(4\sigma)$ ($\sigma = 1$, $\beta_i \approx 0.16$), a distinct secondary Fermi-accelerated electron bump **does** emerge under open outflow boundaries as the layer length $L_x$ increases above the reference length $L_0 = 5{,}440\,c/\omega_{pe}$ of Ball, Sironi & Özel (2018) — driven by repeated ideal-field reflections ($79\%\text{--}98\%$ ideal motional work) between the fast reconnection exhaust ($v_{\mathrm{out}} \approx 0.72\,v_A$) and large, slowly moving secondary ("monster") plasmoids ($w_{\mathrm{mon}} \approx (0.060\text{--}0.097)\,L_x$, $|v_{\mathrm{pl}}| \lesssim 0.25\,v_A$).

However, compared with stationary boundary-pinned periodic boxes ($L_{\mathrm{crit,per}} \approx 2{,}720\,d_e = 0.50\,L_0$), open-outflow emergence is:
1. **Shifted to larger $L_x$ by $\sim 2.5\text{--}4\times$** due to narrower secondary-plasmoid confinement ($w_{\mathrm{mon}} < w_{\mathrm{bnd}}$) and reduced relative reflection velocity $\beta_{\mathrm{rel}} = (\beta_{\mathrm{out}} - \beta_{\mathrm{pl}})/(1 - \beta_{\mathrm{out}}\beta_{\mathrm{pl}})$:
   - Instantaneous (monster-gated) threshold: $L_{\mathrm{crit,open}}^{\mathrm{inst}} \approx (5{,}500\text{--}8{,}000)\,d_e \approx (1.0\text{--}1.5)\,L_0$.
   - Time-averaged / escaping-flux threshold: $L_{\mathrm{crit,open}}^{\mathrm{avg}} \approx (11{,}000\text{--}16{,}000)\,d_e \approx (2.0\text{--}3.0)\,L_0$.
2. **Intrinsically episodic / intermittent** on the high-$\beta$ monster-plasmoid recurrence cycle $\tau_{\mathrm{rec}} \approx 2.2\text{--}2.7\,t_A$ (directly explaining why Ball et al.'s triggered open-outflow snapshot at $1\times L_0$, $t = 1.5\,t_A$ lacks the bump):
   - At **$1\times L_0$ ($5{,}440\,d_e$):** Absent at $t = 1.5\,t_A$ and absent in the time-averaged spectrum ($k_{10^{-4},\mathrm{avg}} \approx (1.3\text{--}2.2)\times 10^4$).
   - At **$2\times L_0$ ($10{,}880\,d_e$):** Episodic distinct secondary bump emerges during slow monster episodes ($k_{10^{-4}} \approx (2.8\text{--}5.2)\times 10^4$, local slope $p_{\min} \approx 1.5\text{--}3.2$, $\langle N_b\rangle \approx 3.1\text{--}3.2$ bounces; duty cycle $\sim 20\text{--}22\%$), fading back into the Maxwellian core between monster events.
   - At **$4\times L_0$ ($21{,}760\,d_e$):** Unmistakable distinct secondary bump persists in **both** instantaneous monster snapshots ($k_{10^{-4}} \approx (4.8\text{--}8.9)\times 10^4$, $\langle N_b\rangle \approx 3.5$) and time-averaged downstream / escaping outflow spectra ($k_{10^{-4},\mathrm{avg}} \approx (3.5\text{--}7.1)\times 10^4$, $p_{\min,\mathrm{avg}} \approx 1.3\text{--}2.0$), at $\sim 5\text{--}15\times$ lower normalization than periodic boxes at the same $L_x$.

## Directory Contents

| File | Description |
| :--- | :--- |
| [proof.md](proof.md) | Complete analytical proofs (Theorems 1–4), calibrated exhaust-cavity kinetic scaling across $0.125\,L_0\text{--}8\,L_0$, full 2D3V physical-mass-ratio PIC campaign tables, clean Neumann-$B_x$ outflow audit, and exact Boris-work / trajectory forensics. |
| [pic2d_reconn.cpp](pic2d_reconn.cpp) | Self-contained C++17 2D3V relativistic electromagnetic PIC solver (Yee FDTD, charge-conserving Esirkepov CIC, exact relativistic Maxwell–Jüttner sampling, exact half-kick Boris work decomposition, specular-conducting $y$-walls, clean Neumann-$B_x$ absorbing open-outflow BC with upstream lobe half-flux injection). |
| [verify_all.py](verify_all.py) | Zero-dependency Python 3 stdlib + `g++` verification suite reproducing Theorems 1–4, all 5 Ball+18 Fig. 14 periodic cutoffs, open-outflow scaling ($0.125\,L_0\text{--}8\,L_0$), and 3 live compiled 2D3V PIC replays ($m_p/m_e = 1836$ periodic, $m_p/m_e = 1836$ open outflow, and $m_p/m_e = 100$ quasi-pair invariance check) in ~80 s. |
| [verification_output.txt](verification_output.txt) | Exact verbatim output of `python3 verify_all.py` confirming `ALL VERIFICATION SUITES PASSED`. |
| [log.md](log.md) | Chronological research and engineering log documenting literature verification, analytical derivations, numerical diagnostics, boundary-condition forensics, and final convergence checks. |
| [trace/session_trajectory_redacted.jsonl](trace/session_trajectory_redacted.jsonl) | Complete redacted AI session trajectory exported directly from the solver transcript. |
| [SHA256SUMS](SHA256SUMS) | SHA-256 integrity checksums for all tracked files in this directory. |

## Reproducibility

Requires only Python 3 (standard library only, no third-party packages) and a C++17 compiler (`g++`):

```bash
python3 verify_all.py
```
