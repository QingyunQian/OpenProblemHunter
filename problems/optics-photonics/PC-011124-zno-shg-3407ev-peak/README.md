# PC-011124 · Origin of the 3.407 eV Second-Harmonic Peak in Bulk ZnO

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-011124) · Full analytical and numerical resolution

## Summary

We resolve both open questions of `PC-011124`, posed by Lafrentz *et al.* ([arXiv:1308.6219](https://arxiv.org/abs/1308.6219), Phys. Rev. B **88**, 235207 (2013)) and connected to the $3.4048\,\mathrm{eV}$ PL line $\mathrm{DX^C}$ of Wagner *et al.* ([arXiv:1312.0529](https://arxiv.org/abs/1312.0529), Phys. Rev. B **88**, 235210 (2013)) and the wedged reflection FT-SHG peak at $3.413\,\mathrm{eV}$ of Kristensen *et al.* (Opt. Commun. **482**, 126593 (2021)):

1. **Yes — absorption-limited anisotropic exciton-polariton phase matching on the upper $1s(A,B)$/lower $1s(C)$ extraordinary mixed-mode polariton branch, combined with the known dispersive free-exciton second-order susceptibility $\chi^{(2)}(2\omega)$ of the $1s(A,B)$ and $1s(C)$ bands (Model M2), quantitatively accounts for the $3.407\,\mathrm{eV}$ $X$-peak and all ten experimental observables.**
   - **Exact Phase Matching & Diagnosis of the Tilt-Angle Paradox (Theorem 1):** Correcting the omitted Snell refraction ($\theta_{\mathrm{ext}} = 49^\circ \mapsto \theta_{\mathrm{int}} = 22.54^\circ$) and $\sin^2\theta \leftrightarrow \cos^2\theta$ transposition in Lafrentz's PhD Thesis Eq. (2.3) moves the Fiebig (1993) polariton crossing from $3.39993\,\mathrm{eV}$ directly onto **$E_{\mathrm{PM}} = 3.40750\,\mathrm{eV}$ (`oo -> e`) / $3.40757\,\mathrm{eV}$ (`ee -> e`)** ($10{,}000$-sample MC: $3.40750 \pm 0.00180\,\mathrm{eV}$, $95\%$ CI $[3.40411, 3.41112]\,\mathrm{eV}$) and compresses the tilt-angle shift across $\theta_{\mathrm{ext}} = 30^\circ \to 60^\circ$ by $3.60\times$ from $-8.72\,\mathrm{meV}$ down to **$-2.42\,\mathrm{meV}$** ($< \mathrm{FWHM}$). Spatial dispersion ($\Delta E_{\mathrm{SD}} = +0.0205\,\mathrm{meV}$) and the Pekar ABC additional wave ($n_{z,2} = 86.91 + 1.68\,i$, $|\chi_{B,1}/\chi_{B,2}| = 2.16 \times 10^{-4}$) are negligible.
   - **Transparency Window, Lorentzian Law & All 6 Anisotropy Panels (Theorem 2):** At $3.4075\,\mathrm{eV}$, bulk ZnO enters a deep local absorption minimum ($\ell_{\mathrm{abs}} = 1.141\,\mu\mathrm{m}$, $35\times$ longer than at $1s_T(A)$ and $20\times$ longer than at $1s_L(C)$), saturating thick slabs to an absorption-limited Lorentzian ($|F|^2 = 1553.6$, $\mathrm{FWHM}_{\mathrm{PM}} = 1.316\,\mathrm{meV}$). While constant-$\chi^{(2)}$ (Model M1) fails the crossed-to-parallel ratio $R = I_\perp(0^\circ)/I_\parallel(90^\circ) \approx 2.0$ by $67\text{--}173\times$, the known sign-inverted $1s(A,B)$ $\chi_{xxz}$ term destructively cancels the rising $1s(C)$ $\chi_{zxx}$ tail in $N_{90}$ at $3.4032\,\mathrm{eV}$ (reproducing the exact Fano zero in `ee -> e`, its absence in `oo -> e`, $R(3.4075) = 2.26$, and all 6 panels of Lafrentz Thesis Fig. 2.8 / PRB Fig. 4).
   - **Thickness, Crystal-Cut & Temperature Scaling (Theorem 3):** Exact $4 \times 4$ slab electrodynamics reproduces bulk saturation in `TD1a` ($500\,\mu\mathrm{m}$) and `EN73.2` ($3000\,\mu\mathrm{m}$), MBE broadening in `PL199` ($1.3\,\mu\mathrm{m}$, $\mathrm{FWHM} = 6.40\,\mathrm{meV}$), $32\times$ collapse in `No15` ($0.5\,\mu\mathrm{m}$), **$114\times$ crystal-cut extinction** in `(4\bar{1}\bar{3}2)` `Crys-m` ($\beta = 73.31^\circ$), $1s$-like temperature scaling across $1.6 \to 48\,\mathrm{K}$ ($2.18\times$ FWHM, $0.351$ intensity), and the $128\,\mathrm{K}$ doublet ($3.3917\,\mathrm{eV}$ and $3.4158\,\mathrm{eV}$).

2. **No distinct new excitonic resonance is required, and a dominant contribution from the $3.4048\,\mathrm{eV}$ $\mathrm{DX^C}$ line is ruled out (Theorem 4):**
   - **Rashba–Gurgenishvili Volume Bound:** Coherent bulk SHG scales strictly with donor concentration $N_D$, bounding $I_{\mathrm{DX^C}}/I_{1s(C)} \le 2.43 \times 10^{-3}$ (typically $10^{-6}\text{--}10^{-4}$), explaining why $I_6/I_8$ bound excitons are absent in SHG.
   - **Resolution of Kristensen *et al.* (2021) Reflection Wedge:** Exact Bloembergen–Pershan reflection algebra proves $(n_{z,e} - n_{z,s})$ cancels identically (error $9.50 \times 10^{-8}$), so single-interface reflection shows no $3.407\,\mathrm{eV}$ phase-matching peak at $1.6\,\mathrm{K}$. The same transmission-calibrated free-exciton Model M2 yields a free $1s(C)$ reflection resonance at **$3.4131\,\mathrm{eV}$ ($\mathrm{FWHM} = 16.0\,\mathrm{meV}$)** at $T_{\mathrm{eff}} = 105\,\mathrm{K}$ (consistent with focal heating from $600\,\mathrm{mW}$ focused fs pulses in a nominal $60\,\mathrm{K}$ cryostat), whereas $\mathrm{DX^C}$ would redshift to $3.402\,\mathrm{eV}$ ($11\,\mathrm{meV}$ too low).
   - **Falsifiable Discriminators:** Under uniaxial stress $P_u \parallel c$, polariton phase matching shifts at **$+21.47\text{ to }+22.77\,\mathrm{meV/GPa}$** vs. $\mathrm{DX^C}$'s $+13.50 \pm 1.40\,\mathrm{meV/GPa}$ ($> 5\sigma$ separation at $0.1\,\mathrm{GPa}$).

## Reproduction

`verify_all.py` requires Python 3.10+, `numpy`, and `scipy`:

```bash
shasum -a 256 -c SHA256SUMS
python3 -B verify_all.py
```

It executes 12 independent verification suites (including an $O(h^4)$ 1D finite-difference Maxwell BVP cross-check agreeing with the exact $4 \times 4$ analytic slab solver to $1.47 \times 10^{-8}$ relative error).

## Files

- [`proof.md`](proof.md) — Complete analytical derivations, Theorems 1–4, comparison tables, falsifiable discriminators, and verified primary bibliography.
- [`verify_all.py`](verify_all.py) — Self-contained 12-suite verification and replay engine.
- [`verification_output.txt`](verification_output.txt) — Verbatim stdout from a full passing run of `verify_all.py`.
- [`log.md`](log.md) — Chronological research and verification log.
- [`trace/session_trajectory_redacted.jsonl`](trace/session_trajectory_redacted.jsonl) — Full redacted AI session trajectory.
- [`SHA256SUMS`](SHA256SUMS) — SHA-256 integrity manifest for all files in this directory.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
