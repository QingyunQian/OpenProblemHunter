# Investigation & Verification Log — PC-012504

## Summary of Research Progression

1. **Literature Verification:** Directly fetched and opened all 5 cited sources (`arXiv:2609.21375` Sec. V posing PC-012504, Liu et al. *Nat. Phys.* **17**, 704–709, 2021, Yang et al. *Phys. Rev. X* **10**, 011059, 2020 / `arXiv:2104.03688`, Hashemi & Mittal *Sci. Adv.* **11**, eadu6554, 2025 / `arXiv:2506.00127`, and Liu et al. `arXiv:2610.12867`, 2026), cross-checking all DOIs and arXiv entries via arXiv API and CrossRef.
2. **Core Analytical & Numerical Resolution (Theorems 1–4):**
   - Established the pre-comb linear TRS-broken photonic Haldane honeycomb operating bias ($C = B = \pm 1$, $+21.0\text{ dB}$ linear nonreciprocal isolation, exact mirror-chirality identity) and uncovered the intrinsic chiral-edge dispersion curvature dichotomy ($D_{2,\mathrm{edge}} > 0$ in the lower gap, $D_{2,\mathrm{edge}} < 0$ in the upper gap) (Theorem 1).
   - Constructed Architecture I (pure single-band `Hex L=8`, $N=384$ resonators, zero auxiliary dimensions): exact periodic chiral perimeter soliton (`5.370e-7` return error, 23 lines $>-40\text{ dB}$, $|g^{(1)}|=0.999999999999$, `92.69%` edge confinement), proved full $2N=768$ Arnoldi Floquet stability ($|\mu_k| \le 0.954118 < 1$), exact chirality reversal, and immunity to missing outer site 304 (Theorem 2).
   - Constructed Architecture II (multi-FSR `Hex L=5`, $9{,}600$ modes): proved 515-pair transverse Bogoliubov stability in the upper-gap normal-edge mode, demonstrated full 9,600-mode formation from 2% broadband noise (37 lines $>-40\text{ dB}$, $|g^{(1)}|=0.9999999448$, `97.96%` edge confinement, `99.930%` chiral-gap projection), chirality reversal, outer microring deletion immunity, resilience to dispersive NNN waveguide links ($\phi(\mu)\in[0.30\pi, 0.70\pi]$), and spontaneous single-port CW laser detuning sweep from vacuum noise (Theorem 3).
   - Proved topological necessity via the reciprocal $\phi=0$ contrast (Theorem 4).

## Independent Audit & Replay

- Audited all 5 references verbatim against arXiv API and CrossRef metadata, with zero `.tex` line numbers in `proof.md`.
- Independently re-ran `PYTHONDONTWRITEBYTECODE=1 python3 -W error::SyntaxWarning -B verify_all.py` from scratch with zero errors and zero warnings.
- Verified `shasum -a 256 -c SHA256SUMS` and strict zero-leak audit (`0` hits) before publishing.
