# Research & Verification Log — PC-014097

## 1. Literature Verification & Exact Dataset Extraction
- Verified zero prior Physics Commons solutions under both `PC-014097` and `PC-14097`.
- Downloaded, opened, and verified nine primary papers directly from arXiv (including full TeX sources and original vector PDFs):
  - Heckötter *et al.* (`arXiv:2010.15459`, *Nat. Commun.* 2021) — main text, Supplementary Notes I–VII, and vector plots `SOM_Fig2.pdf`, `SOM_Fig4_2.pdf`, `SOM_Fig5.pdf`.
  - Minarik *et al.* (`arXiv:2508.05806`, 2025) — pulsed $2.33\,\mathrm{eV}$ above-gap blockade dynamics ($n = 2\text{--}7$).
  - Amer, Walther, and Robicheaux (`arXiv:2605.05171`, 2026) — breakdown of Debye screening when $\omega_{\mathrm{Ryd}} \gg \omega_p$ and collisional plasma lifetime scaling $\tau_n \propto \rho^{-1} n^{-7} T^{-1/2}$.
  - Walther, Krüger, Scheel, and Pohl (`arXiv:1807.05896`, *PRB* 2018) — $C_6$ coefficients and Fig. 2(a, b) benchmarks.
  - Stolz, Schöne, and Semkat (`arXiv:1709.00895`, *NJP* 2018) — microscopic exciton–phonon Hamiltonians, coupling constants, and Fig. 3 thermal ionization benchmarks.
  - Kazimierczuk *et al.* (`arXiv:1407.0691`, *Nature* 2014) — yellow $nP$ energies and linewidths.
  - Walther and Pohl (`arXiv:2003.14298`, *PRL* 2020) — measured linewidths $\gamma_{\mathrm{exp}}(n)$ (`fig1_SI.pdf`) and $L = 34\,\mu\mathrm{m}$ optical depths $OD_{\mathrm{exp}}(n)$ (`fig3.pdf`).
  - Panda *et al.* (`arXiv:2409.14960`, *PRB* 2025) — four-timescale dynamics ($\le 15\,\mathrm{ns}$, $100\text{--}300\,\mathrm{ns}$, $1\,\mu\mathrm{s}$, $10\,\mu\mathrm{s}$) and band-edge absorption $\alpha(E_g) \approx 34\,\mathrm{mm}^{-1}$.
  - Chakrabarti *et al.* (`arXiv:2410.07355`, *PRL* 2025) — direct $S, P, D$ lifetimes and $20\,\mathrm{ps}$ plateau at $n \ge 7$.
- Rejected and deleted three unrelated arXiv IDs initially returned by web search after direct inspection confirmed they were off-topic.
- Digitized exact experimental vectors directly from original PDF drawing streams (`SOM_Fig5(b)` cross-checked against raw slopes in `SOM_Fig5(a)` to constant ratio $4.565$; `SOM_Fig4_2`; `SOM_Fig2`; `fig1_SI`; `fig3`).

## 2. Iterative Derivation, Dead-Ends, and Numerical Fixes
1. **Radial wavefunctions (core divergence fix):** Initial inward Numerov integration for non-integer quantum defects diverged inside the centrifugal barrier for $l \ge 2$, corrupting $P \to D$ dipole moments. Replaced with exact analytical Kostelecký–Nieto radial wavefunctions ($l^* = l - \delta_l$, integer radial nodes $n_r = n - l - 1$) computed via dynamically rescaled Laguerre recurrence on $r = x^2$. Verified to $2.2\%$ on $15S\text{--}15S$ and $\sim 5\%$ across all 9 $|M|$-branches of $15P\text{--}15P$ against Walther *et al.* (2018) Fig. 2(a, b) after calibrating $\delta_S = 0.422$.
2. **Exact power-law blockade lineshape identity:** Derived the closed-form Mellin identity for $\mathcal{I}_k(d, Q)$ for arbitrary $V(r) = +C_k/r^k$ ($k > 3$) and Heckötter Fano asymmetry $Q$. Initial direct quadrature on $(0, \infty)$ showed $10^{-9}$ roundoff warning; resolved by algebraic partial-fraction cancellation removal plus $u = \tan^4\theta$ substitution, achieving $1.24 \times 10^{-15}$ max relative error.
3. **Free-carrier LA cooling & diffusion:** Fixed a dimensional factor-of-$\hbar$ typo in an early prototype script and added exact Bose-weighted LA momentum relaxation $\tau_p(E)$ to compute diffusive separation $\ell_{\mathrm{diff}} = 6.79\,\mu\mathrm{m}$ (electrons $\to 1\,\mathrm{meV}$) vs. Onsager radius $r_O = 1.650\,\mu\mathrm{m}$, proving photoexcited pairs separate into an unbound plasma before binding.
4. **Exact regular Coulomb continuum capture (replacing origin Sommerfeld):** Early prototype used the $r \to 0$ Sommerfeld enhancement $S_C(k) = |\psi_k(0)|^2$ for all radii, which overestimated high-$n$ capture by $> 100\times$ ($0.20\,\mathrm{cm^3/s}$) and inflated Saha ionization. Replaced with exact outward-Numerov regular Coulomb continuum wavefunctions $F_{l_k}(\eta, kr)$ via the $r = x^2$ singularity-free transformation (verified to $1.40 \times 10^{-4}$ against exact $S_C(k)$ and $4.44 \times 10^{-4}$ WKB drift up to $l = 20$). This reduced $B_{\mathrm{tot}}(1.35\,\mathrm{K})$ to the physically rigorous $4.958 \times 10^{-4}\,\mathrm{cm^3\,s^{-1}}$, matched Stolz (2018) Fig. 3 Saha ionization ($\hbar\Gamma_{\mathrm{ion}}(20P) = 1.60 \times 10^{-3}\,\mu\mathrm{eV}$), and raised the bimolecular crossover $P_{\mathrm{bim}}(1\,\mathrm{ns})$ to $3.54\,\mathrm{mW}$.
5. **Multipole truncation sensitivity in master equation:** Truncating bound–bound transitions at $|\Delta l| \le 2$ artificially doubled Scenario A's excited-manifold residence time ($14.76\,\mathrm{ns}$ vs. $6.30\,\mathrm{ns}$). Retained full $|\Delta l| \le 3$ transitions for $n_j \ge 4$ (and up to $l'' = 6$ for $n_j \le 3$) in `verify_all.py`, and checked basis convergence from $N_{\max} = 20$ (211 states) to $N_{\max} = 24$ (301 states).
6. **Discovery of the triple no-go and positive resolution:** The full $10 \times 211$ exact $C_6 + C_3$ kernel established that all microscopic bound cascades scale only as $n^{3.86\text{--}4.30}$ and are $41\times\text{--}291\times$ too weak in absolute magnitude, while unconstrained global NNLS caps at $\le n^{5.72}$ across all four quantum-defect parameterizations. Conversely, non-perturbative multi-shell ($n-1, n, n+1$) point-charge Stark diagonalization for unscreened quasi-static free carriers ($t_{\mathrm{fly}}/\tau_{\mathrm{coh}} = 5.4\text{--}6.3$) simultaneously matched $\beta(n) \propto n^{6.902}$ (ratio $505.6$ vs. $493.8$, RMS $17.5\%$), $\Delta E/(\hbar\gamma) = 0.467$ (exp $0.470$), and absolute lifetime $\tau_{\mathrm{eh}}^{\mathrm{fit}} = 5.59\,\mathrm{ns}$.

## 3. Final Verification
- Executed standalone `verify_all.py` cleanly on remote scientific compute node (single-threaded BLAS) and saved full output to `verification_output.txt`.
- Result: `ALL VERIFICATION CHECKS PASSED (elapsed: 203.87s)`.


## Revision of 31 December 2026

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/15376#issuecomment-8230764137) · [Previous version](https://github.com/QingyunQian/OpenProblemHunter/tree/6b14025f35576e511117577d98f3addce9f94570/problems/optics-photonics/PC-014097-cu2o-rydberg-exciton-populations). I replace the invalid universal slope and endpoint caps by a test of the complete ten-component response. I withdraw the convergence and zero-crossing agreement claims.

Revised with OpenAI Codex (GPT-6). The prior session material is historical.
