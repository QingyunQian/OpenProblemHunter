# Research & Verification Log — PC-013870

**Problem:** PC-013870 — *Survival of $r$-process progenitors to transactinides during beta decay*
**Field:** Nuclear physics (`nuclear`)
**Author:** Qingyun Qian (The Hong Kong University of Science and Technology (Guangzhou))

---

## Chronological Research Record

### Phase 1 — Literature Inspection & Official Benchmark Verification
1. Retrieved the official Physics Commons problem statement for PC-013870 and downloaded the full source manuscripts of the core papers posing and framing the benchmark:
   - E. M. Holmbeck, T. M. Sprouse, and M. R. Mumpower, *Eur. Phys. J. A* **59**, 28 (2023) (`arXiv:2304.01850`), including figures `decay_fission_paths_frdm2012.pdf`, `decay_fission_paths_nif_frdm2012.pdf`, `Zchains.pdf`, `fission_barriers_contours.pdf`, and `macs_v_n_Z93.pdf`.
   - E. M. Holmbeck et al., *Astrophys. J. Lett.* **951**, L13 (2023) (`arXiv:2304.02125`), including superheavy kilonova epoch tables (`7 hours`, `1 day`, `1 week`, `1 month`).
   - A. Ravlić and W. Nazarewicz, *Weak decays in superheavy nuclei* (`arXiv:2409.04620`), inspecting Figure 3 on first-forbidden ($1^-$) dominance in neutron-rich Rf $\beta^-$-decay half-lives ($T_{1/2}(^{290}\mathrm{Rf}) \approx 16\,\mathrm{s}$ vs. `SkO'` $\sim 3\,\mathrm{s}$ and `D3C*` $\sim 0.1\,\mathrm{s}$).
   - A. Ross et al., *Kilonova Signatures of Nuclear Mass Model and Composition Variations* (`arXiv:2611.36702`), verifying PRISM mass/barrier combinations and Karpov (2012) spontaneous fission defaults.
   - M. R. Mumpower et al., *Astrophys. J.* **869**, 14 (2018) (`arXiv:1802.04398`); N. Vassh et al., *J. Phys. G* **46**, 065202 (2019) (`arXiv:1810.08133`); T. Marketin, L. Huther, and G. Martínez-Pinedo, *Phys. Rev. C* **93**, 025805 (2016) (`arXiv:1507.07442`).

### Phase 2 — Verbatim Published Nuclear Data Assembly & Integrity Audit
2. Assembled 16 verbatim published nuclear data tables covering the heavy and superheavy domain ($88 \le Z \le 118$, $136 \le N \le 226$) into the reproducible offline bundle `data/nuclear_data_heavy.json.gz` (256.8 KB):
   - **Masses (4 models):** `FRDM2012` (Möller et al. 2016), `HFB-27` (Goriely et al. 2013), `BSkG3` (Grams et al. 2023), `WS4` (Wang et al. 2014).
   - **Fission barriers (5 models):** `FRLDM2015` (Möller et al. 2015), `HFB-14` (Goriely et al. 2009 / TALYS `hfbpath`), `BSkG3` (IAEA RIPL-4 `barriers-bskg3.dat`), `ETFSI` (Mamdouh et al. 2001 / TALYS `mamdouh`), and `WMM` (Jachimowicz et al. 2021 / IAEA RIPL-4 `superheavy_saddles_Bf_WMM.dat`).
   - **Weak decays & $\beta$-delayed fission:** `QRPA2019` and `P_xn` (Möller et al. 2019), `BeoH 3.5.0` QRPA+HF $P_{jn}, P_{jf}$ (Mumpower et al. 2018/2022), `D3C*` RHB+RQRPA (Marketin et al. 2016).
   - **Neutron-induced reactions & experiment:** `Panov 2010` $(n,f)$ rates, `JINA REACLIB` $(n,\gamma)$ rates, and `NUBASE2020` experimental ground-state decay modes and 61 measured $Z \ge 90$ SF partial half-lives.
3. **Domain boundary & barrier audits caught two important real-data subtleties:**
   - Cross-checking `FRLDM2015`, `HFB-14`, and `ETFSI` against the published PRISM fission-hotspot barrier tables of Vassh et al. (2019) yielded exact `0.0000 MeV` agreement across all 73/73 overlapping $Z \ge 90$ reference nuclides (and 663/663 across the broader overlap).
   - Inspecting TALYS `hfbpath` revealed that native microscopic `HFB-14` barriers stop at $Z = 109$ (TALYS pads $Z \ge 110$ with a flat `2.50 MeV` placeholder), while `WMM` covers $Z \ge 98, N \le 192$. Both domain boundaries are explicitly respected and documented (`WMM` benchmarked on $^{290}\mathrm{Cf}$, $Z=98, N=192$).

### Phase 3 — Major Scientific Discoveries & Model Debugging
4. **Forensic discovery resolving the Holmbeck et al. (2023) Fig. 12 $^{304}\mathrm{Cm} \to {}^{290}\mathrm{Ds}$ paradox (Theorem 2):**
   - Tracing the rounded-$\langle n\rangle$ path from $^{304}\mathrm{Cm}$ $(96,208)$ using Möller (2019) $P_{xn}$ reproduces the exact 14-step dashed path ending at $^{290}\mathrm{Ds}$ $(110,180)$ shown in Fig. 12(a) of Holmbeck et al. (2023).
   - Initial exact 2D absorbing-chain calculation under `FRDM2012+FRLDM2015` with Mumpower `BeoH 3.5.0` gave $P_{\mathrm{hit}}(Z \ge 104 \mid {}^{304}\mathrm{Cm}) = 1.921 \times 10^{-10}$ and $P_{\mathrm{hit}}(^{290}\mathrm{Ds} \mid {}^{304}\mathrm{Cm}) = 0$, sharply below the `"about 0.1%"` quoted in Fig. 12(a) yet consistent with PRISM's own Fig. 14 (`Zchains.pdf`).
   - Re-reading line 701 of `arXiv:2304.01850` verbatim (*"taking the ratio of the $\beta$-decay rate to the sum of the $\beta$-decay, $\beta$-delayed, and spontaneous fission rates"*) revealed the exact cause: the Fig. 12 diagnostic evaluated $\tilde{p}_i^{\mathrm{diag}} = \lambda_\beta^{\mathrm{tot}} / (\lambda_\beta^{\mathrm{tot}} + P_{\beta f}\lambda_\beta^{\mathrm{tot}} + \lambda_{\mathrm{sf}})$, which double-counts $\lambda_{\beta f}$ inside $\lambda_\beta^{\mathrm{tot}}$ and floors pure $\beta\mathrm{df}$ walls ($P_{\beta f} \to 1$) at $0.500$ (directly visible as the teal `0.50` plateau in Fig. 12a). Multiplying $\tilde{p}_i^{\mathrm{diag}}$ over the 14 steps yields `0.1213%`, reproducing `"about 0.1%"` verbatim. Replacing $\tilde{p}_i^{\mathrm{diag}}$ with the disjoint channel probability $(1 - P_{\beta f})\lambda_\beta^{\mathrm{tot}}/(\lambda_\beta^{\mathrm{tot}}+\lambda_{\mathrm{sf}}+\lambda_\alpha)$ and exact 2D multi-neutron branching resolves the discrepancy between Fig. 12 and Fig. 14 completely.
5. **Discovery of the $A = 290$ $\beta$-stability shift in `BSkG3` (Theorem 5):**
   - Initial `BSkG3` runs returned identically `0.0` for $^{290}\mathrm{Rf} \to {}^{290}\mathrm{Ds}$ despite high survival to $Z = 108$. Checking $Q_{\beta^-}(^{290}\mathrm{Hs})$ across all four mass models revealed $Q_{\beta^-}(^{290}\mathrm{Hs}) = -0.890\,\mathrm{MeV} < 0$ in `BSkG3` (vs. $+0.890, +0.754, +1.034\,\mathrm{MeV}$ in `FRDM2012`, `HFB-27`, `WS4`), so the $A=290$ isobaric chain terminates at $\beta^-$-stable $^{290}\mathrm{Hs}$ ($Z=108$) in `BSkG3`!
6. **Numerical & statistical bugs caught and fixed during development:**
   - *Dense `scipy.linalg.expm` overflow:* Extreme spontaneous fission rates ($\lambda_{\mathrm{sf}} \sim 10^{20}\,\mathrm{s}^{-1}$) caused dense matrix exponentials to overflow (`-1.98e159`). Replaced by exact BFS-subgraph L-stable Alexander `SDIRK2` (with block-LU reuse for autonomous generators) cross-verified against `scipy.integrate.solve_ivp('Radau')`, sparse LU $(\mathbf{I}-\mathbf{Q})^{-1}\mathbf{r}$, and $10^6$-trajectory Gillespie Monte Carlo (`abs_diff = 1.67e-16` vs. `Radau`, `3.89e-16` vs. `SDIRK2`, `z = 0.83 sigma` vs. Gillespie MC).
   - *Multicollinearity in NUBASE2020 SF regression:* Unconstrained OLS on $(B_f, Z^2/A, \mathbb{1}_{\mathrm{odd}A}, \mathbb{1}_{\mathrm{oo}})$ produced unphysical negative barrier slope (`c1 = -0.12`) on `BSkG3` and negative `h_oo` (only $\le 2$ odd-odd measured SF emitters). Fixed by enforcing the physical Hill–Wheeler WKB barrier penetration slope $c_1 = 2\pi / (\ln 10 \cdot \hbar\omega_f) = 3.638\,\mathrm{dex/MeV}$ ($\hbar\omega_f = 0.75\,\mathrm{MeV}$) with a unified odd-nucleon hindrance parameter `h_odd`.
   - *Dyson SDIRK2 stage accuracy:* Midpoint single-LU SDIRK2 gave `6.3e-2` relative error on $10^{-5}\,\mathrm{b}^{-1}$ finite-difference Dyson checks; restoring exact two-stage `(M1, M2)` LU (`exact_sdirk=True`) reduced the maximum Dyson discrepancy across all five test cases (including the negative capture-enhancement case $\sigma_{\mathrm{eff}} = -0.0003\,\mathrm{b}$) to `6.25e-4`.
   - *SDIRK2 large-step tail damping on live $^{290}\mathrm{Ds}$:* Coarse log-stepping at $t = 10^6\,\mathrm{s} \gg T_{1/2}(^{290}\mathrm{Ds})$ caused a factor-of-3 tail offset between `Base` and `tau_n=0` in the Dual-Role table; switching the non-absorbing late-time leg to adaptive `Radau` at $t_{\mathrm{end}} = 10^5\,\mathrm{s}$ achieved exact 5-digit consistency (`2.7473e-01` vs. `2.7473e-01`).
   - *Sobol DP vectorization, grid alignment & lower-$N$ boundary:* Pure-Python 14,000-sample Sobol evaluation exceeded timeout; vectorizing the exact acyclic row-by-row backward solver across `M = 2,000` samples in NumPy reduced 14,000 exact solves to $< 1\,\mathrm{s}$. Center-point cross-checks against the full sparse `BSkG3` absorbing chain subsequently caught two subtle discretization errors: (i) an initial `gamma_gt` grid `[0.35, 0.90, 1.45]` at `n_grid = 30` missed the calibrated default `gamma_gt = 1.25` (`0.13 dex` offset), fixed by using `[0.25, 0.75, 1.25, 1.75]` at `n_grid = 36` (dropping $^{304}\mathrm{Cm}$ center error to `0.0000 dex`); and (ii) `sub_n = (178, 210)` clipped the $N = 172\text{--}177$ delayed-neutron tail of $^{294}\mathrm{Pu}$ (`0.149 dex`), fixed by extending the Sobol grid to `sub_n = (170, 210)` so both $^{304}\mathrm{Cm}$ and $^{294}\mathrm{Pu}$ match the full sparse network to `0.0000 dex`.

### Phase 4 — Final Verification & Publication Packaging
7. Executed the complete end-to-end offline verification suite `verify_all.py` (Sections 1–6, all 16 assertions passing with zero failures), saved full verbatim output to `verification_output.txt`, exported and strictly redacted the full session trajectory to `trace/session_trajectory_redacted.jsonl`, generated `SHA256SUMS`, and passed repository CI `check_repo.py`.


## Revision of 31 December 2026

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/15354#issuecomment-8230747123) · [Previous version](https://github.com/QingyunQian/OpenProblemHunter/tree/9e4e59bd04234276da75aa24403017034d462cd0/problems/nuclear/PC-013870-rprocess-transactinide-survival). The original comparison changed two inputs simultaneously. I withdraw its first-forbidden attribution, the universal neutron-number trend and the claim of reconciliation with Holmbeck et al.

Revised with OpenAI Codex (GPT-6). The prior session material is historical.
