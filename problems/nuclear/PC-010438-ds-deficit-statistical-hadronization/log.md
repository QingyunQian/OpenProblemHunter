# Research and Verification Log — PC-010438

## Phase 1: Primary Literature Verification & Data Extraction
- Downloaded, unpacked, and directly verified the TeX/PDF sources of all five primary papers posing or constraining PC-010438:
  - Braun-Munzinger et al. (arXiv:2408.07496, JHEP 04 (2025) 058): extracted the SHMc open-charm systematics, the empirical $\gamma_s \simeq 0.63 \pm 0.10$ deficit of $D_s^+/D^0$ in pp/p-Pb, and the $c_{D^0} \approx 0.43$, $c_{\Lambda_c^+} \approx 0.205$ charm fractions.
  - Andronic et al. (arXiv:2604.07564): verified restatement of the $D_s^+$ deficit as an unresolved open issue in SHMc.
  - ALICE Run 3 proceedings (Chinu, arXiv:2608.28297): inspected all four pages including Run 3 $D_s^+/D^+$ multiplicity flatness in pp 13.6 TeV and $p_T$-differential collapse in 0–10% Pb-Pb 5.36 TeV.
  - PHSD transport study (Song, Bratkovskaya & Redlich, arXiv:2611.11569): checked fragmentation vs. coalescence across pp, O-O, and Pb-Pb.
  - ALICE excited $D_s^{**}$ measurement (arXiv:2409.11938): verified $D_{s1}(2536)^+/D_s^+$ and $D_{s2}^*(2573)^+/D_s^+$ flatness, consistency with LEP and TAMU SHM ($0.054$ and $0.076$ at $T_H = 170\ \mathrm{MeV}$), and the explicit cancellation of strangeness/charm corrections in excited-to-ground $c\bar{s}$ ratios.
- Downloaded and verified 19 supporting experimental and lattice/SHM sources (arXiv:1404.3888, 1606.07424, 1702.00766, 1812.08235, 1901.07979, 1902.08889, 2009.04844, 2011.14328, 2101.11793, 2104.12754, 2110.09420, 2110.10006, 2111.11948, 2211.14032, 2302.08501, 2308.04877, 2311.08490, 2405.14571, 2501.01300) to ensure every experimental value, uncertainty, LQCD pressure/diffusion coefficient, and canonical volume parameterization was verified verbatim from primary tables.

## Phase 2: SHMc Cascade & Exact 4D $(B,Q,S,C)$ Canonical Engine
- Implemented the full PDG 2024 + RQM open-charm decay cascade at $T_c = 156.5\ \mathrm{MeV}$ and verified core benchmarks against Andronic et al. (arXiv:2104.12754, Table 1): $D_s^+/D^0 = 0.3542$ (ref $0.3571$, $-0.81\%$), $D_s^+/D^+ = 0.8210$ (ref $0.8052$, $+1.96\%$), $D^+/D^0 = 0.4315$ ($-2.71\%$), $\Xi_c^0/D^0 = 0.0443$ ($+1.42\%$).
- Calibrated the missing RQM charm-baryon and charm-meson sectors to HotQCD LQCD partial pressures (arXiv:2501.01300: $+92\%$ baryons, $+15\%$ mesons), verifying exact zero shift of $D_s^+/D^0$ from charm baryons and $-15.12\%$ secondary shift from RQM charm mesons via OZI-allowed $D_s^{**} \to D^{(*)}K$ decays.
- Implemented the exact 4D $(B,Q,S,C)$ canonical partition function over 568 explicit hadron states via analytical $\phi_B$ Bessel integration (`scipy.special.ive`) and periodic 3D Fourier quadrature over $(\phi_Q,\phi_S,\phi_C)$.
- **Bug caught & fixed during benchmarking**: An initial benchmark against Chen & He (arXiv:2011.14328, Table 1 at $T = 170\ \mathrm{MeV}, V = 20\ \mathrm{fm}^3$) gave $\mathrm{CF}(\Lambda) = 0.480$ instead of $0.664$; inspection revealed a sign error on $\Lambda$'s strangeness argument `(-1, 0, -1, 0)` instead of `(-1, 0, +1, 0)` (since $\Lambda$ carries $B=+1, S=-1 \implies -q = (-1, 0, +1, 0)$). Fixing the sign immediately brought $\mathrm{CF}(\Lambda) = 0.67603$ ($+1.85\%$ vs. reference) and $\mathrm{CF}(D_s^+)/\mathrm{CF}(D^0) = 0.93613$ ($+0.37\%$ vs. reference), with quadrature convergence $4.85 \times 10^{-14}$ and zero charge-conjugation error.

## Phase 3: Analytical Discovery of the 4D Neutral-Pair Floor & Unified Dynamical Model
- Testing the small-volume limit of exact 4D $Z(B,Q,S,C; V_C)$ uncovered a key exact analytical theorem: unlike 1D strangeness-only projections ($C_1 \to 0$ as $V_C \to 0^+$), exact 4D conservation permits direct neutral $D_s^+ D_s^-$ pair compensation without an extra kaon, imposing a strict universal floor $\lim_{V_C \to 0^+} \mathrm{CF}(D_s^+)/\mathrm{CF}(D^0) = n(c\bar{s})/n(c\bar{u}) = 0.57994$ and $(D_s^+/D^0)_{\mathrm{4D\text{-}CE}} > 0.2100$ for all $V_C > 0$ (verified invariant to $\le 1.6 \times 10^{-4}$ at $g_c = 50$).
- Constructed the first-principles LQCD heavy-quark Damköhler thermalization + core–corona coalescence–fragmentation model (Model I) using continuum 2+1-flavor HotQCD $2\pi T D_s(T)$ (arXiv:2302.08501), 1D+3D cooling, disk-averaged escape chord $\langle L \rangle = \frac{8}{3\pi}R_\perp$, and geometric corona skin $d_{\mathrm{skin}} = 0.30\ \mathrm{fm}$.
- Conducted head-to-head fits comparing Model 0 (4D CE-SHMc), Model I (PDG-M and RQM-M), Model II (1D local $V_S^{(c)}$), and Model III (naive light core–corona). Verified that Model I achieves $\chi^2/\mathrm{dof} = 2.44/6$ ($p = 0.875$) on hadronic $D_s^+/D^0$ ($4.87/17$, $p = 0.998$ globally across all 18 open-charm points) and uniquely survives both ALICE Run 3 pp flatness and central Pb-Pb $p_T$-differential collapse.
- Ran the full standalone production script `verify_all.py` (6 modules, 55.7 s total runtime) and captured verbatim stdout in `verification_output.txt`, confirming `ALL 6 VERIFICATION MODULES PASSED` including the full $(T_c, \tau_0)$ sensitivity audit.


## Revision of 30 December 2026

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/14352#issuecomment-8212144764) · [Previous version](https://github.com/QingyunQian/OpenProblemHunter/tree/8318a025a03ef6edcb9fa722d02641c4786abb63/problems/nuclear/PC-010438-ds-deficit-statistical-hadronization). Following the review, only the four hadronic meson points enter the diagnostic. The electron–positron fragmentation level is an input. A local convolution criterion replaces the earlier all-volume claim.

Revised with OpenAI Codex (GPT-6). The prior session material is historical.
