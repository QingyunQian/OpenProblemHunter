# Research, Computation, Debugging, and Verification Log — PC-006198

This log records the complete chronological research workflow, independent software engineering, scientific bugs discovered and resolved during development, and final verification results for **PC-006198** (*Chemical group trends for superheavy elements beyond oganesson*).

---

## Phase 1 — Primary Literature Verification & Data Acquisition

1. **Direct Literature Audit:**
   - Retrieved and inspected the full LaTeX source (`ReviewPaper.tex`), bibliography (`ReviewPaper.bbl`), and figures (`Fig1_PT.pdf`, `Fig26_Ionization.pdf`, `Fig27_VP.pdf`, `Fig31_Placements2.pdf`) of Smits, Düllmann, Indelicato, Nazarewicz & Schwerdtfeger (2024, *Phys. Rep.* **1035**, 1–57; `arXiv:2301.02553`), as well as Godbey et al. (2025, *J. Phys. G*; `arXiv:2510.21102`, §2.3 & Fig. 2).
   - **Audit catch:** Several candidate arXiv numbers initially checked (`1506.03853`, `1804.06040`, `1906.07922`, `2001.09427`) turned out to correspond to unrelated papers upon opening and were immediately discarded. Verified primary citations (Pyykkö 2011; Nefedov et al. 2006; Fricke, Greiner & Waber 1971; Umemoto & Saito 1996; Eliav et al. 1998, 2002; Dognon & Pyykkö 2017; Indelicato, Bieroń & Jönsson 2011; Schwerdtfeger, Smits & Pyykkö 2020) were extracted directly from the opened bibliography and primary DOIs.
2. **Primary Experimental Datasets Downloaded:**
   - Downloaded 11 official NIST Atomic Spectra Database (ASD) TSV tables (`data/nist/*.tsv`) covering all 36 Period 4–7 lighter homologue candidates (`Sc–Mn`, `Y–Tc`, `La–Pm`, `Eu–Er`, `Hf–Re`, `Al`, `Hg`, `Tl–Po`, `Ba`, `Ra`, `Ac–Np`, `Am–Fm`).
   - Downloaded 47 official NIST-JANAF SRD-13 plain-text thermochemical tables (`data/janaf/*.txt`) for $\mathrm{F(g)}, \mathrm{F}^-(\mathrm{g}), \mathrm{F}_2(\mathrm{g})$, gaseous metal atoms, and 26 benchmark gas-phase metal fluorides (`AlF1–3`, `TiF1–4`, `ZrF1–4`, `MoF1–6`, `BaF1–2`, `WF1,6`, `HgF1–2`, `PbF1,2,4`).

---

## Phase 2 — Pillar 1: 4-Component DKB Dirac–Coulomb–Breit + QED + $M_J$-CI + sMBPT2 Solver

1. **Initial Implementation & Unit-Test Debugging (`src/dcb_qed_atom.cpp`):**
   - Built a from-scratch C++17 + OpenMP 4-component atomic solver using Shabaev Dual Kinetic Balance (DKB) order-7 B-splines, two-parameter finite Fermi nuclei, exact Slater–Gaunt Coulomb $R^k$ and frequency-independent transverse Breit $B^k$ integrals, finite-nucleus Uehling vacuum polarization, Flambaum–Ginges radiative self-energy, exact $M_J$-block Configuration Interaction, and RPA-screened $Q$-space MBPT2.
   - **Bug 1 (Spurious DKB origin state):** An initial asymmetric DKB spline layout ($n_+ \ne n_-$) produced an origin-localized spurious state in $\mathrm{U}^{91+}(1s)$. Switching to a strictly symmetric DKB layout ($n_+ = n_-$) with exact non-integrated-by-parts symmetrized Dirac kinetic blocks resolved the issue immediately ($\mathrm{U}^{91+}(1s)$ converged cleanly to $-132086.52\,\mathrm{eV}$).
   - **Bug 2 (Finite-nucleus Uehling radial factor):** The first finite-nucleus spherical-shell convolution used a $4\pi$ factor instead of the exact spherical-shell integral factor $2\pi$, doubling the vacuum polarization shift. Correcting the prefactor brought $\mathrm{U}^{91+}(1s)$ Uehling VP to $-93.82\,\mathrm{eV}$ vs the $-93.6\,\mathrm{eV}$ literature benchmark ($0.2\%$ agreement).
   - **Bug 3 (Slater–Condon double-excitation fermion sign):** In the $M_J$-CI builder, the `ndiff == 4` matrix element inserted pairs `(q1, q2)` in forward order rather than reverse order `(q2, q1)`, introducing occasional sign flips. Reversing the insertion order restored exact Hermitian CI spectra verified against analytical LS/$jj$ multiplets.
   - **Bug 4 (Open-shell $k=0$ monopole MBPT2 intruder):** Generating virtual orbitals in a raw $V^{N-1}$ potential without projecting out occupied open-shell DHF orbitals produced non-zero occupied–virtual overlaps and spurious $-12$ to $-28\,\mathrm{eV}$ $k=0$ monopole correlation shifts in `E123`, `E125`, and `E133`. Replacing the virtual generator with exact orthogonal-complement projection $F_{\mathrm{orth}} = Q^T F_v Q + \sum_a \varepsilon_a (S c_a)(S c_a)^T$ enforced $|\langle \mathrm{occ} | \mathrm{virt}\rangle| < 10^{-15}$ and completely eliminated all monopole intruders.
   - **Bug 5 (Coarse exponential B-spline bias on 2-node $6f$ vs 0-node $5g$):** An initial coarse mesh (`n_int = 32`, `r_first = 1.5e-6`, step ratio $1.75$) placed only 4 spline intervals in $[0.2, 3.0]\,a_0$, yielding a $+9.05\,\mathrm{Ha}$ hydrogenic ($+13\,\mathrm{eV}$ neutral) discretization error on the 2-node $6f_{5/2}$ orbital while leaving the 0-node $5g_{7/2}$ orbital accurate—artificially pushing $5g$ occupation prematurely down to $Z = 123\text{--}124$. Catching this via a hydrogenic Sommerfeld diagnostic on $6f_{5/2}$ vs $5g_{7/2}$ and refining to `n_int = 48, r_first = 4e-5` (ratio $1.35$, reducing hydrogenic errors to $1.5\times 10^{-3}\,\mathrm{Ha}$ for $6f$ and $2.6\times 10^{-5}\,\mathrm{Ha}$ for $5g$) immediately reproduced all eight literature neutral ground states across $Z = 121\text{--}126$ and $Z = 133\text{--}134$ (`E124` cleanly $5g^0$; `E125` true $5g_{7/2}^1$ onset!).
2. **Validation & Superheavy Survey Execution:**
   - Validated 32 experimental NIST ASD $\mathrm{IP}_1\text{--}\mathrm{IP}_6$ transitions across `La, Ce, Tl, Pb, Ac, Th, U` (`src/validate_homologues.cpp`): pure `DCBQ+CI` RMS $= 1.710\,\mathrm{eV}$, correlated `+sMBPT2(RPA)` RMS $= 1.320\,\mathrm{eV}$; $\mathrm{Ubn}$ ($Z=120$) $\mathrm{IP}_1 = 5.691$ vs $5.851\,\mathrm{eV}$; $\mathrm{E121}$ $\mathrm{IP}_{1\text{--}3} = 4.880, 12.157, 17.896$ vs $4.447, 11.6, 18.2\,\mathrm{eV}$.
   - Completed full $q = 0\text{--}+6$ configuration surveys for `E121–E126, E133–E134` (`src/solve_superheavy.cpp`, archived in `data/results/sh_*.json`), discovering the high-cation $5g_{9/2}^1$ crossover in $\mathrm{E134}^{5+}$ ($-0.31\,\mathrm{eV}$) and $\mathrm{E134}^{6+}$ ($-2.01\,\mathrm{eV}$) vs $\mathrm{E133}^{6+}$ ($+3.36\,\mathrm{eV}$), and verifying $\le 10.2\,\mathrm{meV}$ finite-nuclear-size isotope invariance across $\Delta A = +10/+12$.

---

## Phase 3 — Pillar 2A: 4-Component RDVM Molecular Fluoride Solver

1. **Implementation & Convergence Debugging (`src/rdvm_fluoride.cpp`):**
   - Built an independent 4-component Relativistic Discrete Variational Dirac–Kohn–Sham (VWN5-LDA, Lebedev-50 × 18-pt Chebyshev Becke grid) solver. Verified Lebedev-50 4-spinor $g/f/p$ orthonormality to $1.11\times 10^{-15}$.
   - **Bug 6 (Non-SCF DHF/LDA reference mismatch & unsubtracted $E_{\mathrm{proj}}$):** Initial tests using DHF atomic spinors inside a VWN5-LDA molecular Hamiltonian without subtracting $E_{\mathrm{proj}}$ and without recomputing the final $q_{\mathrm{new}}$-consistent $V_{\mathrm{coul,SCC}}$ produced spurious negative dissociation energies. Upgrading the atomic templates to exact self-consistent 4c-DKS spinors with explicit semi-core `sp` shells, subtracting $E_{\mathrm{proj}}$, and enforcing exact $q_{\mathrm{new}}$-consistent $V_{\mathrm{coul,SCC}}$ in the Harris–Foulkes / Baerends–Ellis–Ros binding functional yielded physically accurate bond energies ($D_e(\mathrm{F}_2) = 5.880\,\mathrm{eV}$; exact chemical oxidation walls for `LaF3 < LaF4`, `AcF3 < AcF4`, `ThF4 < ThF5`, `UF6 = -30.04 eV`, `WF6 = -31.02 eV`, `PbF2` inert $6s^2$ pair).
   - **Diagnostic 7 (Unoccupied $5g_{9/2}$ / $4f_{7/2}$ LDA self-interaction sink):** All-valence 4c-RDVM converged cleanly for `La, Ce, Hf, W, Tl, Pb, Ac, Th, U, Np, Bk, E121–E124`, `E125F6` (proving `pop(5g7/2) = 1.05`, `BO = +0.03` spectator behavior), and `E133F2–F4` (proving `pop(5g7/2) = 7.99`, `BO = 0.00` and persistent `8s^2` lone pair), while exposing classic VWN5-LDA self-interaction charge sloshing into unoccupied $5g_{9/2}$ in `E133F5–6` and `E134F2–6` (and unoccupied $4f_{7/2}$ in `TbF4`). Freezing the already-proven zero-bonding spectator core (`Tb_sc, E125_sc, E133_sc, E134_sc`) yielded smoothly converged reaction series confirming the `TbF3 < TbF4` wall and showing `E134_scFk` systematically $1.2\text{--}1.8\,\mathrm{eV}$ less exothermic than `E133_scFk`.

---

## Phase 4 — Pillar 2B & Pillar 3: Gas-Phase Thermochemistry and Multidimensional Classification

1. **Relativistic Born–Haber Calibration (`src/born_haber_fluorides.py`):**
   - **Bug 8 (Variational $1/R^4$ polarizability collapse):** An initial free-$R$ variational optimization with undamped $-1/R^4$ anion polarization suffered catastrophic short-range collapse for high charges (e.g., $\mathrm{AlF}_6$). Replacing it with the exact equilibrium Born–Landé $(1 - \rho_{\mathrm{bm}}/R_k)$ relation plus Thole-damped self-consistent dipole depolarization lowered the 26-fluoride NIST-JANAF calibration RMS from $9.65\,\mathrm{eV}$ to $2.867\,\mathrm{eV}$ ($0.860\,\mathrm{eV/bond}$) and entropy RMS to $13.32\,\mathrm{J/(mol\cdot K)}$, recovering 8/8 calibration elements and out-of-sample Group 3–7, lanthanide, actinide, and inert-pair $6p$-block oxidation ceilings.
2. **Multidimensional Group-Trend Classifier (`src/classify_group_trends.py`):**
   - **Bug 9 (NIST closed-core parser & ratio-based IP jump sensitivity):** Initial parsing missed NIST shorthand cores like `[Hg].6p6` ($\mathrm{Ac}^{3+}$) and `[Cd].5p6` ($\mathrm{La}^{3+}$), and a naive ratio $\mathrm{IP}_{k+1}/\mathrm{IP}_k$ misidentified $\mathrm{IP}_2/\mathrm{IP}_1$ as the largest jump for `E121`. Using exact closed-shell electron counts ($10, 18, 36, 54, 78, 86$) and absolute ionization increments $\Delta\mathrm{IP}_k = \mathrm{IP}_{k+1} - \mathrm{IP}_k$ with core-break criterion $\Delta\mathrm{IP}_k > 2.0\,\mathrm{median}(\Delta\mathrm{IP})$ cleanly separated true $[\mathrm{Og}]$-core breaks (`E121–E123`) from smooth valence ramps (`E124–E125, E133–E134`).
   - Verified 100% oxidation-state invariance across all four $(T, P_{\mathrm{F}_2})$ regimes (`298.15 K / 1 bar`, `600 K / 1 bar`, `1000 K / 1 mbar`, `1200 K / 1 nbar`), pure `DCBQ+CI` vs `+sMBPT2` IPs, and 2,000-draw Monte Carlo perturbations ($99.0\text{--}100.0\%$ confidence).

---

## Phase 5 — End-to-End Automated Verification and Packaging

- Assembled `verify_all.py` to compile and execute live 4-component atomic unit tests, live 4-component RDVM molecular fluoride replays (`LaF1–4`, `E121F1–4`), full Pillar 1 dataset/isotope audits, and live Pillar 2B/Pillar 3 replays from raw NIST ASD & NIST-JANAF data tables.
- Executed `verify_all.py` cleanly, archiving exact stdout in `verification_output.txt`, exported the complete redacted session trajectory to `trace/session_trajectory_redacted.jsonl`, generated `SHA256SUMS`, and passed all repository hygiene, privacy, and checksum gates.
