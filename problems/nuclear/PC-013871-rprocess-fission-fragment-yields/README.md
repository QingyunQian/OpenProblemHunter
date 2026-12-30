# PC-013871: Fragment Mass and Charge Yields from $r$-Process Fission Beyond $N = 184$

Complete analytical and multi-model computational resolution of Physics Commons problem **PC-013871** (*"Fragment mass and charge yields from r-process fission beyond N = 184"*).

## Summary of Main Results

We formulate and verify the exact linear transfer pipeline from scission-point primary yields $Y_{\mathrm{pri}}(Z_0, A_0 \mid Z_p, A_p, E^*)$ through instant dripline neutron shedding, exact backward-DP Weisskopf–Ewing prompt neutron evaporation, optional freeze-out neutron capture, and exact absorbing-Markov $\beta^- x n$ decay $T_{\mathrm{dec}} = R(I-Q)^{-1}$ (11,307 nuclide states, unitarity error $2.22 \times 10^{-16}$) to final $\beta$-stable deposited abundances $Y_{\mathrm{dep}}(Z, A)$, across **five physical fission-yield models** (`FRLDM-Pub`, `FRLDM-MPE`, `SSP-FRDM`, `BSM-2D` compiled C++17 OpenMP random walks, `GEF-MC`) plus a symmetric control (`SYM-5050`), calibrated against `ENDF/B-VIII.0` actinide yields and the $^{258}\mathrm{Fm}(\mathrm{sf})$ transition and propagated over all four `Vassh et al. (2019)` $r$-process flow ensembles (`FRDM12`, `TF/GEF`, `HFB17`, `ETFSI`):

- **Primary yields and deposited abundances are fundamentally distinct:** Beyond $N = 184$, fission releases $\bar\nu_{\mathrm{tot}} = 11.20\text{--}20.82$ total neutrons per fission and shifts proton numbers upward by $\Delta\bar Z_\beta = 6.6\text{--}10.1$ per fragment. For $^{294}\mathrm{Pu}^*$, **exactly $0.00 \times 10^0$** of primary $Z_0 \in [44, 47]$ stays in $Z \in [44, 47]$ after decay (landing at $\langle Z_{\mathrm{fin}}\rangle = 53.53$), while final Ru–Ag ($Z \in [44, 47]$) comes from primary $\langle Z_0\rangle = 35.60$. In `ETFSI` symmetric fission (`SYM-5050`), $0.8557/\mathrm{fission}$ primary fragments fall in $A \in [150, 165]$, yet $0.0000/\mathrm{fission}$ survive there after emitting $\bar\nu_{\mathrm{tot}} = 22.25$ neutrons.
- **Rare-earth deposition ($A \in [150, 165]$) is robust across all asymmetric models:** On the baseline `FRDM12` $N > 184$ ensemble ($\langle A\rangle = 281.2$, $\langle N\rangle = 187.5$, $\langle E^*\rangle = 1.25\,\mathrm{MeV}$), all five asymmetric physics models agree within **$1.31\times$** at $Y_{\mathrm{dep}}(A \in [150, 165]) = 0.1806\text{--}0.2367/\mathrm{fission}$ ($0.1806\text{--}0.3389/\mathrm{fission}$ across all four nuclear flow models).
- **Light $A \in [105, 110]$ deposition drives the dominant theoretical uncertainty ($8.61\times$):** On `FRDM12` $N > 184$, $Y_{\mathrm{dep}}(A \in [105, 110]) = 0.0098\text{--}0.0842/\mathrm{fission}$ (`FRLDM-MPE`: $0.0842$, `FRLDM-Pub`: $0.0786$, `GEF-MC`: $0.0316$, `BSM-2D`: $0.0127$, `SSP-FRDM`: $0.0098$), giving co-production ratio $\mathcal{R}_{L/H} = 0.041\text{--}0.358$ ($0.02\text{--}0.38$ across all flow models), while nuclear flow/barrier choice ($1.34\times$), charge polarization ($1.07\times$), TXE sharing ($1.06\times$), $\pm 30\%$ $P_{xn}$ scaling ($1.01\times$), and late freeze-out capture up to $\tau_n = 5\,\mathrm{b}^{-1}$ ($1.03\times$) are strongly sub-dominant.
- **Excitation-energy scaling & Roederer et al. (2023) discriminant:** Raising $E^*$ from $0$ to $10\,\mathrm{MeV}$ adds $+1.5\text{--}2.5$ neutrons/fission, universally boosting $W_L$, depleting $W_H$, and raising $\mathcal{R}_{L/H}$ by $1.5\text{--}4\times$. Confronting Roederer et al. (2023) [*Science* **382**, 1177] shows that wide-asymmetric `FRLDM-MPE` simultaneously enhances both $[\mathrm{Ru,Rh,Pd,Ag}/\mathrm{Zr}]$ ($Z_{44\text{--}47} = 0.1447$, $\mathrm{Zr} = 0.0318$) and $[\mathrm{Gd\text{--}Pt}/\mathrm{Ba}]$ ($Z_{64\text{--}78} = 0.3024$, $\log_{10}(\mathrm{Ba}/\mathrm{Eu}) = +0.63\,\mathrm{dex}$), with $\log_{10}(\mathrm{Pd}/\mathrm{Eu}) = +0.38\,\mathrm{dex}$ ($N > 184$) and $+0.48\,\mathrm{dex}$ ($N \le 184$ decay roof).

## Repository Contents

- `proof.md` — Complete mathematical proofs (Theorems 1–4), calibration benchmarks, 15-parent $N > 184$ atlas, flow-weighted ensembles, observational confrontation, and six-axis uncertainty budget.
- `rprocess_fission_engine.py` — Self-contained multi-model fission yield, exact backward-DP Weisskopf–Ewing prompt-evaporation, late-capture, and absorbing-Markov $\beta x n$ decay engine.
- `bsm_2d.cpp` — C++17 OpenMP overdamped Brownian shape-motion solver on 2D $(q, \alpha)$ potential energy surfaces.
- `verify_all.py` — End-to-end 6-suite verification driver reproducing every table and assertion in `proof.md`.
- `verification_output.txt` — Exact stdout log from `verify_all.py` (`ALL VERIFICATION CHECKS PASSED`).
- `data/` — Cleaned, self-contained published nuclear data CSVs (`FRDM2012`/`AME2020`, `FRLDM2015` barriers, `BeoH 3.5.0` / Möller 2019 $P_{xn}$, Vassh 2019 hotspots, `ENDF/B-VIII.0` benchmarks, and Mumpower 2020 5D `FRLDM` yields).
- `log.md` — Research and verification log documenting data sourcing, model calibration iterations, and optimizations.
- `trace/session_trajectory_redacted.jsonl` — Full redacted AI session trajectory.
- `SHA256SUMS` — SHA-256 integrity manifest for all tracked files.

## Reproduction

Requires Python 3.10+ with `numpy` and a C++17 compiler (`g++`; OpenMP optional, automatic fallback built in):

```bash
python3 verify_all.py
```

Environment variables `PC13871_THREADS` (default `8`) and `PC13871_BSM_WALKS` (default `30000`) control the OpenMP thread count and BSM random-walk statistics. All nuclear tables are bundled offline under `data/` with zero network access required.
