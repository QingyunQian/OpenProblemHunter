# [Challenge] PC-194: `settled[0]` quotes superseded 2024 v1 critical-point values and evidentiary claim from arXiv:2405.10278 despite v2 (31 Aug 2026, pre-checked) retracting both

### Problem

PC-194

### Challenge type

Best known result or record line is wrong: misses a better published result, or relies on one published after the problem's freeze date

### Description

The record entry `settled[0]` on `PC-194` (*Existence and location of the QCD critical endpoint*, `status = "open"`, `checked = "2026-11-29"`) cites unversioned `https://arxiv.org/abs/2405.10278` (Agnieszka Sorensen and Paul Sorensen) and states:

> **`settled[0]` (current):** *"Uses finite-size scaling of proton cumulants and reports evidence for an endpoint near μB ≈ 625 MeV and T ≈ 140 MeV, conditional on the scaling interpretation."*

Those figures and the evidentiary claim come solely from the **superseded `v1` preprint (16 May 2024)**. **Ninety days before `PC-194`'s `checked = "2026-11-29"` date**, on **31 August 2026**, the authors posted **`arXiv:2405.10278v2`** (*"Locating the QCD critical point with finite-size scaling of proton cumulants"*), which substantially revised both the quantitative estimates and the paper's central physical conclusion:

| Item | `arXiv:2405.10278v1` (16 May 2024, superseded) | `arXiv:2405.10278v2` (31 Aug 2026, pre-`checked`) | Discrepancy in `PC-194` `settled[0]` |
|---|---|---|---|
| $\mu_{B,c}$ (free exponent $\gamma$) | `625 ± 60 MeV` | **`700 ± 130 MeV`** ($\gamma = 1.6 \pm 0.5$) | `625` deleted (`0` hits in `v2`); shifted by `+75 MeV` |
| $\mu_{B,c}$ (fixed 3D Ising $\gamma = 1.237$) | — | **`605 ± 11 MeV`** | `625 MeV` is **`+1.82σ` outside** |
| $\mu_{B,c}$ (fixed mean-field $\gamma = 1$) | — | **`550 ± 10 MeV`** | `625 MeV` is **`+7.50σ` outside** |
| Temperature $T$ | `T ≈ 140 ± 13 MeV` | **Deleted (`0` hits)**; Eq. (B5) freeze-out curve gives $T_{\mathrm{fo}}(605\text{–}700\text{ MeV}) \approx 73\text{–}99\text{ MeV}$ | `T ≈ 140 MeV` absent from `v2` (`> 40 MeV` above Eq. B5) |
| Evidentiary conclusion | *"evidence for a critical point near..."* | **Explicitly retracted:** non-critical SMASH & Skellam distributions mimic apparent scaling (*"cannot yet be taken as definitive evidence"*) | Misrepresents paper as reporting positive evidence |

In `v2`, the authors explicitly demonstrate (Abstract; Sec. III; Appendix B, Eqs. B5–B9) that a purely **non-critical Skellam distribution** evaluated along the chemical freeze-out curve produces apparent power-law scaling of $\chi_2$ with relative flatness $\sigma(F)/\langle F \rangle \approx 7\%$ (versus $\sim 44\%$ for Poisson) across the BES range $\sqrt{s_{NN}} \in [7.7, 200]\text{ GeV}$, and conclude that while the observed scaling and Binder-cumulant crossing are consistent with a critical point, *"they cannot yet be taken as definitive evidence."*

**Concrete minimal replacement wording**

- **`settled[0].text` (revised):** *"Finite-size scaling of STAR net-proton cumulants (v2, Aug. 2026) finds power-law susceptibility growth with $\mu_{B,c} = 700 \pm 130\text{ MeV}$ ($\gamma = 1.6 \pm 0.5$; $605 \pm 11\text{ MeV}$ for 3D Ising $\gamma = 1.237$) and a Binder crossing in a similar range, but shows that non-critical dynamical simulations (SMASH) and Skellam distributions along the freeze-out line produce comparable apparent scaling, so the data cannot yet be taken as definitive evidence."*
- **`settled[0].locator` (revised):** `"arXiv:2405.10278v2, Abstract, Sec. III, and Appendix B"`

**Unaffected scope**

`PC-194`'s problem statement, `status: "open"`, `still_open` target, and `settled[1]`–`settled[2]` are unaffected (there are no accepted community solutions on `PC-194`).

### Evidence and references

#### 1. Version comparison and exact Appendix B verification (`verify.py`)

- Full-text search of `arXiv:2405.10278v2` (31 August 2026) confirms **0 occurrences** of `625` (down from 8 in `v1`) and **0 occurrences** of `T ≈ 140 MeV` (down from 2 in `v1`).
- Verbatim Abstract of `arXiv:2405.10278v2`: *"We find that for collisions at $\sqrt{s_{NN}} \ge 7.7\text{ GeV}$, the susceptibility depends only weakly on $W$ but increases as a power law in the baryon chemical potential $\mu_B$, $(\mu_B - \mu_{B,c})^{-\gamma}$ with $\mu_{B,c} = 700 \pm 130\text{ MeV}$ and $\gamma = 1.6 \pm 0.5$... A comparable scaling behavior, however, is also found in dynamical simulations without critical fluctuations. Moreover, we find that a Skellam distribution leads to apparent scaling of the second-order susceptibility when evaluated along the freeze-out line... We conclude that while the observed scaling and crossing are consistent with the presence of a critical point, they cannot yet be taken as definitive evidence."*
- Verbatim main text of `arXiv:2405.10278v2`: *"Fixing $\gamma = \gamma_{\text{3DI}}$ gives $\mu_{B,c} = 605 \pm 11\text{ MeV}$, while the mean-field value $\gamma_{\text{MF}} = 1$ yields $\mu_{B,c} = 550 \pm 10\text{ MeV}$."* (STAR $\chi_3$ FSS yields $\mu_c = 811\text{ MeV}$.)
- Standalone verification script `verify.py` (reading local `catalog_snapshot_entry.json`, exit code `0`) evaluates `v2`'s exact chemical freeze-out parametrization Eq. (B5) — giving $T_{\mathrm{fo}}(550\text{ MeV}) = 111.9\text{ MeV}$, $T_{\mathrm{fo}}(605\text{ MeV}) = 98.5\text{ MeV}$, $T_{\mathrm{fo}}(625\text{ MeV}) = 93.4\text{ MeV}$, and $T_{\mathrm{fo}}(700\text{ MeV}) = 73.3\text{ MeV}$ (all far below `140 MeV`) — and independently reproduces `v2`'s non-critical Skellam vs. Poisson flatness along BES $\sqrt{s_{NN}} \in [7.7, 200]\text{ GeV}$ ($\sigma(F)/\langle F \rangle = 6.4\%$ for Skellam vs. $44.3\%$ for Poisson, matching `v2`'s reported $\approx 7\%$ vs. $\approx 44\%$).

#### 2. Verified primary sources and catalog snapshot

- **A. Sorensen and P. Sorensen**, *"Locating the QCD critical point with finite-size scaling of proton cumulants"*, arXiv:2405.10278v2 (https://arxiv.org/abs/2405.10278, v1 posted 16 May 2024; v2 posted 31 August 2026): Abstract, Sec. III, and Appendix B Eqs. (B1)–(B10) (both `v1` and `v2` PDFs opened and verified verbatim).
- **Catalog snapshot audited:** `OpenRSI-Foundation/openrsi-physics` commit `742c28af8d0e150fa3a8535785bf1d32df3d883c`, `data/commons_founding.json` (`no = 194`, `PC-000194`).

#### Verbatim catalog excerpt

- `id`: `"PC-000194"`, `status`: `"open"`, `checked`: `"2026-11-29"`
- `settled[0]`:
  - `text`: `"Uses finite-size scaling of proton cumulants and reports evidence for an endpoint near μB ≈ 625 MeV and T ≈ 140 MeV, conditional on the scaling interpretation."`
  - `url`: `"https://arxiv.org/abs/2405.10278"`
  - `locator`: `""`
