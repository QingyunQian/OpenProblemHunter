# [Challenge] PC-4779: `settled[0]` misreports arXiv:2311.12109 progenitor count (21 vs. 20), max duration (4.5 s vs. 6.78 s NS / 21 s BH), and conflates spin-kick alignment with neutrino-vs-hydrodynamic kicks

### Problem

PC-4779

### Challenge type

Best known result or record line is wrong: misses a better published result, or relies on one published after the problem's freeze date

### Description

The primary record entry `settled[0]` on `PC-4779` (*Vector alignment and asymptotic magnitude of neutrino versus hydrodynamic recoil in pulsar birth kicks*, `status = "partially_resolved"`, `checked = "2026-12-01"`) cites Burrows, Wang, Vartanyan, and Coleman (`https://arxiv.org/abs/2311.12109`, v2 posted 31 January 2024, published as *ApJ* 963, 63, 2024; `locator: "Sec. II"`) and states:

> **`settled[0]` (current):** *"Burrows et al. (2024) computed 3D hydrodynamic and neutrino kicks over 21 progenitors up to ~4.5 s post-bounce, finding neutrino kicks dominate low-mass (~9 M⊙) spherical explosions while massive delayed explosions have oblique or roughly antiparallel vectors, without full ~10 to 60 s cooling."*

Direct inspection of `arXiv:2311.12109v2` (both PDF and LaTeX source `spins_and_kicks.tex`, Table 1) reveals **three independent substantive errors** (plus an Arabic-vs-Roman locator mismatch, `"Sec. II"` vs. Section `2` / `Table 1`):

1. **Wrong simulation / progenitor count (`21 progenitors` vs. `20` simulations / `19` distinct ZAMS masses):** The Abstract (*"Using twenty long-term 3D core-collapse supernova simulations"*), Section 1, Section 2, Section 2.1, and Table 1 all report exactly **20** 3D simulations — 16 neutron-star-forming runs (`9(a), 9(b), 9.25, 9.5, 11, 15.01, 16, 17, 18, 18.5, 19, 20, 23, 24, 25, 60 M⊙`, where `9(a)` and `9(b)` are two realizations of the same `9 M⊙` progenitor) and 4 black-hole-forming runs (`12.25, 14, 19.56, 40 M⊙`), spanning **19 distinct ZAMS masses** — never 21.
2. **Wrong upper simulation duration (`up to ~4.5 s post-bounce` vs. `6.778 s` for NS and `21 s` for BH):** In Table 1, the 16 NS runs have a **mean** $t_{\max}$ of `4.444 s` (median `4.428 s`), **not** an upper limit of `~4.5 s`. Six of the 16 NS runs exceed `5.25 s` (`18.5 M⊙: 5.250 s`, `20 M⊙: 5.503 s`, `25 M⊙: 5.611 s`, `23 M⊙: 6.228 s`, `60 M⊙: 6.386 s`, and `18 M⊙: 6.778 s` — `1.51×` higher than `4.5 s`), and the `40 M⊙` BH model is evolved to **`21 s` post-bounce** (`4.67×` higher than `4.5 s`).
3. **Conflation of spin-kick alignment with neutrino-vs-hydrodynamic kick alignment:** `PC-4779` specifically asks for *"the angle between the two recoil contributions"* (all-flavor neutrino recoil vs. unbound-ejecta hydrodynamic recoil). `settled[0]` asserts that Burrows et al. found *"massive delayed explosions have oblique or roughly antiparallel vectors."* In fact, `arXiv:2311.12109v2` **never** reports that neutrino and hydrodynamic kick vectors are "roughly antiparallel" in massive delayed explosions, nor does it tabulate $\hat{v}_{\mathrm{kick}}^\nu \cdot \hat{v}_{\mathrm{kick}}^{\mathrm{hydro}}$. Its sole statement on the relative angle between neutrino and matter kicks (Section 2, p. 5) is: *"in the total kick provided in Figure 1 the matter and neutrino terms are vectorially added; **the two are not generally aligned and their individual instantaneous directions vary with time.**"* By contrast, `"roughly parallel or anti-parallel"` appears exclusively in Section 3 (*3. INDUCED SPINS*) referring to the **spin–kick / explosion-axis** correlation (*"the net spin vector is either roughly parallel or anti-parallel to the kick (which is along or anti-parallel to the explosion axis)"*), and Table 1's angular column is explicitly $\hat{L}\cdot\hat{v}$ (*"the cosine of the spin/kick relative angle"*).

| Claim in `PC-4779` `settled[0]` | Actual `arXiv:2311.12109v2` (Table 1 & Secs. 2–3) | Defect |
|---|---|---|
| `21 progenitors` | **`20` simulations** (`16` NS + `4` BH) across **`19` ZAMS masses** | Overcounts suite size |
| `up to ~4.5 s post-bounce` | NS up to **`6.778 s`** (6/16 $\ge 5.25\text{ s}$; `4.444 s` is mean); `40 M⊙` BH to **`21 s`** | Confuses mean with maximum (`1.51×`–`4.67×` low) |
| Massive delayed explosions have *"oblique or roughly antiparallel vectors"* | Neutrino vs. matter kicks *"are not generally aligned and their individual instantaneous directions vary with time"* (Sec. 2); *"roughly parallel or anti-parallel"* refers to **spin vs. kick** ($\hat{L}\cdot\hat{v}$, Sec. 3 & Table 1) | Conflates spin–kick angle with `PC-4779`'s target neutrino-vs-hydrodynamic kick angle |

**Concrete minimal replacement wording**

- **`settled[0].text` (revised):** *"Burrows et al. (2024) computed 3D hydrodynamic and neutrino kicks across 20 simulations (16 NS runs up to 6.78 s post-bounce, mean 4.44 s, plus 4 BH runs up to 21 s, spanning 19 ZAMS masses), finding neutrino kicks contribute up to ~80% in low-mass (~9 M⊙) quasi-spherical explosions and as low as ~3% in massive delayed explosions, and noting that matter and neutrino kick vectors are not generally aligned and vary in direction over time (without tabulating $\hat{v}_\nu \cdot \hat{v}_{\mathrm{hydro}}$ or running through full ~10–60 s PNS cooling)."*
- **`settled[0].locator` (revised):** `"Sec. 2 and Table 1"`

**Unaffected scope**

`PC-4779`'s problem statement, `status: "partially_resolved"`, `still_open` target, and `settled[1]`–`settled[2]` (Janka & Kresse 2024; Janka 2025) are unaffected (there are no accepted community solutions on `PC-4779`).

### Evidence and references

#### 1. Verbatim Table 1 data and quantitative verification (`verify.py`)

- **Table 1 of `arXiv:2311.12109v2` (`spins_and_kicks.tex`, `\label{tab:sims}`):** Contains exactly 16 NS rows (`9(a)` `1.775 s`, `9(b)` `2.139 s`, `9.25` `3.532 s`, `9.5` `2.375 s`, `11` `4.492 s`, `15.01` `4.384 s`, `16` `4.184 s`, `17` `4.473 s`, `18` `6.778 s`, `18.5` `5.250 s`, `19` `4.075 s`, `20` `5.503 s`, `23` `6.228 s`, `24` `3.919 s`, `25` `5.611 s`, `60` `6.386 s`) and 4 BH rows (`12.25` `2.090 s`, `14` `2.824 s`, `19.56` `3.890 s`, `40` `1.76 (21) s`). The final column header is `$\hat{L}\cdot\hat{v}$` (*"the cosine of the spin/kick relative angle at the end of each simulation"*).
- **Section 2 (p. 5):** *"in the total kick provided in Figure 1 the matter and neutrino terms are vectorially added; the two are not generally aligned and their individual instantaneous directions vary with time."*
- **Section 3 (p. 7):** *"the net spin vector is either roughly parallel or anti-parallel to the kick (which is along or anti-parallel to the explosion axis)."*
- Standalone verification script `verify.py` (reading local `catalog_snapshot_entry.json`, exit code `0`) audits all 20 Table 1 rows, confirming `n_total = 20` (`16` NS + `4` BH, `19` distinct masses), NS mean `4.444 s` vs. NS max `6.778 s` (`1.51×` above `4.5 s`, 6/16 $\ge 5.25\text{ s}$) and BH max `21.0 s` (`4.67×` above `4.5 s`), and verifies that Table 1's angular column is $\hat{L}\cdot\hat{v}$ (6 positive, 5 negative for $M \ge 15\,M_\odot$ NS models).

#### 2. Verified primary sources and catalog snapshot

- **A. Burrows, T. Wang, D. Vartanyan, and M. S. B. Coleman**, *"A Theory for Neutron Star and Black Hole Kicks and Induced Spins"*, *Astrophys. J.* 963, 63 (2024), arXiv:2311.12109v2 (https://arxiv.org/abs/2311.12109; v1 posted 20 Nov 2023, v2 posted 31 Jan 2024): Abstract, Sections 2–3, and Table 1 (both PDF and LaTeX source `spins_and_kicks.tex` opened and verified verbatim).
- **Catalog snapshot audited:** `OpenRSI-Foundation/openrsi-physics` commit `742c28af8d0e150fa3a8535785bf1d32df3d883c`, `data/commons_founding.json` (`no = 4779`, `PC-004779`).

#### Verbatim catalog excerpt

- `id`: `"PC-004779"`, `status`: `"partially_resolved"`, `checked`: `"2026-12-01"`
- `statement` (excerpt): *"Across three-dimensional explosions spanning different progenitor structures, what is the angle between the two recoil contributions, and how large is the neutrino-induced velocity after the integrated neutrino momentum has converged?"*
- `settled[0]`:
  - `text`: `"Burrows et al. (2024) computed 3D hydrodynamic and neutrino kicks over 21 progenitors up to ~4.5 s post-bounce, finding neutrino kicks dominate low-mass (~9 M⊙) spherical explosions while massive delayed explosions have oblique or roughly antiparallel vectors, without full ~10 to 60 s cooling."`
  - `url`: `"https://arxiv.org/abs/2311.12109"`
  - `locator`: `"Sec. II"`
