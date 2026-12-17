# [Challenge] PC-3802: `settled[0]` misquotes the JWST warm dark matter lower bounds from arXiv:2511.07765 as ~6.5-7.4 keV (neither endpoint appears as a survey bound in v1, v2, or v3)

### Problem

PC-3802

### Challenge type

Best known result or record line is wrong: misses a better published result, or relies on one published after the problem's freeze date

### Description

The sole record entry `settled[0]` on `PC-3802` (*Low-mass suppression of the dark-matter halo mass function*, `status = "open"`, `checked = "2026-12-01"`) cites Keeley, Nierenberg, Gilman, Treu et al. (*JWST Lensed Quasar Dark Matter Survey III*, `https://arxiv.org/abs/2511.07765`, v3 posted 20 November 2025 — more than one year before `checked = "2026-12-01"`) and states:

> **`settled[0]` (current):** *"JWST Lensed Quasar Dark Matter Survey constrains sub-galactic free-streaming turnovers in the halo mass function, bounding thermal warm dark matter above ~6.5-7.4 keV."*

**Neither `6.5 keV` nor `7.4 keV` is a warm dark matter constraint reported by `arXiv:2511.07765` in any version (`v1`, `v2`, or `v3`).** Full-text inspection of all three arXiv versions confirms:

- **`7.4 keV` appears 0 times** anywhere in `v1`, `v2`, or `v3`.
- **`6.5 keV` appears ONLY once** in `arXiv:2511.07765` (Section IX, p. 16), explicitly as a literature citation to *Milky Way satellite galaxy counts* (Ref. [124]: *"and $m_{\mathrm{therm}} > 6.5\text{ keV}$ (95%) from Milky Way satellite galaxy counts [124]"*) — **not** as the JWST lensing constraint.
- The **actual JWST survey lower bounds** reported in `arXiv:2511.07765v3` (Abstract; Section VIII.A, Eq. 10 & Fig. 3; Section IX), using Eq. (10) $m_{\mathrm{hm}} = 5 \times 10^8 (m_{\mathrm{therm}} / 3\text{ keV})^{-10/3}\,M_\odot$, are:

| Statistical criterion & subhalo prior (`arXiv:2511.07765v3`) | Half-mode mass limit $\log_{10}(m_{\mathrm{hm}}/M_\odot)$ | Exact Eq. (10) inversion | Published `v3` bound | `v1`/`v2` bound | Discrepancy vs. catalog `~6.5–7.4 keV` |
|---|---|---|---|---|---|
| 10:1 posterior odds (`galacticus` prior) | `< 7.8` | `5.582 keV` | **`> 5.6 keV`** | `5.6 keV` | Catalog lower bound `6.5` overstates by **`+0.9 keV` (`+16.1%`)** |
| 10:1 posterior odds (`N`-body prior) | `< 7.6` | `6.409 keV` | **`> 6.4 keV`** | `6.9 keV` | Catalog upper bound `7.4` overstates by **`+1.0 keV` (`+15.6%`)** |
| 95% confidence (`galacticus` prior) | `< 7.3` | `7.885 keV` | **`> 7.9 keV`** | `7.3 keV` | Catalog lower bound `6.5` understates by **`-1.4 keV` (`-17.7%`)** |
| 95% confidence (`N`-body prior) | `< 7.0` | `9.701 keV` | **`> 9.7 keV`** | `7.0 keV` | Catalog upper bound `7.4` understates by **`-2.3 keV` (`-23.7%`)** |

Thus `~6.5–7.4 keV` both **overstates** the paper's headline 10:1 posterior-odds limits (`5.6–6.4 keV`) by ~16% and **understates** the paper's 95% confidence limits (`7.9–9.7 keV`) by 18–24%, while omitting the statistical criterion and subhalo-normalization prior on which the numerical bound strongly depends.

**Concrete minimal replacement wording**

- **`settled[0].text` (revised):** *"JWST Lensed Quasar Dark Matter Survey III constrains sub-galactic free-streaming turnovers in the halo mass function, excluding half-mode masses above $10^{7.8}\,M_\odot$ ($10^{7.6}\,M_\odot$) at 10:1 odds and $10^{7.3}\,M_\odot$ ($10^{7.0}\,M_\odot$) at 95% confidence for `galacticus` (`N`-body) subhalo priors — corresponding to thermal warm dark matter lower limits of $5.6$ ($6.4$) keV at 10:1 odds and $7.9$ ($9.7$) keV at 95% confidence."*
- **`settled[0].locator` (revised):** `"Abstract; Sec. VIII.A Eq. (10), Fig. 3; Sec. IX"`

**Unaffected scope**

`PC-3802`'s problem statement, `status: "open"`, `still_open` question, and `sources` list are unaffected (there are no accepted community solutions on `PC-3802`).

### Evidence and references

#### 1. Exact Eq. (10) reproduction and primary-source quotes (`verify.py`)

- **Abstract of `arXiv:2511.07765v3` (20 November 2025):** *"we infer $m_{\mathrm{hm}} < 10^{7.6}\,M_\odot$. This corresponds to a thermally produced dark matter mass of 5.6 (6.4) keV for the galacticus and N-Body priors respectively."*
- **Section VIII.A (pp. 13–14, Eq. 10 & Fig. 3):** States $\log_{10}[m_{\mathrm{hm}}/M_\odot] < 7.8$ (10:1) and $< 7.3$ (95%) for `galacticus`, and $< 7.6$ (10:1) and $< 7.0$ (95%) for `N`-body, with Eq. (10) yielding *"a lower limit on a thermal relic particle mass of 5.6 keV with the galacticus prior, and of 6.4 keV with a prior from N-body simulations (10:1 odds)."*
- **Section IX (p. 16):** *"The constraint presented here is $m_{\mathrm{therm}} > 7.9, (9.7\text{ keV})$ for galacticus or N-Body prior on the projected, evolved mass in substructure (95% confidence). This is comparable to or stronger than current limits from other methods, which include... $m_{\mathrm{therm}} > 6.5\text{ keV}$ (95%) from Milky Way satellite galaxy counts [124]."*
- Standalone verification script `verify.py` (reading local `catalog_snapshot_entry.json`, exit code `0`) exactly reproduces all four `v3` bounds (`5.582 -> 5.6`, `6.409 -> 6.4`, `7.885 -> 7.9`, `9.701 -> 9.7` keV) from Eq. (10) and proves neither `6.5` nor `7.4` keV matches any bound in `v1`, `v2`, or `v3`.

#### 2. Verified primary sources and catalog snapshot

- **R. E. Keeley, A. M. Nierenberg, D. Gilman, T. Treu et al.**, *"JWST Lensed Quasar Dark Matter Survey III: Dark Matter Sensitive Flux Ratios and Warm Dark Matter Constraint from the Full Sample"*, arXiv:2511.07765 (https://arxiv.org/abs/2511.07765; v1: 11 Nov 2025, v2: 12 Nov 2025, v3: 20 Nov 2025): Abstract, Sec. VIII.A Eq. (10), Fig. 3, and Sec. IX (all three versions opened and verified verbatim).
- **Catalog snapshot audited:** `OpenRSI-Foundation/openrsi-physics` commit `742c28af8d0e150fa3a8535785bf1d32df3d883c`, `data/commons_founding.json` (`no = 3802`, `PC-003802`).

#### Verbatim catalog excerpt

- `id`: `"PC-003802"`, `status`: `"open"`, `checked`: `"2026-12-01"`
- `settled[0]`:
  - `text`: `"JWST Lensed Quasar Dark Matter Survey constrains sub-galactic free-streaming turnovers in the halo mass function, bounding thermal warm dark matter above ~6.5-7.4 keV."`
  - `url`: `"https://arxiv.org/abs/2511.07765"`
  - `locator`: `""`
