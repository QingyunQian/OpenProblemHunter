# [Challenge] PC-5348: `settled[0]` misreports both the Sn isotope range (N=54-84 vs. N=46-100) and the number of chiral EFT Hamiltonians (six vs. three) in arXiv:2602.22030

### Problem

PC-5348

### Challenge type

Best known result or record line is wrong: misses a better published result, or relies on one published after the problem's freeze date

### Description

The record entry `settled[0]` on `PC-5348` (*Simultaneous ab initio reproduction of medium-mass nuclear bulk properties and symmetric nuclear matter saturation*, `status = "open"`, `checked = "2026-12-01"`) cites Demol, Vernik, Duguet, and Tichai (`https://arxiv.org/abs/2602.22030`, v1 posted 25 February 2026; v2 posted 28 May 2026, published as *Phys. Lett. B* 878 (2026) 140524) and states:

> **`settled[0]` (current):** *"Performs ab initio Bogoliubov coupled-cluster calculations of Sn charge radii across N=54-84 with six chiral EFT interactions, showing persistent model tensions."*

This single-sentence summary contains **two independent quantitative errors** present against **both** `v1` and published `v2` / *Phys. Lett. B* 878 (2026) 140524 (more than six months before `checked = "2026-12-01"`):

1. **Wrong chiral EFT interaction count (`six` vs. `three` — a 2× overcount):** Section 2 of both `arXiv:2602.22030v1` and `v2` / *Phys. Lett. B* 878 explicitly states: *"Three different $\chi$EFT-based Hamiltonians are employed in the present study"* — namely `1.8/2.0 (EM)`, `ΔNNLO_GO`, and `1.8/2.0 (EM7.5)`. The paper does **not** use six chiral EFT interactions.
2. **Wrong calculated neutron-number range (`N=54-84` vs. `N=46-100` — confusing experimental data with ab initio calculations):** Sections 1 and 3 explicitly state that the first-principles BCCSD calculations are performed for the **even-mass $^{96\text{–}150}\mathrm{Sn}$ isotopes** ($Z = 50 \implies N = 46\text{–}100$, 28 even-mass isotopes), specifically *"going through and beyond $N = 50$ and $N = 82$ neutron magic numbers"* and predicting an interaction-dependent inverted charge-radius kink at $N = 92$ ($^{142}\mathrm{Sn}$). By contrast, `N = 54–84` corresponds to $A = 104\text{–}134$, which Section 3 explicitly identifies as the range of **existing experimental laser-spectroscopy data** (*"Experimental data are available over the large set of $^{104\text{–}134}\mathrm{Sn}$ isotopes"*). Substituting the experimental window `N = 54–84` for the calculated range `N = 46–100` omits **12 of the 28 computed even-mass Sn isotopes (42.9%)**, including both the $N = 50$ shell closure ($^{100}\mathrm{Sn}$) and the entire post-$^{134}\mathrm{Sn}$ predictive region (Section 4's $N = 92$ / $^{142}\mathrm{Sn}$ kink).

| Attribute of `arXiv:2602.22030` | Actual paper (`v1` & `v2` / *PLB* 878) | `PC-5348` `settled[0]` | Defect |
|---|---|---|---|
| $\chi$EFT Hamiltonians employed | **`3`** (`1.8/2.0 (EM)`, `ΔNNLO_GO`, `1.8/2.0 (EM7.5)`) | `six` (`6`) | **2.0× overcount** |
| Calculated BCCSD Sn chain ($Z=50$) | **Even-mass $^{96\text{–}150}\mathrm{Sn}$ (`N = 46–100`, 28 isotopes)** | `N=54-84` (16 even-mass) | Confused with experimental range $^{104\text{–}134}\mathrm{Sn}$; omits `N=50` & `N=86–100` |

**Concrete minimal replacement wording**

- **`settled[0].text` (revised):** *"Performs ab initio Bogoliubov coupled-cluster (BCCSD) calculations of even-mass $^{96\text{–}150}\mathrm{Sn}$ charge radii ($N = 46\text{–}100$, compared against experimental data over $^{104\text{–}134}\mathrm{Sn}$, $N = 54\text{–}84$) with three chiral EFT Hamiltonians (`1.8/2.0 (EM)`, `ΔNNLO_GO`, `1.8/2.0 (EM7.5)`), showing none simultaneously captures absolute radii, the $N = 50\text{–}82$ parabolic shift, and the $^{132}\mathrm{Sn}$ kink."*
- **`settled[0].locator` (revised):** `"Secs. 1–4 (Phys. Lett. B 878, 140524)"`

**Unaffected scope**

`PC-5348`'s problem statement, `status: "open"`, `still_open` target, and `settled[1]` are unaffected (there are no accepted community solutions on `PC-5348`).

### Evidence and references

#### 1. Primary-source verbatim quotes and verification (`verify.py`)

- **Section 1 (Introduction) of `arXiv:2602.22030v2` (*Phys. Lett. B* 878, 2026, 140524):** *"In this Letter, first-principle calculations of charge radii are performed for the even-mass $^{96\text{–}150}\mathrm{Sn}$ isotopes, going through and beyond $N = 50$ and $N = 82$ neutron magic numbers."* (Identical in `v1`.)
- **Section 2 (Theoretical framework):** *"Three different $\chi$EFT-based Hamiltonians are employed in the present study: The 1.8/2.0 (EM) Hamiltonian [60]... The $\Delta$-full $\Delta\mathrm{NNLO}_{\mathrm{GO}}$ Hamiltonian [46]... The recently proposed 1.8/2.0 (EM7.5) Hamiltonian [37]..."* (Identical in `v1`.)
- **Section 3 (Absolute charge radii and isotopic shifts):** *"Total nuclear charge radii are displayed in Fig. 1 between $^{96}\mathrm{Sn}$ and $^{150}\mathrm{Sn}$. Experimental data are available over the large set of $^{104\text{–}134}\mathrm{Sn}$ isotopes."*
- Standalone verification script `verify.py` (reading local `catalog_snapshot_entry.json`, exit code `0`) confirms the $Z = 50$ neutron-number arithmetic ($^{96\text{–}150}\mathrm{Sn} \leftrightarrow N = 46\text{–}100$, 28 even-mass isotopes; $^{104\text{–}134}\mathrm{Sn} \leftrightarrow N = 54\text{–}84$, omitting 12/28 = 42.9% of computed isotopes including $N = 50$ and $N = 92$) and the $2\times$ Hamiltonian count error (`6` vs. `3`).

#### 2. Verified primary sources and catalog snapshot

- **P. Demol, U. Vernik, T. Duguet, and A. Tichai**, *"Ab initio calculations of nuclear charge radii across and beyond $^{132}\mathrm{Sn}$: Putting chiral EFT nuclear interactions to the test"*, *Phys. Lett. B* 878 (2026) 140524, https://doi.org/10.1016/j.physletb.2026.140524, arXiv:2602.22030 (https://arxiv.org/abs/2602.22030; v1 posted 25 Feb 2026, v2 posted 28 May 2026): Abstract and Sections 1–4 (both `v1` and `v2` PDFs opened and verified verbatim).
- **Catalog snapshot audited:** `OpenRSI-Foundation/openrsi-physics` commit `742c28af8d0e150fa3a8535785bf1d32df3d883c`, `data/commons_founding.json` (`no = 5348`, `PC-005348`).

#### Verbatim catalog excerpt

- `id`: `"PC-005348"`, `status`: `"open"`, `checked`: `"2026-12-01"`
- `settled[0]`:
  - `text`: `"Performs ab initio Bogoliubov coupled-cluster calculations of Sn charge radii across N=54-84 with six chiral EFT interactions, showing persistent model tensions."`
  - `url`: `"https://arxiv.org/abs/2602.22030"`
  - `locator`: `""`
