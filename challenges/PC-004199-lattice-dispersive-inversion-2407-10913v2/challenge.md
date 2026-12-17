# [Challenge] PC-4199: `settled[0]` inverts the lattice-vs-dispersive partition of arXiv:2407.10913v2 (96.1% vs. 33.0% lattice) and mixes v1's 33 x 10^-11 uncertainty with v2's 0.48%

### Problem

PC-4199

### Challenge type

Best known result or record line is wrong: misses a better published result, or relies on one published after the problem's freeze date

### Description

The sole record entry `settled[0]` on `PC-4199` (*Sub-150 ppb lattice-QCD determination of the hadronic contribution to $a_\mu$ matching experimental precision*, `status = "open"`, `checked = "2026-12-01"`) cites Boccaletti et al. (BMW Collaboration, `https://arxiv.org/abs/2407.10913`, v2 posted 28 April 2026) and states:

> **`settled[0]` (current):** *"April 2026 v2 update reaches 0.48% precision (~33 x 10^-11) on LO-HVP via a hybrid approach combining lattice QCD in the intermediate window with dispersive e+e- data elsewhere, still ~2.3x larger than the 14.5 x 10^-11 experimental error and not purely first-principles."*

This entry contains **two independent substantive errors** relative to `arXiv:2407.10913v2` (posted more than seven months before `checked = "2026-12-01"`):

1. **Methodological inversion of the lattice vs. dispersive partition (17.4× overstatement of the dispersive share):** `arXiv:2407.10913v2` does **not** restrict lattice QCD to the intermediate window ($0.4 \le t \le 1.0\text{ fm}$) while using dispersive $e^+e^-$ data elsewhere. In the paper's actual decomposition (Main text; Supplementary Information **Tables S16, S17, and S18**, pp. 49–50), lattice QCD computes the **entire Euclidean-time range $0 \le t \le 2.8\text{ fm}$** — covering the short-distance window ($0.0\text{–}0.4\text{ fm}$), the intermediate window ($0.4\text{–}1.0\text{ fm}$), **and** the long-distance bulk ($1.0\text{–}2.8\text{ fm}$), together with strange, charm, disconnected, QED, and strong-isospin-breaking terms (`687.5 × 10^-10`, **96.14%** of $a_\mu^{\mathrm{LO\text{-}HVP}}$). Dispersive $e^+e^-$ data are used **only for the long-distance tail $t \ge 2.8\text{ fm}$**: $a_{\mu,28\text{--}\infty} = 27.59(26)(45)[52] \times 10^{-10}$ (Eq. S90, **3.86%** of the total). Claiming *"lattice QCD in the intermediate window with dispersive $e^+e^-$ data elsewhere"* flips a **96.1% lattice / 3.9% dispersive** calculation into a **33.0% lattice / 67.0% dispersive** calculation — overstating the dispersive fraction by a factor of **`17.35×`**.
2. **Version mix-up on the total uncertainty (`v1` vs. `v2`):** `settled[0]` explicitly cites the *"April 2026 v2 update"* and its `0.48%` relative precision, yet quotes `~33 x 10^-11` from **superseded July 2024 `v1`** ($a_\mu^{\mathrm{LO\text{-}HVP}} = 714.1(2.2)(2.5)[3.3] \times 10^{-10}$, relative error `0.46%`). In **April 2026 `v2`** (Abstract, Main text, Eq. S78, Table S16), the result is $a_\mu^{\mathrm{LO\text{-}HVP}} = 715.1(2.5)(2.3)[3.4] \times 10^{-10}$, whose total uncertainty is **`34 × 10^-11`** (`3.4 / 715.1 = 0.4755% ≈ 0.48%`, which is `2.34×` the Fermilab final world-average experimental uncertainty of `14.5 × 10^-11` from `arXiv:2606.17323`).

| Quantity | `arXiv:2407.10913v1` (15 Jul 2024) | `arXiv:2407.10913v2` (28 Apr 2026) | `PC-4199` `settled[0]` | Defect |
|---|---|---|---|---|
| Total $a_\mu^{\mathrm{LO\text{-}HVP}}$ ($\times 10^{-10}$) | `714.1(2.2)(2.5)[3.3]` | **`715.1(2.5)(2.3)[3.4]`** | omits central value | — |
| Total uncertainty ($\times 10^{-11}$) / rel. precision | `33` (`0.46%`) | **`34` (`0.48%`)** | `~33` (`0.48%`) | Mixes `v1` abs. error with `v2` rel. % |
| Lattice QCD Euclidean range & share | $0\text{–}2.8\text{ fm}$ (`96.1%`) | **$0\text{–}2.8\text{ fm}$ (`687.5`, `96.14%`)** | *"intermediate window"* (`236.29`, `33.04%`) | Omits `0–0.4` & `1.0–2.8 fm` (`63.1%` of total) |
| Dispersive $e^+e^-$ range & share | $t \ge 2.8\text{ fm}$ (`27.59`, `3.9%`) | **$t \ge 2.8\text{ fm}$ (`27.59`, `3.86%`)** | *"elsewhere"* (`66.96%` implied) | **17.35× overstatement** of dispersive share |

Because `PC-4199` specifically asks for a purely first-principles lattice QCD+QED determination eliminating dispersive $e^+e^-$ input, misstating how much of $a_\mu^{\mathrm{LO\text{-}HVP}}$ already comes from lattice QCD (`33%` vs. `96.1%`) substantially misrepresents the state of the art.

**Concrete minimal replacement wording**

- **`settled[0].text` (revised):** *"April 2026 v2 update obtains $a_\mu^{\mathrm{LO\text{-}HVP}} = 715.1(2.5)(2.3)[3.4] \times 10^{-10}$ (0.48% precision, $34 \times 10^{-11}$ uncertainty) via a hybrid approach computing $0 \le t \le 2.8\text{ fm}$ (96.1% of the total) from lattice QCD and taking only the $t \ge 2.8\text{ fm}$ tail ($27.59(52) \times 10^{-10}$, 3.9%) from dispersive $e^+e^-$ data — still ~2.3× larger than the $14.5 \times 10^{-11}$ experimental uncertainty and not purely first-principles."*
- **`settled[0].locator` (revised):** `"Abstract; Supplementary Information Eq. (S78), Tables S16–S18"`

**Unaffected scope**

`PC-4199`'s problem statement, `status: "open"`, `still_open` target, and the experimental world-average precision ($14.5 \times 10^{-11}$ from `arXiv:2606.17323`, confirmed exact as $a_\mu^{\mathrm{Exp}} = 116\,592\,0715(145) \times 10^{-12}$) are unaffected (there are no accepted community solutions on `PC-4199`).

### Evidence and references

#### 1. Primary-source tables and quantitative verification (`verify.py`)

- **Table S16 of `arXiv:2407.10913v2` (p. 49–50, Eq. S78):** Lists all contributions to $a_\mu^{\mathrm{LO\text{-}HVP}}$ in units of $10^{-10}$: `00–28` lattice light+disconnected (`619.6`), strange (`53.12`), charm (`14.68`), light QED (`-1.86`), light SIB (`7.06`), disconnected QED (`-1.00`), disconnected SIB (`-4.39`), strange QED (`-0.0136`), plus `00–∞` disconnected charm (`0.0`), charm QED (`0.0182`), and bottom (`0.271`) — summing to `687.486` (`96.14%`) — plus `28–∞` `tail from data-driven` (`27.59(26)(45)[52]`, Eq. S90, `3.86%`), totaling `715.1(2.5)(2.3)[3.4]`.
- **Tables S17 & S18 of `arXiv:2407.10913v2` (p. 50):** Intermediate window `04–10` total is `236.29(41)(39)[57] × 10^-10` (`33.04%`); long-distance window `10–∞` total is `409.5(2.6)(2.2)[3.4] × 10^-10`, of which `381.91 × 10^-10` (`53.41%`, $1.0\text{–}2.8\text{ fm}$) is lattice QCD and only `27.59 × 10^-10` (`3.86%`, $t \ge 2.8\text{ fm}$) is data-driven.
- Standalone verification script `verify.py` (reading local `catalog_snapshot_entry.json`, exit code `0`) verifies the Table S16 sum (`715.076 -> 715.1`), quadrature error ($\sqrt{2.5^2 + 2.3^2} = 3.397 \to 3.4$), `v1` vs. `v2` relative precision (`0.46%` vs. `0.48%`), and the `17.35×` overstatement of the dispersive share.

#### 2. Verified primary sources and catalog snapshot

- **A. Boccaletti et al. (BMW Collaboration)**, *"Hybrid calculation of hadronic vacuum polarization in muon g-2 to 0.48%"*, arXiv:2407.10913v2 (https://arxiv.org/abs/2407.10913, v1 posted 15 July 2024, v2 posted 28 April 2026): Abstract, Main text, Eq. (S78), Eq. (S90), and Tables S16–S18 (both `v1` and `v2` PDFs opened and verified verbatim).
- **D. P. Aguillard et al. (Muon $g-2$ Collaboration)**, *"Measurement of the Positive Muon Anomalous Magnetic Moment at Fermilab to 127 ppb"*, arXiv:2606.17323 (https://arxiv.org/abs/2606.17323): confirms experimental world average $a_\mu^{\mathrm{Exp}} = 116\,592\,0715(145) \times 10^{-12}$ ($14.5 \times 10^{-11}$).
- **Catalog snapshot audited:** `OpenRSI-Foundation/openrsi-physics` commit `742c28af8d0e150fa3a8535785bf1d32df3d883c`, `data/commons_founding.json` (`no = 4199`, `PC-004199`).

#### Verbatim catalog excerpt

- `id`: `"PC-004199"`, `status`: `"open"`, `checked`: `"2026-12-01"`
- `settled[0]`:
  - `text`: `"April 2026 v2 update reaches 0.48% precision (~33 x 10^-11) on LO-HVP via a hybrid approach combining lattice QCD in the intermediate window with dispersive e+e- data elsewhere, still ~2.3x larger than the 14.5 x 10^-11 experimental error and not purely first-principles."`
  - `url`: `"https://arxiv.org/abs/2407.10913"`
  - `locator`: `""`
