# [Challenge] PC-1208: `settled[3]` misquotes arXiv:2509.13398 librational occupancies as (0.34, 0.72) and falsely implies simultaneous ground-state cooling of both modes

### Problem

PC-1208

### Challenge type

Best known result or record line is wrong: misses a better published result, or relies on one published after the problem's freeze date

### Description

The record entry `settled[3]` on `PC-1208` (*Six-degree-of-freedom quantum ground-state cooling of an optically levitated nanodumbbell*, `status = "open"`, `checked = "2026-12-01"`) cites Troyer, Fechtel, Hummer, Rudolph, Stickler, Delić, and Arndt (`https://arxiv.org/abs/2509.13398`, v1 posted 16 September 2025; published in *Nature Physics* 2026, `doi:10.1038/s41567-026-03219-1`) and states:

> **`settled[3]` (current):** *"Cools two transverse librational modes of optically levitated silica nanodumbbells into the quantum ground state (occupancies 0.34 and 0.72) via cavity coherent scattering, while the axial spin mode and 3 CoM modes are not simultaneously in the ground state."*

Both quoted occupancies (`0.34` and `0.72`) are **absent from the cited paper** (`0` occurrences of `0.34` and `0` occurrences of `0.72` in the full text of both `arXiv:2509.13398v1` and the published *Nature Physics* article), and the entry misrepresents whether both transverse librational modes simultaneously reach the quantum ground state ($n < 1$).

In `arXiv:2509.13398v1` (Abstract, Fig. 2, and Fig. 3a) and *Nature Physics* 2026 (`doi:10.1038/s41567-026-03219-1`), the actual reported mean phonon occupations are:

| Cooling configuration in `arXiv:2509.13398v1` | Reported $n_\alpha$ | Reported $n_\beta$ | `PC-1208` `settled[3]` | Discrepancy vs. `0.34` | Satisfies $n < 1$ for both modes simultaneously? |
|---|---|---|---|---|---|
| 1D single-mode cooling (Abstract, Fig. 2) | **`0.21 ± 0.03`** | — | `0.34` | **`+0.13` (`+4.33σ`)** | N/A (single mode) |
| 2D individual cooling at separate detunings (Fig. 3a) | **`0.65 ± 0.19`** | **`0.54 ± 0.32`** | `(0.34, 0.72)` | `-0.31` (`-1.63σ`) | No (separate cavity detunings) |
| 2D simultaneous cooling at $\Delta/2\pi = 984\text{ kHz}$ (Abstract, Fig. 3a) | **`1.02 ± 0.08`** | **`0.73 ± 0.22`** | `(0.34, 0.72)` | **`-0.68` (`-8.50σ`, `3.00×` too low)** | **No ($n_\alpha = 1.02 > 1$)** |

This error directly affects `PC-1208`'s benchmark criteria: the problem statement explicitly defines simultaneous ground-state cooling as *"mean occupation below one for each confined normal mode under the same cooling conditions."* Reporting `(0.34, 0.72)` understates the simultaneous $\alpha$-mode occupation by $-8.50\sigma$ (a factor of $3\times$), inflates the implied joint thermal ground-state probability $P(0,0) = [(1+n_\alpha)(1+n_\beta)]^{-1}$ from $0.286$ to $0.434$ ($1.52\times$), and falsely credits the paper with simultaneous $n < 1$ cooling of two librational modes when in fact $n_\alpha = 1.02 \pm 0.08 > 1$ at the optimal simultaneous detuning $\Delta/2\pi = 984\text{ kHz}$.

**Concrete minimal replacement wording**

- **`settled[3].text` (revised):** *"Cools two transverse librational modes of optically levitated silica nanodumbbells individually into the quantum ground state ($n_\alpha = 0.21 \pm 0.03$ in 1D; $n_\alpha = 0.65 \pm 0.19$ and $n_\beta = 0.54 \pm 0.32$ at separate detunings in 2D) and reaches simultaneous 2D cooling of $n_\alpha = 1.02 \pm 0.08$ and $n_\beta = 0.73 \pm 0.22$ at $\Delta/2\pi = 984\text{ kHz}$ via cavity coherent scattering, without achieving simultaneous $n < 1$ across both librational modes, the axial spin mode, and the 3 CoM modes."*
- **`settled[3].locator` (revised):** `"Abstract, Fig. 2, and Fig. 3a"`

**Unaffected scope**

`PC-1208`'s problem statement, `status: "open"`, `still_open` target, and `settled[0]`–`settled[2]` are unaffected (there are no accepted community solutions on `PC-1208`).

### Evidence and references

#### 1. Primary-source audit and quantitative verification (`verify.py`)

- Full-text regex checks of both `arXiv:2509.13398v1` (sole arXiv version, 16 September 2025) and the published *Nature Physics* article (`doi:10.1038/s41567-026-03219-1`) find **0 occurrences** of `0.34` and **0 occurrences** of `0.72`.
- Verbatim Abstract of `arXiv:2509.13398v1`: *"with occupation numbers as low as $n_\beta = 0.54 \pm 0.32$ and $n_\alpha = 0.21 \pm 0.03$. By simultaneously cooling both degrees of freedom ($n_\beta = 0.73 \pm 0.22$, $n_\alpha = 1.02 \pm 0.08$) we align nanorotors to a space-fixed axis with precision better than $20\,\mu\text{rad}$..."*
- Verbatim 2D cooling section (Fig. 3a) of `arXiv:2509.13398v1`: *"individually into their quantum ground states, $n_\alpha = 0.65 \pm 0.19$ and $n_\beta = 0.54 \pm 0.32$, as shown in Fig. 3a. At $\Delta/2\pi = 984\text{ kHz}$, we achieve the lowest combined phonon number with $n_\alpha = 1.02 \pm 0.08$ and $n_\beta = 0.73 \pm 0.22$."*
- Standalone verification script `verify.py` (reading local `catalog_snapshot_entry.json`, exit code `0`) confirms the $+4.33\sigma$ error against 1D $n_\alpha$, the $-8.50\sigma$ ($3.00\times$) error against simultaneous 2D $n_\alpha$, the violation of $n_\alpha < 1$, and the $1.52\times$ inflation of joint thermal $P(0,0)$.

#### 2. Verified primary sources and catalog snapshot

- **S. Troyer, F. Fechtel, L. Hummer, H. Rudolph, B. A. Stickler, U. Delić, and M. Arndt**, *"Quantum ground-state cooling of two librational modes of a nanorotor"*, arXiv:2509.13398v1 (https://arxiv.org/abs/2509.13398, posted 16 September 2025; published *Nature Physics* 2026, https://doi.org/10.1038/s41567-026-03219-1): Abstract, Fig. 2, and Fig. 3a (both arXiv PDF and published article opened and verified).
- **Catalog snapshot audited:** `OpenRSI-Foundation/openrsi-physics` commit `742c28af8d0e150fa3a8535785bf1d32df3d883c`, `data/commons_founding.json` (`no = 1208`, `PC-001208`).

#### Verbatim catalog excerpt

- `id`: `"PC-001208"`, `status`: `"open"`, `checked`: `"2026-12-01"`
- `statement` (excerpt): *"...achieving a mean occupation below one for each confined normal mode under the same cooling conditions."*
- `settled[3]`:
  - `text`: `"Cools two transverse librational modes of optically levitated silica nanodumbbells into the quantum ground state (occupancies 0.34 and 0.72) via cavity coherent scattering, while the axial spin mode and 3 CoM modes are not simultaneously in the ground state."`
  - `url`: `"https://arxiv.org/abs/2509.13398"`
  - `locator`: `""`
