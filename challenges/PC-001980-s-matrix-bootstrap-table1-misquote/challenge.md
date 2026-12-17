# [Challenge] PC-1980: `settled[0]` misquotes the D = 9 and D = 10 S-matrix bootstrap lower bounds from arXiv:2212.00151 by +5.0σ and +3.7σ

### Problem

PC-1980

### Challenge type

Best known result or record line is wrong: misses a better published result, or relies on one published after the problem's freeze date

### Description

The primary record line `settled[0]` on `PC-1980` cites Guerrieri, Murali, Penedones, and Vieira (2022, `https://arxiv.org/abs/2212.00151`, published as *JHEP* 06 (2023) 064) and reports their primal S-matrix bootstrap lower bounds on the leading $R^4$ Wilson coefficient $\alpha$ in maximal supergravity for $D = 9, 10, 11$ as:

> **`settled[0]` (current):** `"(0.233, 0.135, and 0.101 ± 0.005 vs string/M-theory values 0.2417, 0.1389, and π²/96 ≈ 0.1028)"`

Both the $D = 9$ and $D = 10$ bootstrap lower bounds are **misquoted well outside the published error bars** (and omit their published uncertainties). In **Table 1** of both `arXiv:2212.00151` (v1, the sole arXiv version, `WhereIsMtheory.tex`, Section 4, lines 620–636) and the published journal article *JHEP* 06 (2023) 064 (`doi:10.1007/JHEP06(2023)064`, Table 1), the exact extrapolated bootstrap lower bounds are:

| Dimension $D$ | Published bootstrap bound (Table 1) | `PC-1980` `settled[0]` | Error (bias / $\sigma$) | String/M-theory minimum | True gap vs. catalog gap |
|---|---|---|---|---|---|
| $D = 9$ | **`0.223 ± 0.002`** | `0.233` | **`+0.010` (`+5.00σ`)** | `0.241752` | `0.0188` (`7.8%`) vs. spurious `0.0088` (`3.6%`) |
| $D = 10$ | **`0.124 ± 0.003`** | `0.135` | **`+0.011` (`+3.67σ`)** | `0.138949` (IIB) | `0.0149` (`10.8%`) vs. spurious `0.0039` (`2.8%`) |
| $D = 11$ | `0.101 ± 0.005` | `0.101 ± 0.005` | `0.000` (`0.00σ`) | `π²/96 ≈ 0.102808` | `0.0018` (`1.8%`) (matches) |

Neither `0.233` nor `0.135` appears **anywhere** in either `arXiv:2212.00151` (`0` occurrences each in the full TeX source) or the published *JHEP* 06 (2023) 064 PDF (`0` occurrences each). Because `PC-1980` explicitly asks whether nonperturbative S-matrix bootstrap lower bounds saturate the string/M-theory minima, inflating the $D = 9$ and $D = 10$ bounds by $+5.0\sigma$ and $+3.7\sigma$ materially misrepresents the benchmark gaps to string theory (shrinking the $D = 10$ gap by nearly a factor of $4$, from $10.8\%$ down to $2.8\%$).

Please correct `settled[0]` to the exact Table 1 values with uncertainties and locator. Suggested minimal replacement wording:

> **`settled[0].text` (revised):** "Guerrieri, Murali, Penedones, and Vieira (2022/2023) computed primal S-matrix bootstrap lower bounds on the leading $R^4$ coefficient $\alpha$ in maximal supergravity for $D = 9, 10, 11$ ($0.223 \pm 0.002$, $0.124 \pm 0.003$, and $0.101 \pm 0.005$ vs. string/M-theory minima $0.241752$, $0.138949$, and $\pi^2/96 \approx 0.102808$), finding no upper bound."
>
> **`settled[0].locator` (revised):** `"Sec. 4, Table 1"`

This correction leaves `PC-1980`'s problem statement, `still_open` target, `status: "partially_resolved"`, and `settled[1]` (Bossard & Loty 2025) completely unaffected (there are no accepted community solutions on `PC-1980`).

### Evidence and references

#### 1. Exact primary-source table and symbolic verification (`verify.py`)

1. **Verbatim Table 1 from `arXiv:2212.00151` (`WhereIsMtheory.tex`, lines 622–636) and *JHEP* 06 (2023) 064 (Table 1):**
   - `9  | 0.223 ± 0.002 | 0.241752`
   - `10 | 0.124 ± 0.003 | 0.138949`
   - `11 | 0.101 ± 0.005 | 0.102808`
   - Table 2 (`(N, L) = (30, 200)` finite-truncation vs. large-$N, L$ extrapolation) repeats the identical extrapolated values `0.223 ± 0.002`, `0.124 ± 0.003`, and `0.101 ± 0.005`.
   - Full-text searches of both `WhereIsMtheory.tex` (`arXiv:2212.00151v1`) and the published PDF `10.1007/JHEP06(2023)064.pdf` confirm **zero occurrences** of `0.233` and **zero occurrences** of `0.135`.
2. **Exact symbolic verification in `verify.py`:** Confirms the Type IIA minimum $\alpha_{\min}^{\mathrm{IIA}} = \frac{\pi^{3/2}\zeta(3)^{1/4}}{24\sqrt{3}} \approx 0.14026012$ (attained at $g_s^2 = 9\zeta(3)/\pi^2$, matching `~0.1403` in Sec. 2), the 11D M-theory value $\pi^2/96 \approx 0.10280838$, and the exact catalog discrepancies ($+0.010 = +5.00\sigma$ in $D = 9$ and $+0.011 = +3.67\sigma$ in $D = 10$).

#### 2. Verified primary sources and catalog snapshot

- **A. Guerrieri, H. Murali, J. Penedones, and P. Vieira**, *"Where is M-theory in the space of scattering amplitudes?"*, *JHEP* 06 (2023) 064, https://doi.org/10.1007/JHEP06(2023)064, arXiv:2212.00151 (https://arxiv.org/abs/2212.00151, v1 posted Dec. 2022; cited on PC-1980): Section 4, Table 1 and Table 2 (both TeX source and published JHEP PDF opened and verified verbatim).
- **A. Guerrieri, J. Penedones, and P. Vieira**, *"Where is String Theory in the Space of Scattering Amplitudes?"*, *Phys. Rev. Lett.* 127, 081601 (2021), arXiv:2102.02847 (https://arxiv.org/abs/2102.02847, posted Feb. 2021): earlier $D = 10$ study reporting $\alpha \gtrsim 0.14$ (neither `0.233` nor `0.135` appears there either).
- **Catalog snapshot audited:** `OpenRSI-Foundation/openrsi-physics` commit `742c28af8d0e150fa3a8535785bf1d32df3d883c` (2026-12-17T03:22:28Z), [data/commons_founding.json](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/742c28af8d0e150fa3a8535785bf1d32df3d883c/data/commons_founding.json).

### Verbatim excerpt from `commons_founding.json`

- `status`: `"partially_resolved"`
- `settled[0]`:
  - `text`: `"Guerrieri, Murali, Penedones, and Vieira (2022) computed primal S-matrix bootstrap lower bounds on the leading R^4 coefficient α in maximal supergravity for D = 9, 10, 11 (0.233, 0.135, and 0.101 ± 0.005 vs string/M-theory values 0.2417, 0.1389, and π²/96 ≈ 0.1028), finding no upper bound."`
  - `url`: `"https://arxiv.org/abs/2212.00151"`
  - `locator`: `""`
