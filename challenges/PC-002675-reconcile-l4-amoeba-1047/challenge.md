# [Challenge] PC-2675: Reconcile open status and settled record with the Machine-verified L4 (1/1) proof of the full registered model (#1047)

### Problem

PC-2675

### Challenge type

Best known result or record line is wrong: misses a better published result, or relies on one published after the problem's freeze date

### Description

The catalogue entry for **PC-2675** (*Convergence of weakly disordered spectra in the higher-dimensional critical non-Hermitian skin effect to the Amoeba spectrum*, `status = "open"`, `checked = "2026-12-01"`) lists only two prior literature entries in `settled` (`arXiv:2507.09447` for 1D non-Hermitian disorder and `s42005-026-02546-2` Fig. 4f for finite-size numerical evidence) and remains marked `status = "open"`.

However, its entire registered Lean 4 formal target (`checker_scope`):
> "For the published two-dimensional model H(kx,ky) = 2 cos(kx) + i cos(ky), establish a deterministic almost-sure weak spectral limit at each positive onsite disorder strength on centered diagonal-cut rectangles of every positive rational aspect ratio, and show the support of the subsequent zero-disorder weak limit is the clean Amoeba spectrum."

has already been formally proved and accepted in submission [#1047](https://github.com/OpenRSI-Foundation/physics-commons/issues/1047) (**Machine-verified**, accepted 15 December 2026). On attempt 3 against pinned commit `1e51841722a1`, the unmodified official Lean 4 checker returned `{"valid": true, "level": "A", "milestone": "L4", "score": 1}` (`accepted 1/1: ['rhombus_disorder_amoeba']` in 462 s), establishing that for $H(k_x, k_y) = 2\cos k_x + i\cos k_y$ on centered diagonal-cut rectangles of every positive rational aspect ratio with real uniform onsite disorder $[-\delta, \delta]$, the open-boundary eigenvalue counting measures converge almost surely to a deterministic aspect-ratio-independent weak limit whose subsequent $\delta \downarrow 0$ limit is the pushforward of uniform $(\theta_x, \theta_y)$ with support $[-2, 2] + i[-1, 1]$ matching the clean Amoeba spectrum.

Neither `settled`, `status`, nor `still_open` reflects `#1047`. As in upheld precedent [#1378](https://github.com/OpenRSI-Foundation/physics-commons/issues/1378) (PC-277), the listing should be reconciled with the accepted L4 Machine-verified record so contributors know that the registered benchmark model $2\cos k_x + i\cos k_y$ on diagonal-cut rectangles is already formally proved, while general finite-range $d \ge 2$ models and general regular shapes $G$ remain open.

**Minimal suggested replacement wording**

- Update `status` from `"open"` to `"partially_resolved"` and add accepted submission [#1047](https://github.com/OpenRSI-Foundation/physics-commons/issues/1047) to `settled`:
  > "Accepted submission #1047 (**Machine-verified**, level A, milestone L4, 1/1 `rhombus_disorder_amoeba`, 15 December 2026) proves the full registered milestone for $H(k_x, k_y) = 2\cos k_x + i\cos k_y$ on centered diagonal-cut rectangles of every positive rational aspect ratio with real uniform onsite disorder, showing the subsequent $\delta \downarrow 0$ weak limit has support $[-2, 2] + i[-1, 1]$ equal to the clean Amoeba spectrum."
- Update `still_open` to clarify that the remaining open scope concerns general translation-invariant finite-range $d \ge 2$ non-Hermitian Hamiltonians in the pure critical skin regime, general regular lattice shapes $G$ beyond diagonal-cut rectangles, and any remaining bridge between the formalization and the broader physical statement.

**Unaffected scope**

The Machine-verified L4 status and contributor credit of #1047, the registered Lean checker target, and the general multi-band / higher-dimensional ($d \ge 2$) / arbitrary-shape question remain unaffected.

### Evidence and references

- **Accepted Machine-verified L4 submission (#1047):** [Issue #1047](https://github.com/OpenRSI-Foundation/physics-commons/issues/1047), [attempt-3 automatic checker verdict (15 Dec 2026)](https://github.com/OpenRSI-Foundation/physics-commons/issues/1047#issuecomment-7733859343) (`{"valid": true, "level": "A", "milestone": "L4", "score": 1}`, `accepted 1/1: ['rhombus_disorder_amoeba']`), [Machine-verified acceptance decision (15 Dec 2026)](https://github.com/OpenRSI-Foundation/physics-commons/issues/1047#issuecomment-7734892902), and [maintainer confirmation of pinned commit `1e51841722a1` (15 Dec 2026)](https://github.com/OpenRSI-Foundation/physics-commons/issues/1047#issuecomment-7735375849).
- **Upheld precedent:** [#1378](https://github.com/OpenRSI-Foundation/physics-commons/issues/1378) (PC-277).
- **Catalogue snapshot:** `commons_founding.json` at commit `742c28af8d0e150fa3a8535785bf1d32df3d883c` (`no = 2675`, `PC-002675`).
- **Standalone verification:** `verify.py` (passes with exit code 0; confirms `status = "open"` and absence of `#1047` from `settled`, verifies the clean Amoeba spectrum $[-2, 2] + i[-1, 1]$ via exterior zero-winding checks, and checks full 16/16 interior Amoeba bin coverage and exact trace/Schur identities for an 809-site diagonal-cut open rectangle at aspect ratio 2:3 with real onsite disorder $\delta = 0.20$).

#### Verbatim catalog excerpt (`PC-002675`, commit `742c28af8d0e150fa3a8535785bf1d32df3d883c`)

- `status`: `"open"`, `checked`: `"2026-12-01"`
- `checker_scope`: *"For the published two-dimensional model H(kx,ky) = 2 cos(kx) + i cos(ky), establish a deterministic almost-sure weak spectral limit at each positive onsite disorder strength on centered diagonal-cut rectangles of every positive rational aspect ratio, and show the support of the subsequent zero-disorder weak limit is the clean Amoeba spectrum."*
- `settled`: contains only `https://arxiv.org/abs/2507.09447` and `https://www.nature.com/articles/s42005-026-02546-2`; zero mention of `#1047`.

### Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | https://github.com/QingyunQian | QingyunQian | red-team
