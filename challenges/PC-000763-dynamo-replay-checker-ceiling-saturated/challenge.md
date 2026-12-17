# [Challenge] PC-763: Registered checker deterministically computes a unique maximal score (`0.762650...`) from bundled archive files against a qualitative `1/2` baseline, awarding `level: A / L3` for replay and saturating the ceiling (`#679`, `#1358`)

### Problem

PC-763

### Challenge type

Scoring or milestone levels are unreasonable

### Description

`PC-763` (`checker: "checker for a scoped milestone"`, `verification: "checker"`, `checked: "2026-11-29"`) asks for the $R_m \to \infty$ pre-saturation magnetic field strength scaling of a closed helical dynamo. Its registered scoped checker (`check.py`) evaluates a submitted 15-element vector `loss_lower_bounds` ($b_1, \dots, b_{15}$) against four bundled reference files from a single archived finite-$R_m$ simulation — Zhou & Blackman's run `k4h1d100` (run A6, $R_m \approx 500$, $P_m = 100$, *Phys. Rev. E* **109**, 015206, 2024; `arXiv:2302.06042`).

This checker design has an intrinsic benchmark-ceiling and milestone-calibration defect, explicitly flagged verbatim in `#679`'s official `verification_report` as **`Benchmark-ceiling design note (verifier-side, not submitter error): check.py deterministically computes supported_loss from four bundled archive files`**:

1. **Deterministic archive replay automatically earns `level: A, milestone: L3, improves_record: true` with no mathematical or physical optimization.** At each of the 15 eligible outputs ($0.55 \le \chi \le 0.65$, $t = 1012.5015 \ldots 1127.5015$), `check.py` deterministically computes three exact rational helicity-loss estimates ($L_s = H_0 - H_L - H_S$, $L_v = H_0 - H_v(t)$, $L_j = 2\eta \int_0^t J_v\,dt$) from the four bundled archive files and defines the largest admissible loss bound $S_i = \min(L_s, L_v, L_j) - 0.02 |H_L(t_i)|$. The objective is $\min_i b_i / |H_L(t_i)|$ subject to $b_i \le S_i$, compared against the paper's qualitative bin-averaged remark $T_D < T_R$ (i.e. $T_R/\tilde{E}_L > 1/2$). Because $S_i / |H_L(t_i)| \ge 0.762650 > 1/2$ across all 15 outputs, simply replaying the checker's own formula in exact rational arithmetic and rounding $S_i$ down to 24 decimals (`#679`, `solve_pc763.py`) immediately beats the qualitative `1/2` comparator by **`+52.53%`** and receives `{"valid": true, "level": "A", "milestone": "L3", "score": 0.7626500661801154, "improves_record": true}`.
2. **The benchmark ceiling is permanently saturated to within $1.6 \times 10^{-21}$ by `#679`, causing 2-grade manual downgrades (`level: A` $\to$ `Grade C`) on both `#679` and `#1358`.** At the binding first output ($t_1 = 1012.5015$, $|H_L(t_1)| = 3140449999943 / 5000000000000000$), `#679`'s 24-decimal floor $b_1 = 0.000479012880058374533798$ achieves the exact rational objective `239506440029187266899 / 314044999994300000000` ($\approx 0.7626500661801155$). Because $S_1 - b_1 < 10^{-24}$, no admissible submission can exceed `#679`'s objective by more than $10^{-24}/|H_L(t_1)| < 1.592 \times 10^{-21}$. Indeed, `#679`'s own submitter explicitly wrote *"This is a grade-C benchmark refinement. The record 1/2 is the paper's qualitative T_D < T_R from bin-averaged data, so any exact replay of the archive beats it"*, and subsequent submission `#1358` tied `#679`'s exact rational ceiling `239506440029187266899/314044999994300000000` and was likewise downgraded from `level: A / L3` to Grade `C`.

Please retire or recalibrate `PC-763`'s `k4h1d100` replay checker so that trivial archive replay does not award `level: A / L3 / improves_record: true`, and mark the fixed-archive replay milestone as permanently saturated. Suggested minimal replacement checker scope note:

> **Checker scope note (revised):** "The V1 `k4h1d100` replay checker deterministically bounds $b_i \le \min(L_s, L_v, L_j) - 0.02|H_L(t_i)|$ from four bundled archive files and compares against the qualitative `1/2` ($T_D < T_R$) baseline. Its exact deterministic ceiling (`239506440029187266899/314044999994300000000 ≈ 0.762650066`, within $1.6 \times 10^{-21}$ of unrounded optimum) was permanently saturated by accepted `#679` (and tied by `#1358`). Further replay submissions on run `k4h1d100` cannot improve this objective; new work should target the open $R_m \to \infty$ scaling or multi-run/analytic helicity-budget bounds via written review."

This revision preserves full accepted credit for `#679` and `#1358` while aligning `PC-763`'s automated scoring with the verifier's own design audit.

### Evidence and references

#### 1. Independent symbolic and numerical verification (`verify.py`)

Running `python3 -I -W ignore::RuntimeWarning verify.py` inside `PC-763/` passes all assertions (exit code 0):

1. **Exact rational ceiling verification:** Using `fractions.Fraction` on `#679`'s exact 15-element `submission/bounds.json`, the binding output $b_1 = 0.000479012880058374533798$ divided by `#679`'s exact `check.py` objective `239506440029187266899 / 314044999994300000000` recovers $|H_L(t_1)| = 3140449999943 / 5000000000000000 = 6.280899999886 \times 10^{-4}$ (matching `solve_output.txt` row 1: `t = 1012.5015, |H_L| = 6.2809e-04`).
2. **Overshoot above qualitative baseline and quantization gap:** `obj_exact = 0.7626500661801155` exceeds the qualitative record `1/2` by `+52.5300%` purely via deterministic rational evaluation of the bundled files, and the 24-decimal floor rounding leaves a residual quantization gap $< 10^{-24}/|H_L(t_1)| = 1.592 \times 10^{-21}$, proving permanent saturation. Also verifies `#1358`'s exact equal-tolerance breakdown threshold `104309331783618694991913022016659 / 322337320218139406391913022016659 = 0.323603024661`.
3. **Catalog audit:** Confirms both `#679` and `#1358` received `Checker-accepted` (`level: A, milestone: L3`) yet were manually downgraded 2 grades to `C`, and confirms verbatim presence of `"Benchmark-ceiling design note (verifier-side, not submitter error)"` in `#679`'s official `verification_report`.

#### 2. Verified primary sources and catalog snapshot

- **Accepted submission `#679`** (https://github.com/OpenRSI-Foundation/physics-commons/issues/679, `Checker-accepted`, Grade `C`; commit `205cfe4d42eeecace4ecdb0945c54e25dd11f3b1` of `da-qing-wa/physics-commons-pc763`, `solve_pc763.py`, `solve_output.txt`, `submission/bounds.json`, `check_output.txt`, `README.md`; official verdict `{"valid": true, "level": "A", "milestone": "L3", "score": 0.7626500661801154, "improves_record": true}`; official `verification_report` explicitly flags `"Benchmark-ceiling design note (verifier-side, not submitter error): check.py deterministically computes supported_loss from four bundled archive files"`).
- **Accepted submission `#1358`** (recorded verbatim in `commons_contributions.json`, `Checker-accepted`, Grade `C`; official `verification_report` states *"On the official 15-output checker objective, this submission ties #679 and adds no numerical improvement"* and notes `#679` *"already attained the exact PC-763 checker ceiling 239506440029187266899/314044999994300000000"*).
- **Posed source**: H. Zhou & E. G. Blackman, *Helical dynamo growth and saturation at modest versus extreme magnetic Reynolds numbers*, *Phys. Rev. E* **109**, 015206 (2024), `arXiv:2302.06042`, DOI `10.1103/PhysRevE.109.015206` (Crossref verified).
- **Catalog snapshot audited:** `OpenRSI-Foundation/openrsi-physics` commit `742c28af8d0e150fa3a8535785bf1d32df3d883c`, `data/commons_founding.json` and `data/commons_contributions.json`.

#### 3. Verbatim excerpt from `commons_founding.json`

- `status`: `"partially_resolved"`
- `checked`: `"2026-11-29"`
- `checker`: `"checker for a scoped milestone"`
- `verification`: `"checker"`
- `settled[0]` (`#679`):
  > "The checker replays the archived run k4h1d100 (A6, Rm ≈ 500, Pm = 100) in exact rational arithmetic. At all 15 eligible outputs with 0.55 ≤ χ ≤ 0.65 (t = 1012.5–1127.5), the helicity loss supported by the spectral, volume and time-integrated budgets, minus the 2% margin, is at least min_i b_i/|H_L|…"

### Affected submission

https://github.com/OpenRSI-Foundation/physics-commons/issues/679 (`Checker-accepted` `level: A / L3` downgraded to Grade `C`; official `verification_report` flags verifier-side benchmark-ceiling design flaw); `#1358` (`Checker-accepted` Grade `C`, tied `#679`'s exact ceiling; accepted credit preserved in full)
