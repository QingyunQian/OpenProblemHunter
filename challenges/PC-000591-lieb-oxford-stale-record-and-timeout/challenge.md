# [Challenge] PC-591: Registered exact-certificate checker still compares against stale `1.53417336` (awarding `level: A / L3 / improves_record: true` for `1.53145`, `+0.0807` worse than Pálsson's `C_0 ≈ 1.4508` already in `still_open`) and violates its own `180 s` serial timeout

### Problem

PC-591

### Challenge type

Scoring or milestone levels are unreasonable

### Description

`PC-591` (`checker: "exact certificate"`, `verification: "checker"`, `status: "open"`, `checked: "2026-11-29"`) asks for the sharp three-dimensional universal Lieb–Oxford constant $C_{\mathrm{LO}}$. `PC-591`'s *own* catalog card (`settled` and `still_open`) already incorporates Gunnar K. Pálsson's breakthrough paper *The Lieb-Oxford Constant Lies Below the Ion-Sphere Value* (`arXiv:2612.12980`, submitted `2026-12-08`, posted `2026-12-09`, formally verified in Lean 4), which proves strictly:
$$C_{\mathrm{LO}} < C_0 = \frac{9}{10}\left(\frac{4\pi}{3}\right)^{1/3} \approx 1.4507927586,$$
narrowing the entire remaining open window to $[1.4442,\; 1.450793]$ (width $0.006593$).

Yet `PC-591`'s registered automated checker (`checker: "exact certificate"`, V2 multichannel spherical-shell verifier) has two concrete scoring and runtime defects — both explicitly flagged in accepted submission `#738`'s official `verification_report`:

1. **Stale `records.json` (`1.53417336`) awards `level: A, milestone: L3, improves_record: true` to certificates `+0.080655` worse than the already-listed `still_open` ceiling $C_0 \approx 1.4508$.** On `2026-12-13` (four days after `arXiv:2612.12980` was posted), submission `#738` passed `PC-591`'s unmodified checker with:
   ```json
   {"valid": true, "level": "A", "milestone": "L3", "score": 1.5314481338305337, "improves_record": true}
   ```
   with checker message *"certified C_LO <= 1.5314481338 strictly improves record 1.53417336"*. Because `1.53144813` exceeds Pálsson's already-published $C_0 = 1.45079276$ by **`+0.08065538`** (**+5.56%**, or **12.23×** wider than the *entire* remaining open interval $[1.4442,\; 1.450793]$!), `#738` had to be manually downgraded two grades from `level: A / L3` to Grade `C`. Moreover, `#738`'s own independent dual certificate (`record/fixed.json`) proves that at those fixed 98 shell measures no nonnegative allocation can improve below `1.531010259322251710` — still `+0.08021750` above $C_0$. Indeed, `#738`'s official `verification_report` explicitly logs a maintainer action item: **`Problem metadata staleness (maintainer action item): files/problem/verifier/records.json (1.53417336) and files/problem/entry.json (checked 2026-11-29)`**.
2. **The unmodified serial V2 verifier exceeds its own `problem.yaml` `180 s` timeout on accepted `#738`.** As documented in `#738`'s `README.md` (`record/serial.json`) and explicitly noted in `#738`'s official `verification_report` (*"Nominal verifier timeout exceeded on serial runs: files/problem/verifier/problem.yaml specifies timeout: 180 s, whereas the unmodified serial V2 verifier took 382.981 s"*), verifying `#738`'s 781,216-rectangle certificate takes **`382.981 s`** (**2.128×** over the nominal `180 s` limit) on Intel Xeon Gold 6134, forcing contributors either to degrade the bound (`compact/` took `149.379 s` at `1.532525`) or rely on an unmerged 8-process parallel patch (`130.425 s`).

Please update `PC-591`'s verifier record baseline to Pálsson's $C_0 = \frac{9}{10}(4\pi/3)^{1/3} \approx 1.45079276$ (`arXiv:2612.12980`) and retire `L3 / level: A / improves_record: true` credit for multichannel shell certificates above $C_0$ (or explicitly scope the V2 shell checker as a historical sub-method benchmark below `L3`, with a realistic timeout if retained). Suggested minimal replacement wording for the checker scope note:

> **Checker record & scope note (revised):** "Following Pálsson (`arXiv:2612.12980`, Dec 2026, Lean-verified), the published upper bound on $C_{\mathrm{LO}}$ is strictly below $C_0 = \frac{9}{10}(4\pi/3)^{1/3} \approx 1.45079276$. The V2 multichannel spherical-shell checker (`records.json` previously `1.53417336`) is superseded for universal record claims (`improves_record` and `L3 / level: A` require certifying $C_{\mathrm{LO}} < C_0$ rather than beating `1.53417336`); any retained serial shell-certificate verifier should also raise or parallelize its nominal `180 s` timeout (exceeded at `382.981 s` by `#738`)."

This update preserves full accepted credit for `#151` (`Audited`, Grade `A`), `#247` (`Checker-accepted`, Grade `A`), and `#738` (`Checker-accepted`, Grade `C`), while bringing `PC-591`'s checker record line into consistency with its own `still_open` field.

### Evidence and references

#### 1. Independent symbolic and numerical verification (`verify.py`)

Running `python3 -I -W ignore::RuntimeWarning verify.py` inside `PC-591/` passes all assertions (exit code 0):

1. **Exact symbolic derivation of the ion-sphere constant $C_0$:** Integrating Newton's shell potential $\Phi(r) = 2\pi\rho_0(R^2 - r^2/3)$ for a unit-charge uniform ball $B_R$ ($\rho_0 = \frac{3}{4\pi R^3}$), SymPy verifies $D[\rho] = \frac{3}{5R}$, electron–background attraction $E_{\mathrm{eb}} = -\Phi(0) = -\frac{3}{2R}$, net energy $E_{\mathrm{ion}} = -\frac{9}{10R}$, and $\int_{B_R}\rho^{4/3}\,dx = \rho_0^{1/3}$, yielding $C_0 = \frac{9}{10}(4\pi/3)^{1/3} = 1.4507927586148226766\ldots$ (`mpmath` 50-digit evaluation).
2. **Quantitative staleness & timeout audit:** Against the true remaining open window $[1.4442,\; 1.45079276]$ (width $0.00659276$), `records.json` (`1.53417336`) sits $+0.08338060$ above $C_0$, `#738`'s `level: A / L3` bound (`1.5314481338305337`) sits $+0.08065538$ (**+5.559%**, or **12.23×** the remaining open window) above $C_0$, `#738`'s fixed-measure dual floor (`1.531010259322251710`) remains $+0.08021750$ above $C_0$, and the unmodified serial runtime (`382.981 s`) is **2.128×** the nominal `180 s` timeout.
3. **Catalog audit:** Confirms `PC-591`'s `settled` and `still_open` already cite `arXiv:2612.12980` and `C_0 ≈ 1.4508`, while `#738` was manually downgraded to Grade `C` with both metadata staleness and serial timeout explicitly flagged in `verification_report`.

#### 2. Verified primary sources and catalog snapshot

- **Gunnar K. Pálsson (2026)**, *The Lieb-Oxford Constant Lies Below the Ion-Sphere Value*, `arXiv:2612.12980` (https://arxiv.org/abs/2612.12980, submitted `2026-12-08`, posted `2026-12-09`; proves $C_{\mathrm{LO}} < C_0 = \frac{9}{10}(4\pi/3)^{1/3} \approx 1.4508$ in Lean 4).
- **Accepted submission `#738`** (https://github.com/OpenRSI-Foundation/physics-commons/issues/738, `Checker-accepted`, Grade `C`; commit `ce462d51db6e0c824599e6b38bdb06330db4fec7` of `powerofjinbo/lieb-oxford-certificate`, `README.md`, `record/audit.json`, `record/fixed.json`; official verdict `{"valid": true, "level": "A", "milestone": "L3", "score": 1.5314481338305337, "improves_record": true}` with message *"strictly improves record 1.53417336"*; `verification_report` explicitly logs both `timeout: 180 s` vs `382.981 s` and `Problem metadata staleness (maintainer action item): files/problem/verifier/records.json (1.53417336)`).
- **Earlier accepted submissions `#151` and `#247`** (https://github.com/OpenRSI-Foundation/physics-commons/issues/151 and https://github.com/OpenRSI-Foundation/physics-commons/issues/247, both Grade `A`, certifying `1.5338543774` and `1.532813006302011` prior to `#738`).
- **Catalog snapshot audited:** `OpenRSI-Foundation/openrsi-physics` commit `742c28af8d0e150fa3a8535785bf1d32df3d883c`, `data/commons_founding.json` and `data/commons_contributions.json`.

#### 3. Verbatim excerpt from `commons_founding.json`

- `status`: `"open"`
- `checked`: `"2026-11-29"`
- `checker`: `"exact certificate"`
- `verification`: `"checker"`
- `settled[0]`:
  > "Pálsson proves C_LO ≤ C_0 and then the strict bound C_LO < C_0, where C_0 = (9/10)(4π/3)^{1/3} ≈ 1.4508 is the value for an electron centred in a uniform neutralizing sphere; both theorems are formally verified in Lean 4. This is below every earlier upper bound and within 0.5% of the Wigner-crystal value ≈ 1.4442."
- `still_open`:
  > "Determine the sharp universal constant C_LO. It now lies between about 1.4442 (Wigner's electron crystal) and C_0 ≈ 1.4508; whether it equals the crystal value remains open."

### Affected submission

https://github.com/OpenRSI-Foundation/physics-commons/issues/738 (`Checker-accepted` `level: A / L3 / improves_record: true` downgraded to Grade `C` because `records.json = 1.53417336` predates Pálsson `arXiv:2612.12980`; serial run `382.981 s` exceeded nominal `180 s` timeout; accepted credit for `#151`, `#247`, and `#738` preserved in full)
