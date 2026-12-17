# [Challenge] PC-3074: Registered `L4 / level: A` Lean target `pc003074_periodicAkltQuotientBasisStabilizes` awards maximum automated credit for an existential stabilization consequence of pre-freeze papers (Ren et al. 2022 + Garre Rubio et al. `arXiv:2603.28349v2`), forcing a 2-grade downgrade (`A -> C`) on `#427`

### Problem

PC-3074

### Challenge type

Scoring or milestone levels are unreasonable

### Description

`PC-3074` (`checker: "checker for a scoped milestone"`, `verification: "lean"`, `status: "partially_resolved"`, `checked: "2026-12-01"`) asks to *"find dimensions and explicit local representatives of these cosets [of $V_r(L)/I_r(L)$] for exact scar towers such as the spin-1/2 ferromagnetic and spin-1 AKLT towers, with open boundaries and with periodic boundaries where the tower exists"* and *"establish how the answer behaves as $L$ grows at fixed $r$"*.

Yet `PC-3074`'s sole registered Lean 4 target `pc003074_periodicAkltQuotientBasisStabilizes` (reproduced verbatim in `#427`'s `submission/Solution.lean`, lines 3989–4000) awards maximum automated credit (**`{"valid": true, "level": "A", "milestone": "L4", "score": 1}`**) solely for proving *existential* eventual stabilization of the translation-invariant periodic spin-1 AKLT quotient basis — without determining any quotient dimension, explicit closed-form formula, open-boundary case, or site-dependent case:

```lean
theorem pc003074_periodicAkltQuotientBasisStabilizes
    (range : ℕ) (positiveRange : 0 < range) (residue : Fin 2) :
    ∃ (cutoff dimension : ℕ) (representatives : Fin dimension → SpinOperator range),
      max range 4 ≤ cutoff ∧
      (∀ i, (representatives i).IsHermitian) ∧
      ∀ (length : ℕ), cutoff ≤ length → length % 4 = 2 * residue.val →
        (∀ i, actsByCommonScalar (translateSum length (representatives i))) ∧
        (∀ hamiltonian : SpinOperator length, inScalarSpace range hamiltonian →
          ∃! coefficients : Fin dimension → ℝ,
            inTypeI range
              (hamiltonian -
                ∑ i, coefficients i • translateSum length (representatives i)))
```

This scoring calibration has two concrete defects directly confirmed by `#427`'s intake history and official `verification_report`:

1. **The entire `L4 / level: A` Lean theorem is an immediate consequence of two pre-freeze published papers, forcing a 2-grade manual downgrade (`level: A / L4 / score: 1` $\to$ `Grade C`).** Submission `#427` passed `PC-3074`'s official Lean checker twice with `{"valid": true, "level": "A", "milestone": "L4", "score": 1}` (`accepted 1/1`, 398 s and 357 s). Yet the official `verification_report` explicitly established that **Ren, Liang, & Fang (*Phys. Rev. Research* 4, 013155, Feb 2022, Eqs. 109–110)** (coherent-state MPS representation $|\Psi(z)\rangle = \exp(z Q^\dagger)|\mathrm{AKLT}\rangle$ generating the entire periodic AKLT scar tower) combined with **Garre Rubio, Molnár, Schuch, & Verstraete (`arXiv:2603.28349v2`, Mar/Sep 2026, App. A Thm. 1 & App. C)** (exact finite-ring local characterization criterion for injective MPS eigenstates) — both published well before `PC-3074`'s `2026-12-01` freeze date — directly imply the registered periodic AKLT stabilization theorem once two adjacent sites are blocked into a translation-invariant injective MPS (verified explicitly in `verify.py`: the 2-site blocked tensor $B(z)$ has constant $4 \times 4$ minor determinant $-4 \neq 0$ for *every* $z \in \mathbb{C}$, giving injectivity length 1 block = 2 physical sites!). Accordingly, maintainer `@Schuture` instructed `#427` to downgrade its `Claim` to `partial result` and cite both papers, and `#427` was manually downgraded two grades from `level: A / L4 / score: 1` to **`Grade C`** (despite status `Machine-verified`).
2. **Genuinely novel quantitative solutions (`#481`, `#1266`) fall outside the `L4` checker.** Subsequent accepted submissions `#481` (Grade `B`, proving exact all-range spin-1/2 ferromagnetic counts $r^2 - 1$ / $0$ and exact periodic AKLT counts `0, 1, 4` at $r = 1, 2, 3$) and `#1266` (Grade `B`, classifying all-$q$ qudit symmetric-power towers) solved genuinely open quantitative parts of `PC-3074`, whereas the registered `L4` checker rewards only an existential stabilization statement already implied by pre-freeze MPS theory.

Please downgrade `pc003074_periodicAkltQuotientBasisStabilizes` from `L4 / level: A` (to a baseline formalization milestone, e.g., `L1`/`L2`) and re-anchor `L3`/`L4` milestones on `PC-3074` to genuinely open quantitative targets (such as explicit all-range $r \ge 4$ quotient dimension formulas for the periodic or open-boundary spin-1 AKLT tower, or general open-boundary / site-dependent multi-state scar towers). Suggested minimal replacement wording for the checker scope note:

> **Checker milestone note (revised):** "The existential periodic-AKLT stabilization theorem `pc003074_periodicAkltQuotientBasisStabilizes` follows from blocking Ren et al.'s coherent AKLT MPS (*Phys. Rev. Research* **4**, 013155, 2022) and applying Garre Rubio et al.'s finite-ring injective-MPS criterion (`arXiv:2603.28349v2`, Sep 2026), and was formalized in Lean 4 by accepted `#427` (Grade `C`). It should be scored as a baseline formalization check (`L1`/`L2`), not `L4 / level: A`; top-tier milestones (`L3`/`L4`) should target explicit all-range dimension formulas ($r \ge 4$), open-boundary single-MPS/scar-tower quotients, or site-dependent classifications."

This change preserves full accepted credit for `#427` (`Machine-verified`, Grade `C`), `#481` (Grade `B`), and `#1266` (Grade `B`), while aligning `PC-3074`'s automated scoring with its manual grade rubric.

### Evidence and references

#### 1. Independent symbolic and numerical verification (`verify.py`)

Running `python3 -I -W ignore::RuntimeWarning verify.py` inside `PC-3074/` passes all assertions (exit code 0):

1. **Exact blocked 2-site coherent AKLT MPS injectivity proof:** Using the verbatim AKLT tensors `akltTensor` from `#427`'s `Solution.lean` lines 32–33, SymPy forms the 2-site blocked coherent tensor $B^{(s_1, s_2)}(z) = A_{\mathrm{even}}^{(s_1)}(z) A_{\mathrm{odd}}^{(s_2)}(z)$ ($D = 2$) and verifies that the $4 \times 4$ minor on physical pairs $\{(1,1),(1,0),(1,2),(2,0)\}$ has exact determinant **`-4`** — a nonzero constant completely independent of $z \in \mathbb{C}$, proving exact injectivity length 1 block (= 2 physical sites) across the entire coherent family. Direct many-body evaluation confirms $\exp(z Q^\dagger)|\mathrm{AKLT}\rangle = \operatorname{Tr}(\prod B(z))$ to error $< 10^{-12}$ on periodic rings $L = 4$ (3 scar states, $L \equiv 0 \pmod 4$) and $L = 6$ (3 scar states, $L \equiv 2 \pmod 4$).
2. **Exact periodic AKLT Type-II quotient dimensions:** Exact SVD nullspace/rank computation of $V_r(L)$ and $I_r(L)$ confirms pre-cutoff finite-size excess at $L = 4$ ($r = 1 \to 0$, $r = 2 \to \dim(V_2/I_2) = 11$ with $\dim V_2 = 21, \dim I_2 = 10$) stabilizing at $L = 6$ to $\dim(V_1/I_1) = 0$ and $\dim(V_2/I_2) = 1$ ($\dim V_2 = 11, \dim I_2 = 10$), matching `#481`'s stabilized counts `0, 1, 4` for $r = 1, 2, 3$.
3. **Catalog & chronology audit:** Confirms both Ren et al. (`2022-02-25`) and Garre Rubio et al. (`2026-03-30` / v2 `2026-09-08`) predate `PC-3074`'s `checked: "2026-12-01"`, while `#427` holds `status: "Machine-verified"` (official checker `A / L4 / 1`) yet `grade: "C"` with both pre-freeze citations in `verification_report`.

#### 2. Verified primary sources and catalog snapshot

- **Ren, Liang, & Fang (2022)**, *Deformed symmetry structures and quantum many-body scar subspaces*, *Phys. Rev. Research* **4**, 013155 (Crossref DOI `10.1103/PhysRevResearch.4.013155`, published `2022-02-25`; coherent-state MPS representation of the spin-1 AKLT scar tower, Eqs. 109–110).
- **Garre Rubio, Molnár, Schuch, & Verstraete (2026)**, *The local characterization of global tensor network eigenstates*, `arXiv:2603.28349` (https://arxiv.org/abs/2603.28349, v1 `2026-03-30`, v2 `2026-09-08`; finite-ring local characterization criterion for injective MPS eigenstates, App. A Thm. 1 & App. C).
- **Wang, Gotta, & Moudgalya (2026)**, *Exhaustive Construction of Generalized Parent Hamiltonians for Matrix Product States*, `arXiv:2611.00203` (https://arxiv.org/abs/2611.00203, submitted `2026-10-30`; already cited in `PC-3074` `settled`).
- **Accepted submission `#427`** (https://github.com/OpenRSI-Foundation/physics-commons/issues/427, `Machine-verified`, Grade `C`; commit `2e489ba0a705` of `youn34756-ship-it/PC-003074`, `submission/Solution.lean` lines 32–59 and 3989–4000; official checker attempts 1 and 2 both returned `{"valid": true, "level": "A", "milestone": "L4", "score": 1}`; maintainer comment `C4` required downgrading `Claim` to `partial result` and citing Ren et al. 2022 + Garre Rubio et al. `arXiv:2603.28349v2`; `#427`'s own `Notes` explicitly acknowledges the blocked coherent-MPS derivation).
- **Catalog snapshot audited:** `OpenRSI-Foundation/openrsi-physics` commit `742c28af8d0e150fa3a8535785bf1d32df3d883c`, `data/commons_founding.json` and `data/commons_contributions.json`.

#### 3. Verbatim excerpt from `commons_founding.json`

- `status`: `"partially_resolved"`
- `checked`: `"2026-12-01"`
- `checker`: `"checker for a scoped milestone"`
- `verification`: `"lean"`
- `statement` (concluding sentences):
  > "Find dimensions and explicit local representatives of these cosets for exact scar towers such as the spin-1/2 ferromagnetic and spin-1 AKLT towers, with open boundaries and with periodic boundaries where the tower exists. Establish how the answer behaves as L grows at fixed r. For a single translation-invariant injective MPS on a periodic chain a transfer-matrix construction is already available. Determine the appropriate extension to a single MPS with open ends and to a multi-state target."
- `settled[1]` (`#427`):
  > "Jing-Hong Han (2026) gave a Lean-verified proof that for the full periodic spin-1 AKLT scar tower at every fixed range r ≥ 1, the translation-invariant Type II quotient basis stabilizes for even lengths above L = 4(r + 2) with unique quotient coordinates."

### Affected submission

https://github.com/OpenRSI-Foundation/physics-commons/issues/427 (`Machine-verified` Grade `C`, awarded `level: A, milestone: L4, score: 1` by official Lean checker for an existential stabilization consequence of pre-freeze Ren et al. 2022 + Garre Rubio et al. `arXiv:2603.28349v2`; accepted credit preserved in full)
