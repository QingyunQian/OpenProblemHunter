# [Challenge] PC-5222: Registered `L3 / level: A` Lean target `LaughlinGap.square_torus_one_third_gap` awards top automated credit for a theorem proved 38–45 days pre-freeze (Hou Oct 2026; Bradlyn et al. Oct 2026), forcing a 2-grade downgrade (`A -> C`) on `#1081`, while `PC-5222` omits both pre-freeze torus proofs and keeps stale `"open"` / truncated `still_open`

### Problem

PC-5222

### Challenge type

Scoring or milestone levels are unreasonable

### Description

`PC-5222` (`checker: "checker for a scoped milestone"`, `verification: "lean"`, `status: "open"`, `checked: "2026-12-01"`) asks to establish or refute a uniform thermodynamic bulk spectral gap for Laughlin parent Hamiltonians on a round sphere ($p \ge 4$) and on a square torus ($p \ge 2$), concluding: *"In particular, establish or refute the gap for the full fermionic $V_1$ interaction at $\nu = 1/3$ on square tori."* Its registered Lean 4 checker tests three theorems (`LaughlinGap.square_torus_one_third_gap`, `LaughlinGap.higher_sphere_laughlin_gaps`, `LaughlinGap.square_torus_other_laughlin_gaps`) and awards **`{"valid": true, "level": "A", "milestone": "L3", "score": 1}`** for proving just the single existential statement `LaughlinGap.square_torus_one_third_gap` (reproduced verbatim in `#1081`'s `submission/Solution.lean`, lines 112–117 and 13215–13217):

```lean
def HasBulkGap (p : Nat) {d : Nat → Nat}
    (family : (n : Nat) → ManyBodyMatrix n (d n)) : Prop :=
  ∃ cutoff : Real, 0 < cutoff ∧
    ∃ start : Nat, 2 ≤ start ∧
      ∀ n ≥ start, ∀ E : Real, 0 < E →
        IsSectorEigenvalue p (family n) E → cutoff ≤ E

theorem square_torus_one_third_gap (v₁ : ℝ) (hv₁ : 0 < v₁) :
    HasBulkGap 3 (squareTorusHamiltonian 3 (fun _ => v₁))
```

This milestone scoring and catalog state have three concrete defects directly confirmed by `#1081`'s official `verification_report` and primary repository timestamps:

1. **The `L3 / level: A` Lean target `square_torus_one_third_gap` was already proved 38–45 days before `PC-5222`'s `2026-12-01` freeze date, forcing a 2-grade manual downgrade (`level: A / L3` $\to$ `Grade C`) on `#1081`.** Submission `#1081` (`Machine-verified`) proved `LaughlinGap.square_torus_one_third_gap` alone (`accepted 1/3`) and received `{"valid": true, "level": "A", "milestone": "L3", "score": 1}` from the official checker. Yet `#1081`'s own official `verification_report` explicitly states:
   > *"The mathematical proposition (existence of a uniform positive bulk gap for the full fermionic V1 interaction on large square tori at filling 1/3) is not new relative to two unpeer-reviewed GitHub proposed result proofs: Hou (Oct 2026, cited in the issue, confirmed public on 11 Dec 2026 by Open Quantum Problems issue #118) and Bradlyn et al."*
   Direct GitHub commit inspection confirms both pre-freeze dates:
   - **Xiang-Jian Hou (with advice from Ying-Hai Wu)**, `certainpineapple/Laughlin-torus-gap` commit `22144aa114af547e6b9e17403346f372244bdfff` committed **`2026-10-17T00:45:56Z`** (**45 days before `PC-5222`'s `2026-12-01` freeze**; revised `16 Oct 2026` from `12 Oct 2026` draft, claiming $H^2 \ge \gamma H$ for every $\gamma < 0.04616733319001$ on all large flat magnetic tori with selected Lean 4 verification).
   - **Barry Bradlyn et al.**, `bbradlyn/hr-torus-proof` (`papers/laughlin/main.pdf`, *An explicit uniform spectral gap for the Laughlin state parent Hamiltonian on rectangular tori*, 44 pages) initially committed at `d5eddc5c895d` on **`2026-10-24T03:48:54Z`** (**38 days before freeze**).
   Consequently, `#1081` (whose own internal existential witness $g = v_1(1/200 - 10^{-24}), N_0 = 10^{17}$ is **9.23× smaller** than Hou's `0.04616733` gap bound) had to be manually downgraded two grades from `level: A / L3 / score: 1` to **`Grade C`**.
2. **`PC-5222`'s `settled` field completely omits both Oct 2026 pre-freeze torus proofs — even citing `arXiv:2610.18854` as leaving the torus open — while already listing an unpeer-reviewed GitHub repo for the bosonic sphere.** Notably, `PC-5222`'s `settled[3]` already cites `Shencongli/bosonic-laughlin-spectral-gap` (GitHub PDF for the bosonic sphere), yet `settled` omits both `certainpineapple/Laughlin-torus-gap` (Oct 17, 2026) and `bbradlyn/hr-torus-proof` (Oct 24, 2026) and instead states under `settled[2]` (`arXiv:2610.18854`) *"while explicitly leaving the torus case, bosonic states ($\nu = 1/2$), and higher-clustering states open"*.
3. **Stale `status: "open"` and truncated `still_open`.** Even after accepting Machine-verified `#1081` for the square-torus $\nu = 1/3$ target, `PC-5222` remains `status: "open"` and its `still_open` field is truncated to the setup sentence *"Fix the magnetic length $\ell_B$ and a filling $\nu=1/p$, with bosons for even $p\ge 2$ and fermions for odd $p\ge 3$."*

Please downgrade `LaughlinGap.square_torus_one_third_gap` from `L3 / level: A` (to a baseline formalization milestone, e.g., `L1`/`L2`), reserve `L3`/`L4` for the genuinely open targets (`higher_sphere_laughlin_gaps` for $p \ge 4$ and `square_torus_other_laughlin_gaps` for $p \neq 3$, or sharp quantitative bounds beating Hou/Bradlyn), and update `PC-5222`'s `status`, `settled`, and `still_open`. Suggested minimal replacement wording:

> **`status`:** `"partially_resolved"`
>
> **`settled` (additions):**
> - "Xiang-Jian Hou (Oct 2026, `certainpineapple/Laughlin-torus-gap@22144aa`, unpeer-reviewed preprint with selected Lean 4 checks) and Barry Bradlyn et al. (Oct 2026, `bbradlyn/hr-torus-proof@d5eddc5`, `papers/laughlin/main.pdf`, unpeer-reviewed preprint) presented proofs of a uniform thermodynamic spectral gap for the fermionic $\nu = 1/3$ ($V_1$) Laughlin parent Hamiltonian on large square/rectangular tori (Hou obtaining $\gamma < 0.04616733319001$)."
> - "Accepted Machine-verified submission `#1081` (Dec 2026, Grade `C`) independently formalized `LaughlinGap.square_torus_one_third_gap` end-to-end in Lean 4 against the official definitions (with internal existential witness $g = v_1(1/200 - 10^{-24}), N_0 = 10^{17}$)."
>
> **`still_open` (revised):** "With the fermionic $\nu = 1/3$ ($V_1$) square-torus gap addressed by pre-freeze Oct 2026 preprints (Hou; Bradlyn et al.) and Lean-verified by `#1081`, what remains open is establishing or refuting a uniform thermodynamic bulk gap $\liminf_{N\to\infty}\Delta_N > 0$ for higher spherical denominators ($p \ge 4$) and for other square-torus fillings ($p = 2$ bosonic $V_0$ and $p \ge 4$)."
>
> **Checker milestone note (revised):** "Downgrade `LaughlinGap.square_torus_one_third_gap` alone from `L3 / level: A` to a baseline formalization check (`L1`/`L2`), reserving `L3`/`L4` for `higher_sphere_laughlin_gaps` ($p \ge 4$) and `square_torus_other_laughlin_gaps` ($p \neq 3$)."

This revision preserves full accepted credit for `#1081` while ensuring `L3 / level: A` is not awarded for re-proving a pre-freeze torus result.

### Evidence and references

#### 1. Independent symbolic and numerical verification (`verify.py`)

Running `python3 -I -W ignore::RuntimeWarning verify.py` inside `PC-5222/` passes all assertions (exit code 0):

1. **Exact finite-size square-torus $\nu = 1/3$ Haldane $V_1$ diagonalization:** Implementing the exact verbatim `torusWeyl` and `torusPseudopotential` definitions from `#1081`'s `Solution.lean` lines 76–102 (`Q = 3N`, Laguerre $L_1(t) = 1 - t$), exact diagonalization in the $N$-fermion antisymmetric sector confirms:
   - $N = 2, Q = 6$ ($\dim = 15$): exact 3-fold degenerate Laughlin zero-mode ground space (`n_zero = 3`) and spectral gap $\Delta_2 = 0.703031895781\,v_1$.
   - $N = 3, Q = 9$ ($\dim = 84$): exact 3-fold degenerate Laughlin zero-mode ground space (`n_zero = 3`) and spectral gap $\Delta_3 = 0.511572785521\,v_1$.
2. **Pre-freeze chronology & quantitative witness comparison:** Confirms Hou's commit (`2026-10-17`) precedes `PC-5222`'s `checked: "2026-12-01"` by **45 days**, Bradlyn et al.'s commit (`2026-10-24`) precedes freeze by **38 days**, and Hou's torus gap constant (`0.04616733319001`) is **9.23×** larger than `#1081`'s internal existential witness (`1/200 - 10^-24`, $N_0 = 10^{17}$).
3. **Catalog audit:** Confirms `PC-5222` retains `status: "open"`, truncated `still_open`, omits both `certainpineapple` and `bbradlyn` from `settled` while quoting `arXiv:2610.18854` as *"leaving the torus case... open"*, and that `#1081` is `Machine-verified` (`level: A / L3 / score: 1`) yet manually downgraded to `grade: "C"`.

#### 2. Verified primary sources and catalog snapshot

- **Xiang-Jian Hou (with advice from Ying-Hai Wu) (Oct 2026)**, *Laughlin gaps on large flat tori*, https://github.com/certainpineapple/Laughlin-torus-gap/tree/22144aa114af547e6b9e17403346f372244bdfff (GitHub API commit metadata verified directly: committer date `2026-10-17T00:45:56Z`; `README.md` dated *"revised 16 October 2026 from the mathematical draft of 12 October 2026"*; also referenced in `jpbruneton/open_quantum_problems#118`).
- **Barry Bradlyn et al. (Oct 2026)**, `bbradlyn/hr-torus-proof`, `papers/laughlin/main.pdf` (*An explicit uniform spectral gap for the Laughlin state parent Hamiltonian on rectangular tori*, 44 pages), https://github.com/bbradlyn/hr-torus-proof (GitHub API commit history verified directly: initial release `d5eddc5c895d` on `2026-10-24T03:48:54Z`).
- **Accepted submission `#1081`** (https://github.com/OpenRSI-Foundation/physics-commons/issues/1081, `Machine-verified`, Grade `C`; commit `5f7b494fb1871c6e002afcdea8ee2cda947f37e4` of `Greninja933/pc-5222-laughlin-gap`, `README.md` lines 38–41 and `submission/Solution.lean` lines 76–118 and 13215–13217; official checker returned `{"valid": true, "level": "A", "milestone": "L3", "score": 1}`, `accepted 1/3: ['LaughlinGap.square_torus_one_third_gap']`; official `verification_report` states *"not new relative to two unpeer-reviewed GitHub proposed result proofs: Hou (Oct 2026)... and Bradlyn et al."*).
- **Catalog snapshot audited:** `OpenRSI-Foundation/openrsi-physics` commit `742c28af8d0e150fa3a8535785bf1d32df3d883c`, `data/commons_founding.json` and `data/commons_contributions.json`.

#### 3. Verbatim excerpt from `commons_founding.json`

- `status`: `"open"`
- `checked`: `"2026-12-01"`
- `checker`: `"checker for a scoped milestone"`
- `verification`: `"lean"`
- `statement` (concluding sentence):
  > "Determine whether liminf_{N→∞} Δ_N>0 for each fixed p≥4 on the sphere and for the square-torus sequence at p≥2. In particular, establish or refute the gap for the full fermionic V₁ interaction at ν=1/3 on square tori."
- `still_open`:
  > "Fix the magnetic length ℓ_B and a filling ν=1/p, with bosons for even p≥2 and fermions for odd p≥3."
- `settled[2]` (`arXiv:2610.18854`):
  > "Independently proves a uniform thermodynamic gap (> 1/100) for the spherical fermionic nu = 1/3 Laughlin parent Hamiltonian via SDP rank stability, while explicitly leaving the torus case, bosonic states (nu = 1/2), and higher-clustering states open."

### Affected submission

https://github.com/OpenRSI-Foundation/physics-commons/issues/1081 (`Machine-verified` Grade `C`, awarded `level: A, milestone: L3, score: 1` for `LaughlinGap.square_torus_one_third_gap` despite pre-freeze Oct 2026 torus proofs by Hou and Bradlyn et al.; accepted credit preserved in full)
