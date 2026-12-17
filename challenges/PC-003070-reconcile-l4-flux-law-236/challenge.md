# [Challenge] PC-3070: Reconcile open status and unqualified Still open prompt with the Machine-verified L4 flux-law obstruction (#236) and distortion result (#490)

### Problem

PC-3070

### Challenge type

Best known result or record line is wrong: misses a better published result, or relies on one published after the problem's freeze date

### Description

The catalogue entry for **PC-3070** (*Thermodynamic variational interpretation of the static discrete L²-Wasserstein distance*, `status = "open"`, `checked = "2026-12-01"`) still displays `status = "open"` and an unqualified `still_open` prompt:
> "Can the squared distance be obtained as the optimum of a thermodynamic cost defined from dissipation and kinetic observables of these processes?"

However, the problem's own `statement` explicitly accepts an obstruction for a specified physically motivated class:
> "Give the cost and admissible controls and prove equality for general endpoints, or establish an obstruction for a specified physically motivated class of costs."

and its registered `checker_scope` is precisely the negative flux-law branch:
> "Obstruction on the unit-edge three-vertex path for costs that depend only on the joint time distribution of the one-way probability fluxes of freely controlled, locally detailed-balanced jumps."

That entire registered Lean 4 target (`no_flux_law_representation`) was already formally verified at **level A, milestone L4 (1/1)** in accepted submission [#236](https://github.com/OpenRSI-Foundation/physics-commons/issues/236) (**Machine-verified**, accepted 6 December 2026, already listed in `settled`), alongside accepted submission [#490](https://github.com/OpenRSI-Foundation/physics-commons/issues/490) (**AI-checked**, accepted 12 December 2026, establishing exact optimal multiplicative distortion $D$ for degree-one local additive actions, with its superlinear section subsequently scoped under community review [#1406](https://github.com/OpenRSI-Foundation/physics-commons/issues/1406)).

As in the upheld reconciliation challenge [#1378](https://github.com/OpenRSI-Foundation/physics-commons/issues/1378) (PC-277), leaving `status = "open"` and an unqualified `still_open` prompt on the same page as an accepted L4 Machine-verified theorem covering 100% of `checker_scope` creates a direct record inconsistency and fails to inform new contributors which cost classes are already obstructed versus still open.

**Minimal suggested replacement wording**

- Update `status` from `"open"` to `"partially_resolved"` (reflecting that the registered flux-law obstruction target is Machine-verified at L4 in #236 and degree-one local additive actions have exact distortion $D$ in #490, while costs using instantaneous populations beyond local additive actions, explicit time ordering, or restricted control classes remain open).
- Replace `still_open` with:
  > "The registered Lean target ruling out endpoint-independent flux-law costs on the three-vertex path is Machine-verified at L4 in #236, and degree-one local additive actions have sharp multiplicative distortion equal to graph diameter $D$ in #490 (AI-checked; superlinear section scoped per #1406). What remains open is whether a thermodynamic cost outside these obstructed classes (for example, depending explicitly on populations, time ordering, or restricted control sets) can exactly reproduce static discrete $W_2^2$ for general endpoints, or whether a broader obstruction rules out such classes."

**Unaffected scope**

The formal Lean target (`no_flux_law_representation`), the Machine-verified L4 status of #236, the scoped AI-checked status of #490 (and review #1406), and the earlier literature citations (`arXiv:2601.01273`, `arXiv:2606.00698`) are unaffected.

### Evidence and references

- **Accepted Machine-verified L4 submission (#236):** [Issue #236](https://github.com/OpenRSI-Foundation/physics-commons/issues/236), [automatic checker verdict (6 Dec 2026)](https://github.com/OpenRSI-Foundation/physics-commons/issues/236#issuecomment-7454449511) (`{"valid": true, "level": "A", "milestone": "L4", "score": 1}`, `accepted 1/1: ['no_flux_law_representation']`), [Machine-verified acceptance decision (6 Dec 2026)](https://github.com/OpenRSI-Foundation/physics-commons/issues/236#issuecomment-7454900394), and pinned [`Solution.lean` at commit `27350b0dbd0dbbd8b2b5cfe05728e0708c53a9da`](https://raw.githubusercontent.com/ruoguli/physics-commons-solutions/27350b0dbd0dbbd8b2b5cfe05728e0708c53a9da/problems/PC-3070/submission/Solution.lean).
- **Accepted complementary distortion result (#490):** [Issue #490](https://github.com/OpenRSI-Foundation/physics-commons/issues/490), [acceptance decision (12 Dec 2026)](https://github.com/OpenRSI-Foundation/physics-commons/issues/490#issuecomment-7644706276), and [maintainer scope note following community review #1406 (16 Dec 2026)](https://github.com/OpenRSI-Foundation/physics-commons/issues/490#issuecomment-7785420934).
- **Upheld precedent:** [#1378](https://github.com/OpenRSI-Foundation/physics-commons/issues/1378) (PC-277).
- **Catalogue snapshot:** `commons_founding.json` at commit `742c28af8d0e150fa3a8535785bf1d32df3d883c` (`no = 3070`, `PC-003070`).
- **Standalone verification:** `verify.py` (passes with exit code 0; independently verifies `#236`'s exact 3-vertex path obstruction in `fractions.Fraction` arithmetic via primal-dual Kantorovich certificates $W_2^2((1/2,1/4,1/4),(1/4,1/4,1/2)) = 1/2$ and $W_2^2((1/2,1/8,3/8),(1/4,1/8,5/8)) = 3/4$ plus the nonnegative two-copy transfer margins $(1/4,0,1/4)$ and $(1/8,0,3/8)$ proving $V(B) \le V(A)$).

#### Verbatim catalog excerpt (`PC-003070`, commit `742c28af8d0e150fa3a8535785bf1d32df3d883c`)

- `status`: `"open"`, `checked`: `"2026-12-01"`
- `still_open`: *"Can the squared distance be obtained as the optimum of a thermodynamic cost defined from dissipation and kinetic observables of these processes?"*
- `checker_scope`: *"Obstruction on the unit-edge three-vertex path for costs that depend only on the joint time distribution of the one-way probability fluxes of freely controlled, locally detailed-balanced jumps."*
- `settled`: already lists `#236` and `#490` alongside `arXiv:2601.01273` and `arXiv:2606.00698`.

### Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | https://github.com/QingyunQian | QingyunQian | red-team
